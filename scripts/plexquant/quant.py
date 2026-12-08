"""Reporter-ion crosstabs (PlexedPiper create_crosstab(); plan R4 step 17).

For one MASIC batch and one feature key:
1. unique (Dataset, Scan, key) rows of the PSM table;
2. inner join with the MASIC table on (Dataset, Scan), then with fractions.txt;
3. sum of each reporter column per (PlexID, key), missing values counted as 0;
4. channels named from the batch's TMT table; samples joined on (PlexID, channel);
5. per (PlexID, QuantBlock): divide every channel by the Reference expression
   (1 for the RII table) and keep the channels with a MeasurementName;
6. values that are 0, negative, infinite or NaN become missing; features missing
   in every sample are dropped; the ratio table is log2.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import polars as pl

from .constants import TMT_TABLES
from .errors import InputError
from .study_design import StudyDesign, check_constant, parse_reference, to_polars


def tmt_table_for(ions: list[str]) -> tuple[str, dict[str, str]]:
    for name, table in TMT_TABLES.items():
        if set(table.values()) == set(ions):
            return name, table
    raise InputError(f"MASIC reporter columns {sorted(ions)} match no TMT table "
                     f"({', '.join(TMT_TABLES)})")


@dataclass
class Crosstab:
    table: pl.DataFrame  # key columns + one column per sample
    samples: list[str]
    info: dict = field(default_factory=dict)


def parse_references(sd: StudyDesign, plexes: list[str]) -> dict[tuple[str, str], tuple]:
    """Parse and check every Reference of the batch before any quantification."""
    out = {}
    refs = sd.references.filter(pl.col("PlexID").is_in(plexes))
    for plex, block, ref_text in refs.select("PlexID", "QuantBlock", "Reference").iter_rows():
        aliases = (sd.samples.filter((pl.col("PlexID") == plex) & (pl.col("QuantBlock") == block))
                   .get_column("ReporterAlias").to_list())
        expr = parse_reference(ref_text, aliases)
        check_constant(expr, plex)
        out[(plex, block)] = (ref_text, expr)
    return out


def _sum_in_order(q: pl.DataFrame, group: list[str], ions: list[str]) -> pl.DataFrame:
    """Sum the reporter columns per group, always in the same order (rows sorted by
    group, Dataset, Scan; numpy adds left to right), so identical inputs give
    identical bytes. Missing values count as 0 (R: sum(na.rm = TRUE))."""
    q = q.sort([*group, "Dataset", "Scan"], maintain_order=True)
    keys = q.select(group)
    starts = keys.with_row_index("_i").unique(group, keep="first", maintain_order=True).get_column("_i").to_numpy()
    out = keys[starts.tolist()]
    sums = {}
    for c in ions:
        v = q.get_column(c).fill_null(0.0).to_numpy()
        sums[c] = np.add.reduceat(v, starts) if len(v) else np.array([], dtype=float)
    return out.with_columns(pl.Series(c, sums[c]) for c in ions)


def crosstab(psms: pl.DataFrame, key: list[str], masic: pl.DataFrame, ions: list[str],
             sd: StudyDesign, plexes: list[str], rii: bool, rii_alias_with_plex: bool,
             warnings: list[str]) -> Crosstab:
    refs = parse_references(sd, plexes)
    q = psms.select("Dataset", "Scan", *[pl.col(k).cast(pl.String) for k in key]).unique()
    q = q.join(masic, on=["Dataset", "Scan"], how="inner")
    q = q.join(sd.fractions.select(pl.col("Dataset").cast(q.schema["Dataset"]), "PlexID"), on="Dataset",
               how="inner")
    agg = _sum_in_order(q.with_columns(pl.col("Dataset").cast(pl.String)), ["PlexID", *key], ions)
    long = agg.unpivot(index=["PlexID", *key], on=ions, variable_name="ReporterIon",
                       value_name="Abundance")
    tmt_name, table = tmt_table_for(ions)
    conv = pl.DataFrame({"ReporterName": list(table), "ReporterIon": list(table.values())})
    samples = sd.samples.filter(pl.col("PlexID").is_in(plexes))
    bad = samples.join(conv, on="ReporterName", how="anti")
    if bad.height:
        raise InputError(f"samples.txt: ReporterName not in the {tmt_name} table: "
                         f"{bad.select('PlexID', 'ReporterName').rows()[:5]}")
    samples = samples.join(conv, on="ReporterName", how="inner")
    if rii:
        name_expr = (pl.col("ReporterAlias") + "_" + pl.col("PlexID")) if rii_alias_with_plex \
            else pl.col("ReporterAlias")
        samples = samples.with_columns(name_expr.alias("MeasurementName"))
        pat = samples.filter(pl.col("MeasurementName").str.contains(r"^\*$|^\^.*\$$"))
        if pat.height:  # polars reads such names as column patterns
            raise InputError(f"RII column name(s) {pat.get_column('MeasurementName').head(3).to_list()} "
                             "cannot be used (they start with '^' and end with '$')")
    long = long.join(samples.select("PlexID", "QuantBlock", "ReporterIon", "ReporterAlias",
                                    "MeasurementName"),
                     on=["PlexID", "ReporterIon"], how="inner")
    pieces = []
    plex_cols: dict[str, list[str]] = {}
    for (plex, block), (ref_text, expr) in refs.items():
        sub = long.filter((pl.col("PlexID") == plex) & (pl.col("QuantBlock") == block))
        if sub.height == 0:
            raise InputError(f"Plex {plex} (QuantBlock {block}) has no quantified feature: none of its "
                             "scans with a PSM has a MASIC row")
        clash = set(sub.get_column("ReporterAlias").unique().to_list()) & set(key)
        if clash:
            raise InputError(f"Plex {plex}: ReporterAlias equal to a key column: {sorted(clash)}")
        wide = sub.pivot(on="ReporterAlias", index=key, values="Abundance", aggregate_function=None)
        names = (samples.filter((pl.col("PlexID") == plex) & (pl.col("QuantBlock") == block)
                                & pl.col("MeasurementName").is_not_null())
                 .select("ReporterAlias", "MeasurementName").rows())
        clash_m = {m for _, m in names} & set(key)
        if clash_m:
            raise InputError(f"Plex {plex}: MeasurementName equal to a key column: {sorted(clash_m)}")
        if rii:
            cols = [pl.col(a).alias(m) for a, m in names]
        else:
            if expr.is_constant:  # only 1 gets here (parse_references)
                warnings.append(f"references.txt: plex {plex}: Reference is the constant 1; its "
                                "ratio columns hold log2 intensities")
            missing = [a for a in expr.names if a not in wide.columns]
            if missing:
                raise InputError(f"references.txt: plex {plex}: channel(s) {missing} not quantified")
            ref = to_polars(expr.tree, {a: a for a in expr.names})
            neg = wide.select(((ref < 0) & ref.is_finite()).sum()).item()
            if neg:
                raise InputError(f"references.txt: plex {plex}: Reference '{ref_text}' is negative "
                                 f"for {neg} feature(s)")
            cols = [(pl.col(a) / ref).alias(m) for a, m in names]
        pieces.append(wide.select(*key, *cols))
        plex_cols.setdefault(plex, []).extend(m for _, m in names)
    if not pieces:
        raise InputError("No plex has quantified features")
    # Plexes have different sample columns: combine on the key.
    out = pieces[0]
    for p in pieces[1:]:
        clash = (set(out.columns) & set(p.columns)) - set(key)
        if clash:
            raise InputError(f"Sample column(s) in two plexes: {sorted(clash)[:5]}")
        out = out.join(p, on=key, how="full", coalesce=True)
    sample_cols = sorted(c for c in out.columns if c not in key)
    if not sample_cols:
        raise InputError("No channel has a MeasurementName: the table would have no sample column")
    v = pl.col(sample_cols)
    # R: non-finite and 0 become NA. Negative values cannot occur (negative intensities and
    # finite negative references stop the run); treat them as missing all the same.
    out = out.with_columns(pl.when(v.is_finite() & (v > 0)).then(v).otherwise(None).name.keep())
    out = out.filter(pl.any_horizontal(pl.col(sample_cols).is_not_null()))
    # a plex whose channels have no positive, finite value left (for example all
    # reporter intensities 0, or a reference that is 0 everywhere); a QuantBlock of a
    # plex may be empty, as in R (its columns are NA)
    for plex in sorted(set(plexes)):
        cols = plex_cols.get(plex, [])
        if not cols:
            warnings.append(f"Plex {plex} has no channel with a MeasurementName: it has no column in the "
                            + ("RII" if rii else "ratio") + " table")
        elif out.select(pl.any_horizontal(pl.col(cols).is_not_null()).any()).item() is not True:
            raise InputError(f"Plex {plex} has no quantified value: every value of its channels is 0, "
                             "missing or not finite")
    if not rii:
        out = out.with_columns(pl.col(sample_cols).log(2))
    out = out.sort(key).select(*key, *sample_cols)
    if out.columns != [*key, *sample_cols]:  # names are taken literally (see check_study_design)
        raise InputError(f"Internal check: the table columns are not the expected sample names: {out.columns[:8]}")
    per_dataset = q.group_by("Dataset").agg(pl.col("Scan").n_unique().alias("scans"))
    return Crosstab(out, sample_cols, {"tmt": tmt_name, "features": out.height,
                                       "datasets_quantified": per_dataset.height,
                                       "scans_per_dataset": dict(per_dataset.select(
                                           pl.col("Dataset").cast(pl.String), "scans").rows())})
