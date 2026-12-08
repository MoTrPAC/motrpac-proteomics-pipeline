"""Summary columns, annotation and the two output tables (plan R4 steps 18-21, R7).

Columns before the samples (as PlexedPiper 0.4.1 writes them for RefSeq):
  RII pr:    protein_id, sequence, organism_name, <annotation>, redundant_ids,
             peptide_score, is_contaminant
  Ratio pr:  protein_id, organism_name, <annotation>, redundant_ids, percent_coverage,
             protein_score, num_peptides, is_contaminant
  RII PTM:   protein_id, sequence, ptm_id, ptm_peptide, organism_name, <annotation>,
             flanking_sequence, redundant_ids, peptide_score, confident_score,
             confident_site, is_contaminant
  Ratio PTM: protein_id, ptm_id, organism_name, <annotation>, flanking_sequence,
             redundant_ids, ptm_score, confident_score, confident_site, is_contaminant
<annotation> is gene_symbol, entrez_id for RefSeq and the header columns of 0.4.1 for
UniProt and GENCODE. Columns are never dropped for being empty (intended difference 3).
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import polars as pl

from .constants import CONFIDENT_ASCORE
from .errors import InputError

ANNOTATION_COLUMNS = {
    "REFSEQ": ["gene_symbol", "entrez_id"],
    "UNIPROT": ["feature", "database", "uniprot_acc", "isoform", "entry_name", "description",
                "organism", "organism_id", "gene_symbol", "protein_existence",
                "sequence_version", "entrez_id"],
    "GENCODE": ["transcript_id", "gene_id", "havana_gene", "havana_transcript", "transcript",
                "gene_symbol", "protein_length", "entrez_id"],
}

_DASH = re.compile(r"-(?!\d)")


def dash_to_underscore(values: pl.Series) -> pl.Series:
    """PlexedPiper: gsub('-(?!\\\\d{1})', '_', x, perl = TRUE) on ptm_id and ptm_peptide."""
    if values.is_empty():
        return values.cast(pl.String)
    uniq = values.unique().to_list()
    mapping = {v: _DASH.sub("_", v) for v in uniq if v is not None}
    return values.replace_strict(mapping, return_dtype=pl.String)


def summaries(psms: pl.DataFrame, assay: str, redundant: pl.DataFrame, noninferable: pl.DataFrame
              ) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Summary columns from the PSM table after inference (all batches pooled).
    redundant: (peptide, redundantAccessions); noninferable: (accession,
    noninferableProteins), both computed before inference (plan R4 step 12)."""
    non = noninferable.rename({"noninferableProteins": "redundant_ids"})
    if assay == "pr":
        rii = psms.group_by("accession", "peptide").agg(
            pl.col("MSGFDB_SpecEValue").min().alias("peptide_score"))
        rii = rii.join(non, on="accession", how="left")
        ratio = psms.group_by("accession").agg(
            pl.col("percentAACoverage").first().alias("percent_coverage"),
            pl.col("MSGFDB_SpecEValue").min().alias("protein_score"),
            pl.col("peptide").n_unique().cast(pl.Int64).alias("num_peptides"))
        ratio = ratio.join(non, on="accession", how="left")
    else:
        rii = psms.group_by("accession", "peptide", "SiteID").agg(
            pl.col("sequenceWindow").first().alias("flanking_sequence"),
            pl.col("MSGFDB_SpecEValue").min().alias("peptide_score"),
            pl.col("maxAScore").max().alias("confident_score"))
        rii = rii.join(redundant.rename({"redundantAccessions": "redundant_ids"}), on="peptide", how="left")
        ratio = psms.group_by("accession", "SiteID").agg(
            pl.col("sequenceWindow").first().alias("flanking_sequence"),
            pl.col("MSGFDB_SpecEValue").min().alias("ptm_score"),
            pl.col("maxAScore").max().alias("confident_score"))
        ratio = ratio.join(non, on="accession", how="left")
        rii = rii.with_columns((pl.col("confident_score") >= CONFIDENT_ASCORE).alias("confident_site"))
        ratio = ratio.with_columns((pl.col("confident_score") >= CONFIDENT_ASCORE).alias("confident_site"))
    return rii, ratio


def assemble(kind: str, assay: str, database: str, quant: pl.DataFrame, samples: list[str],
             summary: pl.DataFrame, annotation: pl.DataFrame, organism: str) -> pl.DataFrame:
    """kind: 'rii' or 'ratio'. quant has the key columns and the sample columns."""
    key = {("rii", "pr"): ["accession", "peptide"], ("ratio", "pr"): ["accession"]}.get(
        (kind, assay), ["accession", "peptide", "SiteID"] if kind == "rii" else ["accession", "SiteID"])
    reserved = set(ANNOTATION_COLUMNS[database]) | set(summary.columns) | {
        "accession", "peptide", "SiteID", "protein_id", "sequence", "ptm_id", "ptm_peptide",
        "organism_name", "is_contaminant", "flanking_sequence", "redundant_ids"}
    clash = set(samples) & reserved
    if clash:
        raise InputError(f"Sample name(s) equal to a table column: {sorted(clash)}")
    quant = quant.with_columns(pl.col(k).cast(pl.String) for k in key)
    summary = summary.with_columns(pl.col(k).cast(pl.String) for k in key)
    df = quant.join(summary, on=key, how="inner", validate="1:1")
    if df.height != quant.height:
        raise RuntimeError(f"{kind}: {quant.height - df.height} quantified features without summary")
    ann_cols = ANNOTATION_COLUMNS[database]
    ann = annotation.select("protein_id", *[c for c in ann_cols if c in annotation.columns], "is_contaminant")
    for c in ann_cols:
        if c not in ann.columns:
            ann = ann.with_columns(pl.lit(None, dtype=pl.String).alias(c))
    df = df.rename({"accession": "protein_id"})
    missing = df.join(ann, on="protein_id", how="anti").get_column("protein_id").unique().to_list()
    if missing:
        raise InputError(f"{len(missing)} output protein(s) have no row in the bundle annotation "
                         f"table, for example {sorted(missing)[:3]}")
    df = df.join(ann, on="protein_id", how="left", validate="m:1").with_columns(
        pl.lit(organism).alias("organism_name"))
    if "peptide" in df.columns:
        df = df.rename({"peptide": "sequence"})
    if assay != "pr":
        df = df.with_columns(dash_to_underscore(df.get_column("SiteID")).alias("ptm_id"))
        if kind == "rii":
            df = df.with_columns(dash_to_underscore(df.get_column("SiteID") + "_" + df.get_column("sequence"))
                                 .alias("ptm_peptide"))
    if (kind, assay) == ("rii", "pr"):
        front = ["protein_id", "sequence", "organism_name", *ann_cols, "redundant_ids",
                 "peptide_score", "is_contaminant"]
    elif kind == "ratio" and assay == "pr":
        front = ["protein_id", "organism_name", *ann_cols, "redundant_ids", "percent_coverage",
                 "protein_score", "num_peptides", "is_contaminant"]
    elif kind == "rii":
        front = ["protein_id", "sequence", "ptm_id", "ptm_peptide", "organism_name", *ann_cols,
                 "flanking_sequence", "redundant_ids", "peptide_score", "confident_score",
                 "confident_site", "is_contaminant"]
    else:
        front = ["protein_id", "ptm_id", "organism_name", *ann_cols, "flanking_sequence",
                 "redundant_ids", "ptm_score", "confident_score", "confident_site", "is_contaminant"]
    if assay != "pr":
        # The published keys must stay unique after the '-' -> '_' rule.
        pub = ["ptm_peptide"] if kind == "rii" else ["ptm_id"]
        if df.select(pub).is_duplicated().any():
            dup = df.filter(df.select(pub).is_duplicated()).select("protein_id", "SiteID").head(4).rows()
            raise InputError(f"{kind}: different features get the same {pub[0]}, for example {dup}")
    sort_cols = ["protein_id"] + (["sequence"] if "sequence" in front else []) + \
        (["SiteID"] if assay != "pr" else [])
    return df.sort(sort_cols).select(*front, *samples)


# ---- Writer (R write.table conventions, plan R7 "Format") -------------------------

def _fmt_float(x: float | None) -> str:
    if x is None:
        return "NA"
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == 0:
        return "0"  # also for -0.0, as R writes it
    return f"{x:.15g}"


def write_table(df: pl.DataFrame, path: str | Path) -> None:
    """Tab separated, header, no quotes, NA for missing, TRUE/FALSE, 15 significant
    digits for numbers."""
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join(df.columns) + "\n")
        for chunk in df.iter_slices(20000):  # bounded memory for large tables
            cols = []
            for name, dtype in chunk.schema.items():
                s = chunk.get_column(name)
                if dtype == pl.Boolean:
                    cols.append(["NA" if v is None else ("TRUE" if v else "FALSE") for v in s.to_list()])
                elif dtype.is_float():
                    cols.append([_fmt_float(v) for v in s.to_list()])
                else:
                    cols.append(["NA" if v is None else str(v) for v in s.to_list()])
            fh.writelines("\t".join(row) + "\n" for row in zip(*cols))
