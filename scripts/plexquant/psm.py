"""PSM table: derived columns, isotope-error correction, scores (plan R4 steps 2, 6, 8)."""

from __future__ import annotations

import numpy as np
import polars as pl

from .constants import C13_C12_DELTA, DECOY_PREFIX, PEPTIDE_LETTERS, PROTON_MASS
from .errors import InputError

_NOT_PEPTIDE = f"[^{PEPTIDE_LETTERS}.\\-]"


def clean_sequence_expr(col: str = "peptide") -> tuple[pl.Expr, pl.Expr]:
    """(pepSeq, valid) as in MSnID .get_clean_peptide_sequence():
    1. keep only the letters ARNDCEQGHILKMFPSTWYVBUZXO, '.' and '-';
    2. remove the dots that have at least two characters on each side;
    3. remove the two flanking residues; the peptide must look like X.....X."""
    s1 = pl.col(col).str.replace_all(_NOT_PEPTIDE, "")
    n = s1.str.len_chars().cast(pl.Int64)
    mid = s1.str.slice(2, (n - 4).clip(lower_bound=0)).str.replace_all(".", "", literal=True)
    valid = ((n >= 5) & (s1.str.slice(1, 1) == ".") & (s1.str.slice((n - 2).clip(lower_bound=0), 1) == ".")
             & (mid.str.len_chars() >= 1)).fill_null(False)
    return mid, valid


def build_psm_table(raw: pl.DataFrame) -> pl.DataFrame:
    """PHRP rows -> MSnID-like PSM table (convert_msgf_output_to_msnid())."""
    if raw.height == 0:
        raise InputError("No PSMs in the PHRP files")
    bad_charge = raw.filter(pl.col("Charge") <= 0).height
    if bad_charge:
        raise InputError(f"PHRP: {bad_charge} rows with Charge <= 0")
    # Derived text columns are computed once per distinct value, then joined.
    peps = check_peptides(raw.select(pl.col("Peptide").unique().alias("peptide")))
    accs = raw.select(pl.col("Protein").unique().alias("accession")).with_columns(
        pl.col("accession").cast(pl.String).str.starts_with(DECOY_PREFIX).alias("isDecoy"))
    df = raw.select(
        "Dataset", "Scan", "Charge",
        pl.col("Peptide").alias("peptide"),
        pl.col("Protein").alias("accession"),
        "PepQValue", "MSGFDB_SpecEValue",
        ((pl.col("MH") + (pl.col("Charge") - 1) * PROTON_MASS) / pl.col("Charge"))
        .alias("calculatedMassToCharge"),
        pl.col("PrecursorMZ").alias("experimentalMassToCharge"),
    )
    df = df.join(accs, on="accession", how="left", maintain_order="left")
    return df.join(peps, on="peptide", how="left", maintain_order="left")


def check_peptides(peps: pl.DataFrame) -> pl.DataFrame:
    """Distinct peptides -> pepSeq (categorical); stops on a malformed peptide."""
    pep_seq, valid = clean_sequence_expr("_p")
    flank = f"[{PEPTIDE_LETTERS}\\-]"
    # '-' only as a flank (protein terminus) and no '.' inside: none of 4.8 million MoTrPAC
    # PHRP and AScore peptides has either
    raw_ok = pl.col("_p").str.contains(rf"^{flank}\.[^-.]+\.{flank}$").fill_null(False)
    out = peps.with_columns(pl.col("peptide").cast(pl.String).alias("_p")).with_columns(
        pep_seq.alias("pepSeq"), (valid & raw_ok).alias("_valid"))
    bad = out.filter(~pl.col("_valid"))
    if bad.height:
        raise InputError(f"{bad.height} peptide(s) not in the form X.SEQUENCE.X, for example "
                         f"{bad.get_column('_p').head(3).to_list()}")
    return out.select("peptide", pl.col("pepSeq").cast(pl.Categorical))


def correct_peak_selection(df: pl.DataFrame) -> pl.DataFrame:
    """MSnID correct_peak_selection(): remove isotope selection errors (pr only).
    Same order of operations as R; numpy rounds halves to even, like R."""
    exp = df.get_column("experimentalMassToCharge").to_numpy()
    calc = df.get_column("calculatedMassToCharge").to_numpy()
    z = df.get_column("Charge").to_numpy().astype(np.float64)
    delta_mass = (exp - calc) * z
    corrected = delta_mass - C13_C12_DELTA * np.round(delta_mass)
    exp_new = calc + corrected / z
    return df.with_columns(pl.Series("experimentalMassToCharge", exp_new))


def add_scores(df: pl.DataFrame) -> pl.DataFrame:
    """msmsScore = -log10(PepQValue) (Inf when 0) and the absolute precursor error in ppm."""
    q = df.get_column("PepQValue").to_numpy()
    if np.any(q < 0) or not np.all(np.isfinite(q)):
        raise InputError("PHRP: negative, missing or infinite PepQValue")
    with np.errstate(divide="ignore"):
        score = -np.log10(q)
    exp = df.get_column("experimentalMassToCharge").to_numpy()
    calc = df.get_column("calculatedMassToCharge").to_numpy()
    ppm = np.abs(1e6 * (exp - calc) / calc)
    if not np.all(np.isfinite(ppm)):
        raise InputError("PHRP: precursor mass error is not finite for some rows")
    return df.with_columns(pl.Series("msmsScore", score), pl.Series("absParentMassErrorPPM", ppm)) \
        .drop("PepQValue", "calculatedMassToCharge", "experimentalMassToCharge")


# ---- PTM (plan R4 step 7) ---------------------------------------------------------

def best_ptm_location(psms: pl.DataFrame, ascore: pl.DataFrame, ptm_symbols: list[str]) -> pl.DataFrame:
    """PlexedPiper best_PTM_location_by_ascore(): BestSequence per (dataset, scan,
    OriginalSequence), inner join on (dataset, scan, peptide).

    maxAScore (later confident_score) is the highest AScore of the rows of the assay's own
    modification: ModInfo ending with one of ptm_symbols (ph STY*, ac K#, ub K@ and K#).
    AScore writes one row per modification type, and PlexedPiper takes the highest of all of
    them, so an oxidized M or a deamidated N with only one possible position (AScore 1000)
    made an uncertain acetyl site look confident (intended difference 11). maxAScore is null
    for a PSM without a row of its PTM; the PTM filter removes the PSMs whose peptide does not
    carry the PTM, and run() stops if a PTM peptide is left without a score."""
    mod = pl.col("ModInfo").cast(pl.String)
    own = (mod.str.len_chars() > 1) & mod.str.slice(-1, 1).is_in(list(ptm_symbols))
    best = (ascore.group_by("Dataset", "Scan", "OriginalSequence", "BestSequence")
            .agg(pl.col("AScore").filter(own).max().alias("maxAScore")))
    pairs = best.select("OriginalSequence", "BestSequence").unique()
    seq_o, _ = clean_sequence_expr("_o")
    seq_b, _ = clean_sequence_expr("_b")
    pairs = pairs.with_columns(pl.col("OriginalSequence").cast(pl.String).alias("_o"),
                               pl.col("BestSequence").cast(pl.String).alias("_b"))
    moved = pairs.filter(seq_o.str.replace_all("-", "", literal=True)
                         != seq_b.str.replace_all("-", "", literal=True))
    if moved.height:
        raise InputError(f"AScore: {moved.height} BestSequence value(s) have other residues than their "
                         f"OriginalSequence, for example {moved.select('_o', '_b').head(2).rows()}")
    # AScore only moves marks: the flanks and the number of each mark stay the same
    # (true of 1.7 million pairs in six MoTrPAC jobs). Otherwise a site could change
    # modification (K@ carbamyl -> K# acetyl) or gain one.
    def flanks(c: str) -> pl.Expr:
        return pl.col(c).str.slice(0, 2) + pl.col(c).str.slice(-2)

    def core(c: str) -> pl.Expr:
        return pl.col(c).str.slice(2, pl.col(c).str.len_chars() - 4)

    def marks(c: str) -> pl.Expr:
        return core(c).str.replace_all(r"[A-Z]", "").str.split("").list.sort().list.join("")
    changed = pairs.filter(((flanks("_o") != flanks("_b")) | (marks("_o") != marks("_b"))
                            | (core("_o").str.replace_all(r"[^A-Z]", "")
                               != core("_b").str.replace_all(r"[^A-Z]", ""))).fill_null(True))
    if changed.height:
        raise InputError(f"AScore: {changed.height} BestSequence value(s) change the flanks, letters or marks of "
                         f"their OriginalSequence, for example {changed.select('_o', '_b').head(2).rows()}")
    joined = psms.join(best, left_on=["Dataset", "Scan", "peptide"],
                       right_on=["Dataset", "Scan", "OriginalSequence"], how="inner",
                       maintain_order="left")
    return joined.rename({"peptide": "OriginalPeptide", "BestSequence": "peptide"})


def ptm_filter(psms: pl.DataFrame, symbol: str, merge_symbols: list[str]) -> pl.DataFrame:
    """Replace the other symbols of the PTM by its symbol (ub: '@' -> '#'), then keep
    the peptides that carry it."""
    uniq = psms.select(pl.col("peptide").unique().alias("_old"))
    expr = pl.col("_old").cast(pl.String)
    for s in merge_symbols:
        expr = expr.str.replace_all(s, symbol, literal=True)
    uniq = uniq.with_columns(expr.alias("_new")).filter(pl.col("_new").str.contains(symbol, literal=True))
    uniq = uniq.with_columns(pl.col("_new").cast(pl.Categorical))
    out = psms.join(uniq, left_on="peptide", right_on="_old", how="inner", maintain_order="left")
    return out.with_columns(pl.col("_new").alias("peptide")).drop("_new")
