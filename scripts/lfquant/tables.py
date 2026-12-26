"""Protein and peptide tables from FragPipe's combined_protein.tsv and combined_peptide.tsv.

FragPipe writes one column per experiment and quantity, named "<experiment> Intensity",
"<experiment> MaxLFQ Intensity", "<experiment> Spectral Count" and, in the peptide table,
"<experiment> Match Type" (MS/MS, MBR or unmatched). A value of 0 means "not quantified".

The MoTrPAC tables have one row per protein group (or peptide) and one column per sample, named by sample_id
(for MoTrPAC samples, the vial label) and ordered by injection order. Values are log2 intensities; samples
in which the protein (or peptide) was not quantified are NA. Decoys and contaminants (the bundle's
is_contaminant, or FragPipe's contam_ prefix) are left out of the tables and counted in the report.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .bundle import Bundle

ANNOT = ["protein_id", "gene_symbol", "entrez_id", "organism_name"]


def is_contaminant(fasta_id: str, bundle: Bundle) -> bool:
    if fasta_id.startswith("contam_"):
        return True
    return str(bundle.annotate(fasta_id).get("is_contaminant", "FALSE")).upper() == "TRUE"


def annotation(fasta_id: str, bundle: Bundle) -> dict:
    a = bundle.annotate(fasta_id)
    if not a:
        return {"protein_id": fasta_id, "gene_symbol": "NA", "entrez_id": "NA", "organism_name": "NA"}
    return {k: (a.get(k) or "NA") for k in ANNOT}


def log2_or_na(values: pd.Series) -> pd.Series:
    v = pd.to_numeric(values, errors="coerce")
    return np.log2(v.where(v > 0))


def check_experiments(table: pd.DataFrame, samples: list[dict], kinds: list[str], what: str) -> None:
    missing = [f"{s['experiment']} {k}" for s in samples for k in kinds if f"{s['experiment']} {k}" not in table]
    if missing:
        raise SystemExit(f"{what} lacks the column(s) {missing[:4]}")


def split_contaminants(table: pd.DataFrame, id_col: str, bundle: Bundle) -> tuple[pd.DataFrame, dict]:
    ids = table[id_col].astype(str)
    decoy = ids.str.startswith("rev_")
    contam = ids.map(lambda x: is_contaminant(x, bundle)) & ~decoy
    counts = {"rows": int(len(table)), "decoys": int(decoy.sum()), "contaminants": int(contam.sum())}
    return table[~decoy & ~contam].copy(), counts


def protein_tables(combined: pd.DataFrame, samples: list[dict], bundle: Bundle) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Return the intensity and MaxLFQ protein tables and the counts for the report."""
    check_experiments(combined, samples, ["Intensity", "MaxLFQ Intensity"], "combined_protein.tsv")
    kept, counts = split_contaminants(combined, "Protein", bundle)
    unmatched = [p for p in kept["Protein"] if not bundle.annotate(p)]
    counts["not_in_bundle"] = len(unmatched)
    meta = pd.DataFrame([annotation(p, bundle) for p in kept["Protein"]], index=kept.index)
    indist = kept["Indistinguishable Proteins"].fillna("").astype(str)
    meta["fasta_id"] = kept["Protein"]
    meta["indistinguishable_protein_ids"] = indist.map(
        lambda s: ";".join(annotation(x.strip(), bundle)["protein_id"] for x in s.split(",") if x.strip()) or "NA")
    meta["protein_probability"] = kept["Protein Probability"]
    meta["total_peptides"] = kept["Combined Total Peptides"]
    out = {}
    for kind, name in (("Intensity", "intensity"), ("MaxLFQ Intensity", "maxlfq")):
        values = pd.DataFrame({s["sample_id"]: log2_or_na(kept[f"{s['experiment']} {kind}"]) for s in samples},
                              index=kept.index)
        table = pd.concat([meta, values], axis=1)
        table = table[values.notna().any(axis=1)]
        out[name] = table.sort_values(["protein_id", "fasta_id"]).reset_index(drop=True)
    counts["quantified"] = {k: int(len(v)) for k, v in out.items()}
    return out["intensity"], out["maxlfq"], counts


def peptide_table(combined: pd.DataFrame, samples: list[dict], bundle: Bundle) -> tuple[pd.DataFrame, dict]:
    check_experiments(combined, samples, ["Intensity", "Match Type"], "combined_peptide.tsv")
    kept, counts = split_contaminants(combined, "Protein", bundle)
    meta = pd.DataFrame([annotation(p, bundle) for p in kept["Protein"]], index=kept.index)[["protein_id", "gene_symbol"]]
    meta.insert(0, "peptide_sequence", kept["Peptide Sequence"])
    meta["fasta_id"] = kept["Protein"]
    mapped = kept["Mapped Proteins"].fillna("").astype(str)
    meta["unique_to_protein"] = np.where(mapped.str.strip() == "", "TRUE", "FALSE")
    meta["other_protein_ids"] = mapped.map(
        lambda s: ";".join(annotation(x.strip(), bundle)["protein_id"] for x in s.split(",") if x.strip()) or "NA")
    values = pd.DataFrame({s["sample_id"]: log2_or_na(kept[f"{s['experiment']} Intensity"]) for s in samples},
                          index=kept.index)
    table = pd.concat([meta, values], axis=1)
    keep = values.notna().any(axis=1)
    # match types of the peptides quantified in each sample (a peptide can be identified with intensity 0)
    match = {s["sample_id"]: kept.loc[values[s["sample_id"]].notna(), f"{s['experiment']} Match Type"].astype(str)
             for s in samples}
    counts["quantified"] = int(keep.sum())
    table = table[keep].sort_values(["protein_id", "peptide_sequence"]).reset_index(drop=True)
    return table, {**counts, "match_types": match}


def sample_summary(samples: list[dict], prot: pd.DataFrame, pep: pd.DataFrame, pep_counts: dict) -> pd.DataFrame:
    rows = []
    for s in samples:
        sid = s["sample_id"]
        p = prot[sid].dropna()
        q = pep[sid].dropna()
        mt = pep_counts["match_types"][sid]
        quantified = mt[mt.isin(["MS/MS", "MBR"])]
        row = {k: s.get(k, "") for k in s if k != "experiment"}
        row.update({
            "fragpipe_experiment": s["experiment"],
            "proteins_quantified": int(len(p)),
            "peptides_quantified": int(len(q)),
            "peptides_by_mbr_pct": round(100 * float((quantified == "MBR").mean()), 1) if len(quantified) else float("nan"),
            "protein_median_log2_intensity": round(float(p.median()), 3) if len(p) else float("nan"),
            "protein_total_intensity": float(np.power(2.0, p).sum()) if len(p) else 0.0,
        })
        rows.append(row)
    return pd.DataFrame(rows)
