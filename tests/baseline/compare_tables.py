"""Compare two RII or ratio tables by key and value (plan R8 step 5).

Usage:
    python compare_tables.py A.txt B.txt [--rtol 1e-9] [--json out.json]

Keys: protein_id + sequence (+ ptm_id) for RII tables, protein_id (+ ptm_id) for
ratio tables. Numbers are compared with a relative tolerance, missing values
cell by cell, text exactly. Rows with a repeated key are counted and only the
first is compared.
"""

from __future__ import annotations

import argparse
import json
import math
import sys

import polars as pl


def read(path: str) -> pl.DataFrame:
    return pl.read_csv(path, separator="\t", quote_char=None, infer_schema=False,
                       null_values=["NA"])


# Columns compared with a numeric tolerance: the sample columns and these scores.
NUMERIC = {"peptide_score", "protein_score", "ptm_score", "percent_coverage", "confident_score"}
# E-values span many orders of magnitude: relative tolerance only.
EVALUES = {"peptide_score", "protein_score", "ptm_score"}
# Columns that are not sample columns (compared exactly unless in NUMERIC).
NOT_SAMPLES = NUMERIC | {
    "protein_id", "sequence", "ptm_id", "ptm_peptide", "organism_name", "gene_symbol", "entrez_id",
    "flanking_sequence", "redundant_ids", "confident_site", "is_contaminant", "num_peptides",
    "feature", "database", "uniprot_acc", "isoform", "entry_name", "description", "organism",
    "organism_id", "protein_existence", "sequence_version", "transcript_id", "gene_id",
    "havana_gene", "havana_transcript", "transcript", "protein_length"}


def key_of(df: pl.DataFrame) -> list[str]:
    k = ["protein_id"]
    if "sequence" in df.columns:
        k.append("sequence")
    if "ptm_id" in df.columns:
        k.append("ptm_id")
    return k


def _num(v: str | None) -> float | None:
    if v is None:
        return None
    try:
        return float(v)
    except ValueError:
        return math.nan


def compare(a: pl.DataFrame, b: pl.DataFrame, rtol: float = 1e-9, atol: float = 1e-12,
            examples: int = 3, ignore: tuple[str, ...] = ()) -> dict:
    key = key_of(a)
    out: dict = {"key": key, "rows_a": a.height, "rows_b": b.height}
    out["repeated_keys_a"] = a.height - a.unique(key).height
    out["repeated_keys_b"] = b.height - b.unique(key).height
    a1, b1 = a.unique(key, keep="first", maintain_order=True), b.unique(key, keep="first", maintain_order=True)
    only_a = a1.join(b1, on=key, how="anti")
    only_b = b1.join(a1, on=key, how="anti")
    out["keys_only_a"] = only_a.height
    out["keys_only_b"] = only_b.height
    out["keys_only_a_examples"] = only_a.select(key).head(examples).rows()
    out["keys_only_b_examples"] = only_b.select(key).head(examples).rows()
    out["columns_only_a"] = [c for c in a.columns if c not in b.columns]
    out["columns_only_b"] = [c for c in b.columns if c not in a.columns]
    shared = [c for c in a.columns if c in b.columns and c not in key and c not in ignore]
    j = a1.join(b1, on=key, how="inner", suffix="__b")
    out["shared_keys"] = j.height
    cols = {}
    max_rel = 0.0
    for c in shared:
        va, vb = j.get_column(c).to_list(), j.get_column(c + "__b").to_list()
        na_diff = val_diff = 0
        ex = []
        for i, (x, y) in enumerate(zip(va, vb)):
            if (x is None) != (y is None):
                na_diff += 1
                if len(ex) < examples:
                    ex.append([*(j.get_column(k)[i] for k in key), x, y])
                continue
            if x is None or x == y:
                continue
            if c in NOT_SAMPLES and c not in NUMERIC:
                fx = fy = None  # identifiers and counts: exact
            else:
                fx, fy = _num(x), _num(y)
            if fx is not None and fy is not None and math.isfinite(fx) and math.isfinite(fy):
                if math.isclose(fx, fy, rel_tol=rtol, abs_tol=0.0 if c in EVALUES else atol):
                    denom = max(abs(fx), abs(fy))
                    max_rel = max(max_rel, abs(fx - fy) / denom if denom else 0.0)
                    continue
            val_diff += 1
            if len(ex) < examples:
                ex.append([*(j.get_column(k)[i] for k in key), x, y])
        if na_diff or val_diff:
            cols[c] = {"na_mismatch": na_diff, "value_mismatch": val_diff, "examples": ex}
    out["column_differences"] = cols
    out["max_relative_difference_within_tolerance"] = max_rel
    unexpected_cols = [c for c in out["columns_only_a"] + out["columns_only_b"] if c not in ignore]
    out["identical_within_tolerance"] = (not cols and not out["keys_only_a"] and not out["keys_only_b"]
                                         and not out["repeated_keys_a"] and not out["repeated_keys_b"]
                                         and not unexpected_cols)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--rtol", type=float, default=1e-9)
    ap.add_argument("--atol", type=float, default=1e-12)
    ap.add_argument("--json")
    ap.add_argument("--fail-on-diff", action="store_true", help="exit 1 unless identical")
    ap.add_argument("--ignore-columns", default="", help="comma-separated columns not compared "
                    "(for example gene_symbol,entrez_id when the harness stubs annotation)")
    args = ap.parse_args(argv)
    ignore = tuple(c for c in args.ignore_columns.split(",") if c)
    res = compare(read(args.a), read(args.b), args.rtol, args.atol, ignore=ignore)
    text = json.dumps(res, indent=2, default=str)
    if args.json:
        with open(args.json, "w") as fh:
            fh.write(text + "\n")
    print(text)
    return 1 if args.fail_on_diff and not res["identical_within_tolerance"] else 0


if __name__ == "__main__":
    sys.exit(main())
