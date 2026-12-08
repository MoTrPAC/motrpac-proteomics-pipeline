"""Compare the PSM tables kept at a step: harness (psms_<step>.tsv.gz) vs plexquant
(--dump-psms, psms_<step>.parquet), as sets of unique rows over the shared columns.

Usage: python compare_psms.py <harness_dir> <plexquant_dump_dir> [step ...]
"""
import sys

import polars as pl


def load(h, p, step):
    a = pl.read_csv(f"{h}/psms_{step}.tsv.gz", separator="\t", quote_char=None, infer_schema=False,
                    null_values=["NA"])
    b = pl.read_parquet(f"{p}/psms_{step}.parquet")
    # plexquant keeps these two per-peptide and per-protein values in lookup tables (they are
    # compared through the output tables), so its dump does not have them.
    lookup = {"redundantAccessions", "noninferableProteins"}
    cols = [c for c in a.columns if c in b.columns]
    if set(a.columns) - lookup != set(b.columns) or not cols:
        raise SystemExit(f"{step}: different columns: harness {a.columns}, plexquant {b.columns}")
    a = a.select(cols)
    b = b.select(pl.col(c).cast(pl.String) for c in cols)
    # R writes logicals as TRUE/FALSE and numbers with 15 significant digits
    def norm(df):
        exprs = []
        for c in cols:
            col = pl.col(c)
            if c == "isDecoy":
                col = col.str.to_uppercase()
            elif c in ("maxAScore", "MSGFDB_SpecEValue", "percentAACoverage"):
                col = col.cast(pl.Float64).map_elements(lambda x: None if x is None else float(f"{x:.12g}"),
                                                        return_dtype=pl.Float64).cast(pl.String)
            exprs.append(col.alias(c))
        return df.select(exprs).unique()
    return norm(a), norm(b), cols


def main(h, p, steps):
    ok = True
    for step in steps:
        a, b, cols = load(h, p, step)
        only_a = a.join(b, on=cols, how="anti", nulls_equal=True)
        only_b = b.join(a, on=cols, how="anti", nulls_equal=True)
        same = only_a.height == 0 and only_b.height == 0
        ok &= same
        print(f"{step}: harness {a.height} rows, plexquant {b.height} rows, only harness {only_a.height}, "
              f"only plexquant {only_b.height}, columns {cols} -> {'SAME' if same else 'DIFFERENT'}")
        if not same:
            print("  only harness:", only_a.head(3).rows())
            print("  only plexquant:", only_b.head(3).rows())
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3:] or ["peptide_fdr", "final"]))
