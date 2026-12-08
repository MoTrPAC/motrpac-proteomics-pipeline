"""Check the peptide-level branch and bound against a full sweep on real PHRP data.

Usage: python verify_search.py <run_manifest.json of a plexquant run> <psm table parquet>
The PSM table is written by plexquant with --dump-search-input.
"""
import json
import sys
import time

import polars as pl

sys.path.insert(0, __file__.rsplit("/tests/", 1)[0] + "/tests")
sys.path.insert(0, __file__.rsplit("/tests/", 1)[0] + "/scripts")
from test_fdr import full_sweep  # noqa: E402
from plexquant.fdr import search_peptide_level  # noqa: E402

df = pl.read_parquet(sys.argv[1])
t0 = time.time()
res = search_peptide_level(df)
t1 = time.time()
n, m_kept, s_kept = full_sweep(df)
t2 = time.time()
print(json.dumps({"branch_and_bound": {"n": res.n, "kept_ppm_max": res.details["kept_ppm_max"],
                                       "kept_score_min": res.details["kept_score_min"],
                                       "evaluations": res.details["evaluations"], "seconds": round(t1 - t0, 2)},
                  "full_sweep": {"n": n, "kept_ppm_max": m_kept, "kept_score_min": s_kept,
                                 "seconds": round(t2 - t1, 2)},
                  "same": (res.n, res.details["kept_ppm_max"], res.details["kept_score_min"]) == (n, m_kept, s_kept)},
                 indent=1))
