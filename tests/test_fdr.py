"""The threshold searches against brute-force enumeration (plan R6)."""

import math
import random

import numpy as np
import polars as pl
import pytest

from plexquant.fdr import search_one_score, search_peptide_level

INF = math.inf


def brute_force_peptide(rows, fdr_max=0.01):
    """rows: (peptide, isDecoy, score, ppm). Candidates over the distinct values of
    all rows; max n, then smallest mass cutoff, then highest score cutoff."""
    rows = list(set(rows))
    ppm_vals = sorted({r[3] for r in rows})
    score_vals = sorted({r[2] for r in rows}, reverse=True)
    best = None
    for k, mk in enumerate(ppm_vals):
        for j, sj in enumerate(score_vals):
            kept = {(r[0], r[1]) for r in rows if r[3] <= mk and r[2] >= sj}
            d = sum(1 for p in kept if p[1])
            t = len(kept) - d
            if t == 0 or not d <= fdr_max * t:
                continue
            cand = (-(t + d), k, j)
            if best is None or cand < best[0]:
                m = ppm_vals[k + 1] if k + 1 < len(ppm_vals) else INF
                s = score_vals[j + 1] if j + 1 < len(score_vals) else -INF
                best = (cand, m, s, t, d)
    return best


def random_rows(rng, n_pep, n_rows, decoy_frac, tie_prob):
    peps = [f"P{i}" for i in range(n_pep)]
    dec = {p: rng.random() < decoy_frac for p in peps}
    rows = []
    for _ in range(n_rows):
        p = rng.choice(peps)
        target_bonus = 0 if dec[p] else 2.0
        score = round(rng.expovariate(1.0) + target_bonus * rng.random(), 1 if rng.random() < tie_prob else 6)
        if rng.random() < 0.05:
            score = INF
        ppm = round(abs(rng.gauss(0, 5 if not dec[p] else 12)), 1 if rng.random() < tie_prob else 6)
        rows.append((p, dec[p], score, ppm))
    return rows


def to_df(rows):
    return pl.DataFrame(rows, schema={"peptide": pl.String, "isDecoy": pl.Boolean,
                                      "msmsScore": pl.Float64, "absParentMassErrorPPM": pl.Float64},
                        orient="row")


@pytest.mark.parametrize("seed", range(60))
def test_peptide_search_matches_brute_force(seed):
    rng = random.Random(seed)
    rows = random_rows(rng, n_pep=rng.randint(30, 120), n_rows=rng.randint(40, 260),
                       decoy_frac=rng.choice([0.02, 0.1, 0.3]), tie_prob=rng.choice([0.0, 0.5]))
    # fdr_max larger than 0.01 so that small inputs have feasible candidates with decoys
    fdr_max = rng.choice([0.01, 0.05, 0.1])
    bf = brute_force_peptide(rows, fdr_max)
    if bf is None:
        with pytest.raises(Exception):
            search_peptide_level(to_df(rows), fdr_max)
        return
    res = search_peptide_level(to_df(rows), fdr_max)
    _, m, s, t, d = bf
    assert (res.targets, res.decoys) == (t, d)
    assert res.cutoffs["absParentMassErrorPPM"] == m
    assert res.cutoffs["msmsScore"] == s


@pytest.mark.parametrize("seed", range(30))
def test_peptide_search_small_grid_forces_branch_and_bound(seed):
    """Many mass candidates relative to the grid, so the bound and the recursion run."""
    import plexquant.fdr as fdr
    rng = random.Random(1000 + seed)
    rows = random_rows(rng, rng.randint(40, 100), rng.randint(150, 400), rng.choice([0.05, 0.15, 0.3]),
                       rng.choice([0.0, 0.3]))
    fdr_max = rng.choice([0.02, 0.05, 0.1])
    bf = brute_force_peptide(rows, fdr_max)
    old = fdr._PeptideSearch.__init__.__defaults__
    try:
        fdr._PeptideSearch.__init__.__defaults__ = (rng.choice([2, 3, 5]), rng.choice([1, 2, 4]))
        if bf is None:
            with pytest.raises(Exception):
                search_peptide_level(to_df(rows), fdr_max)
            return
        res = search_peptide_level(to_df(rows), fdr_max)
    finally:
        fdr._PeptideSearch.__init__.__defaults__ = old
    assert (res.targets, res.decoys) == (bf[3], bf[4])
    assert res.cutoffs == {"absParentMassErrorPPM": bf[1], "msmsScore": bf[2]}


def full_sweep(df, fdr_max=0.01):
    """Exact reference for real-sized inputs: every mass candidate, exact in score."""
    import plexquant.fdr as fdr
    u = df.select("peptide", "isDecoy", pl.col("msmsScore").alias("score"),
                  pl.col("absParentMassErrorPPM").alias("ppm")).unique()
    pairs = u.select("peptide", "isDecoy").unique().with_row_index("pair")
    u = u.join(pairs, on=["peptide", "isDecoy"])
    s = fdr._PeptideSearch(u["pair"].to_numpy().astype(np.int64), pairs["isDecoy"].to_numpy(),
                           u["score"].to_numpy(), u["ppm"].to_numpy(), fdr_max)
    best = np.full(s.P, s.J, dtype=np.int64)
    for k in range(s.K):
        s.advance(best, k - 1, k)
        t, d = s.counts(best)
        s.consider(k, t, d)
    n, k, j = s.best
    return n, float(s.ppm_vals[k]), float(s.scores_desc[j])


def test_infinite_scores_and_all_rows_candidate():
    rows = [("A", False, INF, 1.0), ("B", False, INF, 2.0), ("C", False, 3.0, 3.0)]
    res = search_peptide_level(to_df(rows))
    assert res.targets == 3 and res.decoys == 0
    assert res.cutoffs == {"absParentMassErrorPPM": INF, "msmsScore": -INF}


def test_no_feasible_threshold_stops():
    rows = [("D1", True, 5.0, 1.0)]
    with pytest.raises(Exception):
        search_peptide_level(to_df(rows))


@pytest.mark.parametrize("seed", range(30))
def test_protein_search_matches_brute_force(seed):
    rng = random.Random(seed)
    n = rng.randint(5, 80)
    accs = [(f"A{i}", rng.random() < 0.2) for i in range(n)]
    vals = [round(rng.uniform(0, 10), rng.choice([0, 3])) if rng.random() > 0.05 else None for _ in accs]
    df = pl.DataFrame({"accession": [a for a, _ in accs], "isDecoy": [d for _, d in accs],
                       "v": vals})
    fdr_max = 0.1
    distinct = sorted({v for v in vals if v is not None}, reverse=True)
    best = None
    for j, vj in enumerate(distinct):
        kept = [(a, d) for (a, d), v in zip(accs, vals) if v is not None and v >= vj]
        dd = sum(1 for _, d in kept if d)
        t = len(kept) - dd
        if t == 0 or not dd <= fdr_max * t:
            continue
        if best is None or (t + dd) > best[0]:
            best = (t + dd, j, t, dd)
    if best is None:
        with pytest.raises(Exception):
            search_one_score(df, "accession", "v", fdr_max)
        return
    res = search_one_score(df, "accession", "v", fdr_max)
    exp_cut = distinct[best[1] + 1] if best[1] + 1 < len(distinct) else -INF
    assert (res.targets, res.decoys) == (best[2], best[3])
    assert res.cutoffs["v"] == exp_cut
