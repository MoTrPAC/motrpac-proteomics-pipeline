"""Deterministic FDR threshold searches (plan R6, "Threshold search").

Objective, as in MSnID: maximize n = T + D subject to T > 0 and D <= 0.01 * T,
where T and D count the unique (feature, decoy flag) pairs among the rows kept.

- Peptide level: rows are the unique (peptide, isDecoy, msmsScore,
  absParentMassErrorPPM); a filter keeps rows with absParentMassErrorPPM < m and
  msmsScore > s; features are peptides.
- Protein level: rows are the unique (accession, isDecoy, peptides_per_1000aa);
  a filter keeps rows with peptides_per_1000aa > t; features are accessions.

Candidates are sets of rows, not values: a candidate keeps the rows at or beyond
one distinct value of each score (equal values always enter together, and one
candidate keeps every row). The strict cutoff written for a candidate is the next
distinct value (or -inf for scores, +inf for the mass error), so applying it keeps
exactly the candidate's rows. Ties between candidates with the same n go to the
smallest mass-error cutoff, then to the highest score cutoff (the fewest rows).

The peptide-level search is exact. Only the Pareto rows of each pair matter (a
row beaten by another row of the same pair on both scores never changes the
counts). For a fixed mass-error candidate the best score cutoff is found exactly
from cumulative counts; the mass-error candidates are covered by branch and bound
with an upper bound that is valid for every candidate between two evaluated ones.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import polars as pl

from .constants import FDR_MAX
from .errors import InputError

INF = float("inf")


@dataclass
class FilterResult:
    level: str
    cutoffs: dict[str, float]
    targets: int
    decoys: int
    method: str
    details: dict = field(default_factory=dict)

    @property
    def n(self) -> int:
        return self.targets + self.decoys

    @property
    def fdr(self) -> float:
        return self.decoys / self.targets if self.targets else float("nan")

    def as_dict(self) -> dict:
        return {"level": self.level, "method": self.method, "cutoffs": self.cutoffs,
                "targets": self.targets, "decoys": self.decoys, "n": self.n,
                "fdr": self.fdr, **self.details}


def _ratio_ok(t: np.ndarray, d: np.ndarray, fdr_max: float) -> np.ndarray:
    # D/T <= fdr_max, with T > 0. For fdr_max = 0.01 use exact integers.
    if fdr_max == 0.01:
        return (t > 0) & (100 * d <= t)
    return (t > 0) & (d <= fdr_max * t)


def _best_index(t: np.ndarray, d: np.ndarray, fdr_max: float) -> tuple[int, int]:
    """Largest n among feasible candidates; ties go to the first index."""
    ok = _ratio_ok(t, d, fdr_max)
    if not ok.any():
        return -1, -1
    n = np.where(ok, t + d, -1)
    j = int(np.argmax(n))
    return int(n[j]), j


def _next_below(sorted_desc: np.ndarray, value: float) -> float:
    """Next distinct value below `value` in a descending array, or -inf."""
    idx = np.searchsorted(-sorted_desc, -value, side="right")
    return float(sorted_desc[idx]) if idx < len(sorted_desc) else -INF


def _next_above(sorted_asc: np.ndarray, value: float) -> float:
    idx = np.searchsorted(sorted_asc, value, side="right")
    return float(sorted_asc[idx]) if idx < len(sorted_asc) else INF


# ---- Protein level (one score) ------------------------------------------------

def search_one_score(df: pl.DataFrame, feature: str, score: str, fdr_max: float = FDR_MAX,
                     level: str = "accession") -> FilterResult:
    """df: unique rows (feature, isDecoy, score); rows with a missing score never pass."""
    u = df.select(feature, "isDecoy", score).unique().drop_nulls(score)
    if u.height == 0:
        raise InputError(f"{level}-level FDR: no rows with a {score} value")
    # One row per pair: its best (largest) value decides when it enters.
    best = u.group_by(feature, "isDecoy").agg(pl.col(score).max())
    vals = best.get_column(score).to_numpy()
    dec = best.get_column("isDecoy").to_numpy()
    distinct = np.unique(u.get_column(score).to_numpy())[::-1]  # descending
    rank = np.searchsorted(-distinct, -vals)  # 0 = highest value
    t = np.cumsum(np.bincount(rank[~dec], minlength=len(distinct)))
    d = np.cumsum(np.bincount(rank[dec], minlength=len(distinct)))
    n_best, j = _best_index(t, d, fdr_max)
    if j < 0:
        raise InputError(f"{level}-level FDR: no threshold gives FDR <= {fdr_max}")
    cutoff = float(distinct[j + 1]) if j + 1 < len(distinct) else -INF
    return FilterResult(level, {score: cutoff}, int(t[j]), int(d[j]), "exact",
                        {"candidates": int(len(distinct)), "kept_value_min": float(distinct[j])})


# ---- Peptide level (two scores) -------------------------------------------------

class _PeptideSearch:
    def __init__(self, pair: np.ndarray, decoy_pair: np.ndarray, score: np.ndarray,
                 ppm: np.ndarray, fdr_max: float, grid: int = 256, leaf: int = 64):
        # Rows sorted by ppm ascending.
        order = np.argsort(ppm, kind="stable")
        self.pair = pair[order]
        self.ppm = ppm[order]
        self.scores_desc = np.unique(score)[::-1]
        self.rank = np.searchsorted(-self.scores_desc, -score[order]).astype(np.int64)
        self.J = len(self.scores_desc)
        self.P = len(decoy_pair)
        self.decoy_pair = decoy_pair
        self.ppm_vals, first = np.unique(self.ppm, return_index=True)
        self.K = len(self.ppm_vals)
        # end[k] = number of rows with ppm <= ppm_vals[k]
        self.end = np.append(first[1:], len(self.ppm)).astype(np.int64)
        self.fdr_max = fdr_max
        self.grid = grid
        self.leaf = leaf
        self.best = (-1, -1, -1)  # (n, k, j)
        self.evaluations = 0

    # state = per-pair best rank so far (J means "not kept")
    def state_at(self, k: int) -> np.ndarray:
        best = np.full(self.P, self.J, dtype=np.int64)
        e = self.end[k]
        np.minimum.at(best, self.pair[:e], self.rank[:e])
        return best

    def advance(self, best: np.ndarray, k_from: int, k_to: int) -> None:
        a = self.end[k_from] if k_from >= 0 else 0
        b = self.end[k_to]
        if b > a:
            np.minimum.at(best, self.pair[a:b], self.rank[a:b])

    def counts(self, best: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        kept = best < self.J
        dec = self.decoy_pair
        t = np.cumsum(np.bincount(best[kept & ~dec], minlength=self.J), dtype=np.int64)
        d = np.cumsum(np.bincount(best[kept & dec], minlength=self.J), dtype=np.int64)
        return t, d

    def consider(self, k: int, t: np.ndarray, d: np.ndarray) -> None:
        self.evaluations += 1
        n, j = _best_index(t, d, self.fdr_max)
        if n < 0:
            return
        cur = self.best
        if n > cur[0] or (n == cur[0] and (k < cur[1] or (k == cur[1] and j < cur[2]))):
            self.best = (n, k, j)

    def upper_bound(self, ta: np.ndarray, da: np.ndarray, tb: np.ndarray, db: np.ndarray) -> int:
        """Largest n any candidate strictly between a and b can reach: T, N grow
        with k (so are at most their value at b) and D is at least its value at a."""
        ok = _ratio_ok(tb, da, self.fdr_max)
        if not ok.any():
            return -1
        return int(np.max(np.where(ok, tb + db, -1)))

    def worth(self, ub: int, b: int) -> bool:
        n_best, k_best, _ = self.best
        return ub > n_best or (ub == n_best and b <= k_best)

    def sweep(self, best: np.ndarray, start: int, points: list[int]) -> list[tuple[int, int, int]]:
        """Evaluate the candidates `points` (increasing, after `start`, whose state is
        `best`); return the intervals (bound, lo, hi) between consecutive points,
        starting from `start`. Only the arrays of two neighbours are alive at a time."""
        intervals = []
        prev, prev_arrays = start, (self.counts(best) if start >= 0 else None)
        for k in points:
            self.advance(best, prev, k)
            t, d = self.counts(best)
            self.consider(k, t, d)
            if prev_arrays is not None:
                ub = self.upper_bound(prev_arrays[0], prev_arrays[1], t, d)
                intervals.append((ub, prev, k))
            prev, prev_arrays = k, (t, d)
        return intervals

    def explore(self, a: int, b: int, ub: int) -> None:
        """Candidates strictly between evaluated candidates a < b."""
        if b - a <= 1 or not self.worth(ub, b):
            return
        best = self.state_at(a)
        if b - a - 1 <= self.leaf:
            for k in range(a + 1, b):
                self.advance(best, k - 1, k)
                t, d = self.counts(best)
                self.consider(k, t, d)
            return
        n = max(3, min(self.grid, b - a + 1))
        points = [int(k) for k in np.unique(np.linspace(a, b, n).round().astype(np.int64))[1:-1]]
        intervals = self.sweep(best, a, points + [b])
        # Most promising first; the condition is checked again inside explore().
        for sub_ub, lo, hi in sorted(intervals, key=lambda x: (-x[0], x[1])):
            if self.worth(sub_ub, hi):
                self.explore(lo, hi, sub_ub)

    def run(self) -> tuple[int, int, int]:
        best = np.full(self.P, self.J, dtype=np.int64)
        n = min(self.grid, self.K)
        points = [int(k) for k in np.unique(np.linspace(0, self.K - 1, n).round().astype(np.int64))]
        intervals = self.sweep(best, -1, points)
        for ub, lo, hi in sorted(intervals, key=lambda x: (-x[0], x[1])):
            if self.worth(ub, hi):
                self.explore(lo, hi, ub)
        return self.best


def pareto_rows(u: pl.DataFrame) -> pl.DataFrame:
    """Rows of each pair not beaten by another row of the same pair on both scores."""
    return (u.sort(["pair", "ppm", "score"], descending=[False, False, True])
             .with_columns(prev=pl.col("score").cum_max().shift(1).over("pair"))
             .filter(pl.col("prev").is_null() | (pl.col("score") > pl.col("prev")))
             .drop("prev"))


def search_peptide_level(df: pl.DataFrame, fdr_max: float = FDR_MAX) -> FilterResult:
    """df: columns peptide, isDecoy, msmsScore, absParentMassErrorPPM."""
    u = (df.select("peptide", "isDecoy", pl.col("msmsScore").alias("score"),
                   pl.col("absParentMassErrorPPM").alias("ppm")).unique())
    if u.height == 0:
        raise InputError("peptide-level FDR: no PSMs")
    pairs = u.select("peptide", "isDecoy").unique().sort("peptide", "isDecoy").with_row_index("pair")
    u = u.join(pairs, on=["peptide", "isDecoy"], how="left")
    all_scores_desc = np.unique(u.get_column("score").to_numpy())[::-1]
    all_ppm_asc = np.unique(u.get_column("ppm").to_numpy())
    p = pareto_rows(u.select("pair", "score", "ppm"))
    decoy_pair = pairs.get_column("isDecoy").to_numpy()
    s = _PeptideSearch(p.get_column("pair").to_numpy().astype(np.int64), decoy_pair,
                       p.get_column("score").to_numpy(), p.get_column("ppm").to_numpy(), fdr_max)
    n, k, j = s.run()
    if n < 0:
        raise InputError(f"peptide-level FDR: no pair of thresholds gives FDR <= {fdr_max}")
    m_kept, s_kept = float(s.ppm_vals[k]), float(s.scores_desc[j])
    cut_m = _next_above(all_ppm_asc, m_kept)
    cut_s = _next_below(all_scores_desc, s_kept)
    t, d = count_pairs(u, cut_m, cut_s)
    if t + d != n:  # internal consistency check
        raise RuntimeError(f"peptide-level FDR search: n={n} but the cutoffs keep {t + d}")
    return FilterResult(
        "peptide", {"absParentMassErrorPPM": cut_m, "msmsScore": cut_s}, t, d, "exact",
        {"rows": u.height, "pareto_rows": p.height, "pairs": int(len(decoy_pair)),
         "mass_candidates": s.K, "score_candidates": s.J, "evaluations": s.evaluations,
         "kept_ppm_max": m_kept, "kept_score_min": s_kept})


def count_pairs(u: pl.DataFrame, cut_m: float, cut_s: float) -> tuple[int, int]:
    kept = u.filter((pl.col("ppm") < cut_m) & (pl.col("score") > cut_s))
    pairs = kept.select("peptide", "isDecoy").unique()
    dec = int(pairs.get_column("isDecoy").sum())
    return pairs.height - dec, dec


def evaluate_fixed(df: pl.DataFrame, feature: str, conds: dict[str, tuple[str, float]]) -> tuple[int, int]:
    """T and D for a fixed filter: conds = {column: (operator, threshold)}."""
    expr = pl.lit(True)
    for col, (op, thr) in conds.items():
        expr = expr & (pl.col(col) < thr if op == "<" else pl.col(col) > thr)
    pairs = df.filter(expr).select(feature, "isDecoy").unique()
    dec = int(pairs.get_column("isDecoy").sum())
    return pairs.height - dec, dec
