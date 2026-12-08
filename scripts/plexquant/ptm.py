"""PTM sites and flanking sequences (MSnID map_mod_sites(), extract_sequence_window();
plan R4 step 16).

- The peptide is placed at its first match in the protein.
- SiteID: accession, '-', then for each site: residue, position, residue in lower
  case (for example NP_001002823.2-S2624s, P12345-S23sT25t).
- Flanking sequence: 7 residues on each side, '-' past the protein ends, the site
  in lower case; several sites joined by '|'.

Intended difference: the peptide is matched with the full alphabet of the clean
sequence (ARNDCEQGHILKMFPSTWYVBUZXO), so peptides with U (selenocysteine) map;
MSnID removes those letters and the peptide no longer matches its protein. A
peptide that does not match its protein, or an accession not in the FASTA, stops
the run instead of being dropped.
"""

from __future__ import annotations

import polars as pl

from .constants import FLANK_RADIUS, PEPTIDE_LETTERS
from .errors import InputError


def _sites(peptide: str, symbol: str, protein: str) -> tuple[list[int], str] | None:
    """1-based site positions and the residues; None if the peptide has no site."""
    middle = peptide[2:-2]
    letters = set(PEPTIDE_LETTERS)
    clean = "".join(ch for ch in middle if ch in letters)
    first = protein.find(clean)
    if first < 0:
        raise ValueError
    locs: list[int] = []
    residues = []
    pos = 0
    for ch in middle:
        if ch == symbol:
            if pos == 0:
                raise InputError(f"Peptide {peptide}: PTM symbol before the first residue")
            locs.append(first + pos)  # 1-based position of the residue before the symbol
            residues.append(clean[pos - 1])
        elif ch in letters:
            pos += 1
    if not locs:
        return None
    return locs, "".join(residues)


def same_site_grouping(peptides: list[str], symbol: str, protein_a: str, protein_b: str) -> bool:
    """True when the peptides fall into the same sites on both proteins (map_sites places each
    peptide at its first match): the peptides that share a site on one protein share one on the
    other, and no other. False if a peptide does not match one of them."""
    def grouping(protein: str) -> set[frozenset[str]] | None:
        by_site: dict[tuple, list[str]] = {}
        for pep in peptides:
            try:
                res = _sites(pep, symbol, protein)
            except ValueError:
                return None
            if res is not None:
                by_site.setdefault(tuple(res[0]), []).append(pep)
        return {frozenset(v) for v in by_site.values()}
    a, b = grouping(protein_a), grouping(protein_b)
    return a is not None and a == b


def flanking(protein: str, locs: list[int], radius: int = FLANK_RADIUS) -> str:
    n = len(protein)
    out = []
    for k in locs:
        left = protein[max(k - radius, 1) - 1: k - 1]
        if k - radius < 1:
            left = "-" * (1 - (k - radius)) + left
        right = protein[k: min(k + radius, n)]
        if k + radius > n:
            right = right + "-" * (k + radius - n)
        out.append(left + protein[k - 1].lower() + right)
    return "|".join(out)


def map_sites(psms: pl.DataFrame, seqs: dict[str, str], symbol: str,
              residues: str | None = None) -> tuple[pl.DataFrame, dict]:
    pairs = psms.select("accession", "peptide").unique()
    missing = sorted({a for a in pairs.get_column("accession").to_list() if a not in seqs})
    if missing:
        raise InputError(f"{len(missing)} accession(s) not in the FASTA, for example {missing[:3]}")
    rows = []
    unmapped = []
    wrong: list[str] = []
    no_site = 0
    for acc, pep in pairs.iter_rows():
        try:
            res = _sites(pep, symbol, seqs[acc])
        except ValueError:
            unmapped.append((acc, pep))
            continue
        if res is None:
            no_site += 1
            continue
        locs, aas = res
        if residues and any(aa not in residues for aa in aas):
            wrong.append(pep)
            continue
        site_id = acc + "-" + "".join(f"{aa}{loc}{aa.lower()}" for aa, loc in zip(aas, locs))
        rows.append((acc, pep, site_id, flanking(seqs[acc], locs)))
    if unmapped:
        raise InputError(f"{len(unmapped)} peptide(s) not found in their protein sequence, "
                         f"for example {unmapped[:3]}")
    if wrong:
        raise InputError(f"{len(wrong)} peptide(s) carry the PTM symbol '{symbol}' on a residue other "
                         f"than {residues}, for example {sorted(set(wrong))[:3]}")
    sites = pl.DataFrame(rows, schema={"accession": pl.String, "peptide": pl.String,
                                       "SiteID": pl.String, "sequenceWindow": pl.String}, orient="row")
    sites = sites.with_columns(pl.col(c).cast(psms.schema[c]) for c in ("accession", "peptide"))
    sites = sites.with_columns(pl.col("SiteID").cast(pl.Categorical))
    out = psms.join(sites, on=["accession", "peptide"], how="inner", maintain_order="left")
    return out, {"peptides_without_site": no_site}
