"""Protein identifiers, redundant and non-inferable proteins, parsimony, coverage
(plan R4 steps 9, 11, 12, 14, 15)."""

from __future__ import annotations

import heapq
from collections import Counter, defaultdict

import polars as pl

from .bundle import apply_id_rule, id_rule_expr
from .constants import DECOY_PREFIX
from .errors import InputError
from .readers import FastaEntry


def protein_lengths(fasta: list[FastaEntry]) -> pl.DataFrame:
    """Length per FASTA first word, plus the same length for its decoy XXX_<id>
    (PlexedPiper compute_num_peptides_per_1000aa()); one length per accession,
    the first entry winning, as R's pepN1000_vec[msnid$accession] does."""
    names = [e.first_word for e in fasta]
    lens = [len(e.seq) for e in fasta]
    df = pl.DataFrame({"accession": names, "Length": lens}, schema={"accession": pl.String, "Length": pl.Int64})
    empty = df.filter(pl.col("Length") == 0).get_column("accession").to_list()
    if empty:
        raise InputError(f"FASTA: {len(empty)} entries without a sequence, for example {empty[:3]}")
    dec = df.with_columns((pl.lit(DECOY_PREFIX + "_") + pl.col("accession")).alias("accession"))
    out = pl.concat([df, dec]).unique("accession", keep="first", maintain_order=True)
    return out.with_columns(pl.col("accession").cast(pl.Categorical))


def check_accessions_in_fasta(psms: pl.DataFrame, fasta: list[FastaEntry]) -> None:
    """Every accession of the PSM table (decoys: without their XXX_ prefix) must be in
    the FASTA: PlexedPiper would drop the others without a message (plan R6)."""
    names = {e.first_word for e in fasta}
    accs = psms.select(pl.col("accession").unique().cast(pl.String)).get_column("accession").to_list()
    prefix = DECOY_PREFIX + "_"
    missing = [a for a in accs if a not in names and not (a.startswith(prefix) and a[len(prefix):] in names)]
    if missing:
        raise InputError(f"{len(missing)} PHRP protein(s) are not in the FASTA given with -f, for example "
                         f"{missing[:3]}: was the search run with another FASTA?")


def peptides_per_1000aa(psms: pl.DataFrame, lengths: pl.DataFrame) -> pl.DataFrame:
    counts = (psms.select("accession", "peptide", "isDecoy").unique()
              .group_by("accession").len("pepN").with_columns(pl.col("pepN").cast(pl.Float64)))
    lengths = lengths.with_columns(pl.col("accession").cast(psms.schema["accession"]))
    val = counts.join(lengths, on="accession", how="inner").select(
        "accession", (1000 * pl.col("pepN") / pl.col("Length")).alias("peptides_per_1000aa"))
    return psms.join(val, on="accession", how="left", maintain_order="left")


def apply_id_rule_psms(psms: pl.DataFrame, fasta: list[FastaEntry], database: str
                       ) -> tuple[pl.DataFrame, dict[str, str], int]:
    """ID rule on the PSM table and the FASTA (run_plexedpiper.R:184-206).
    GENCODE: only the first header of an ENSP ID is kept; PSMs on the others are
    removed. Returns PSMs, {protein_id: sequence} and the PSM rows removed."""
    kept_words: set[str] | None = None
    seqs: dict[str, str] = {}
    dup_ids: list[str] = []
    counts = Counter(e.first_word for e in fasta)
    rep = sorted(w for w, n in counts.items() if n > 1)
    if rep:
        raise InputError(f"FASTA: {len(rep)} repeated entry names (first words), for example {rep[:3]}")
    for e in fasta:
        if e.first_word.startswith(DECOY_PREFIX + "_"):
            continue  # decoys were removed from the PSM table before this step
        pid = apply_id_rule(database, e.first_word)
        if pid in seqs:
            dup_ids.append(e.first_word)
            continue
        seqs[pid] = e.seq
    removed = 0
    if dup_ids and database != "GENCODE":
        raise InputError(f"FASTA: {len(dup_ids)} entries give a protein ID already used, "
                         f"for example {dup_ids[:3]}")
    # The rule is applied once per distinct accession, then joined.
    accs = psms.select(pl.col("accession").unique())
    accs = accs.with_columns(id_rule_expr(database, pl.col("accession").cast(pl.String))
                             .cast(pl.Categorical).alias("_new"))
    if database == "GENCODE":
        kept_words = {e.first_word for e in fasta if not e.first_word.startswith(DECOY_PREFIX + "_")} - set(dup_ids)
        accs = accs.filter(pl.col("accession").cast(pl.String).is_in(list(kept_words)))
        before = psms.height
        psms = psms.join(accs, on="accession", how="inner", maintain_order="left")
        removed = before - psms.height
    else:
        psms = psms.join(accs, on="accession", how="left", maintain_order="left")
    psms = psms.with_columns(pl.col("_new").alias("accession")).drop("_new")
    return psms, seqs, removed


def redundant_accessions(psms: pl.DataFrame) -> pl.DataFrame:
    """Per peptide: all its accessions, sorted (intended difference 7), joined by ','.
    Returns a lookup table (peptide, redundantAccessions)."""
    return (psms.select("accession", "peptide").unique()
            .group_by("peptide")
            .agg(pl.col("accession").cast(pl.String).sort().str.join(",").alias("redundantAccessions")))


def noninferable_proteins(psms: pl.DataFrame) -> pl.DataFrame:
    """Accessions with exactly the same set of peptides form a group; each gets the
    sorted list of its group, joined by ','. Returns (accession, noninferableProteins)."""
    sig = (psms.select("accession", "peptide").unique()
           .group_by("accession").agg(pl.col("peptide").cast(pl.String).sort().str.join(",").alias("_sig")))
    grp = sig.group_by("_sig").agg(pl.col("accession").cast(pl.String).sort().str.join(",")
                                   .alias("noninferableProteins"))
    return sig.join(grp, on="_sig").select("accession", "noninferableProteins")


def _greedy(rows: list[tuple[str, str]]) -> list[tuple[str, str]]:
    """MSnID infer_acc(): repeatedly take the accession with the most remaining
    sequences; ties go to the accession whose first remaining row comes first in
    `rows` (data.table's `.N by accession` + which.max)."""
    acc_rows: dict[str, list[int]] = defaultdict(list)
    pep_accs: dict[str, list[str]] = defaultdict(list)
    for i, (pep, acc) in enumerate(rows):
        acc_rows[acc].append(i)
        pep_accs[pep].append(acc)
    count = {a: len(r) for a, r in acc_rows.items()}
    ptr = dict.fromkeys(acc_rows, 0)
    removed: set[str] = set()

    def first_row(a: str) -> int:
        lst, k = acc_rows[a], ptr[a]
        while k < len(lst) and rows[lst[k]][0] in removed:
            k += 1
        ptr[a] = k
        return lst[k] if k < len(lst) else len(rows)

    heap = [(-count[a], acc_rows[a][0], a) for a in acc_rows]
    heapq.heapify(heap)
    selected: list[tuple[str, str]] = []
    while heap:
        neg, first, a = heapq.heappop(heap)
        if count[a] == 0:
            continue
        cur_first = first_row(a)
        if -neg != count[a] or first != cur_first:
            heapq.heappush(heap, (-count[a], cur_first, a))
            continue
        peps = [rows[i][0] for i in acc_rows[a] if rows[i][0] not in removed]
        for pep in peps:
            selected.append((pep, a))
            removed.add(pep)
            for b in pep_accs[pep]:
                count[b] -= 1
    return selected


def infer_parsimonious(psms: pl.DataFrame, unique_only: bool, prior: list[str],
                       refine_prior: bool) -> tuple[pl.DataFrame, dict]:
    """MSnID infer_parsimonious_accessions() on unique (pepSeq, accession) pairs."""
    # Sorted as text in byte order (data.table's C-locale setorder), whatever the
    # storage type of the columns.
    x = (psms.select(pl.col("pepSeq").cast(pl.String), pl.col("accession").cast(pl.String))
         .unique().sort("accession", "pepSeq"))
    info: dict = {"pairs": x.height}
    if unique_only:
        keep = x.group_by("pepSeq").len().filter(pl.col("len") == 1).select("pepSeq")
        res = x.join(keep, on="pepSeq", how="semi")
    else:
        prior_set = set(prior)
        rows = list(zip(x.get_column("pepSeq").to_list(), x.get_column("accession").to_list()))
        xp: list[str] = []
        seen: set[str] = set()
        for pep, acc in rows:
            if acc in prior_set and pep not in seen:
                seen.add(pep)
                xp.append(pep)
        by_pep: dict[str, list[str]] = defaultdict(list)
        for pep, acc in rows:
            if pep in seen:
                by_pep[pep].append(acc)
        # x[xp, on = .(pepSeq)]: for each prior sequence in xp order, its rows in x order
        res_prior = [(pep, acc) for pep in xp for acc in by_pep[pep] if acc in prior_set]
        if refine_prior:
            res_prior = _greedy(res_prior)
        current = [(pep, acc) for pep, acc in rows if pep not in seen]
        res_current = _greedy(current)
        info.update(prior_sequences=len(xp), prior_pairs=len(res_prior),
                    prior_accessions=len({a for _, a in res_prior}))
        res = pl.DataFrame(res_prior + res_current, schema={"pepSeq": pl.String, "accession": pl.String},
                           orient="row")
    res = res.with_columns(pl.col(c).cast(psms.schema[c]) for c in ("pepSeq", "accession"))
    out = psms.join(res, on=["pepSeq", "accession"], how="semi", maintain_order="left")
    info["selected_accessions"] = res.get_column("accession").n_unique()
    return out, info


def choose_canonical(psms: pl.DataFrame, noninferable: pl.DataFrame, canonical: set[str],
                     contaminants: set[str] = frozenset(), prior: set[str] = frozenset(),
                     site_check=None) -> tuple[pl.DataFrame, dict]:
    """After inference: each chosen protein is replaced by the canonical member of its group of
    indistinguishable proteins (the same peptides, `noninferable`), the first canonical one in
    alphabetical order when there are several; a group without a canonical member keeps its
    protein (PlexedPiper's choice, the first in alphabetical order).
    A group that contains a contaminant is named after its contaminant (the first in alphabetical
    order when there are several), so it is flagged by is_contaminant: the contamination takes
    priority over the canonical member (decision of 2026-12-06; the peptides cannot tell a
    contaminant from the host protein, for example human keratin or albumin of the contaminant
    list against the host's own, or bovine proteins against conserved rat or human ones). In PTM
    runs, a protein chosen through the prior keeps its name when none of the group's contaminants
    is among the prior's proteins: the global table separated the host protein from the
    contaminant with peptides the contaminant lacks (decision of 2026-12-07). When a contaminant
    is in the prior too, the group is named after it (the first such contaminant), as in the
    global table.
    Exceptions, which keep PlexedPiper's choice:
    - a protein chosen through the prior (the proteins of the global run, for PTMs) is replaced
      only by a canonical member that is in the prior too, so that it keeps matching the global
      table;
    - a group with two or more chosen proteins (with -r false, every prior protein keeps its
      peptides);
    - PTM runs (`site_check(old, new)` given): a group whose peptides would fall into other sites
      on the new protein (isoforms that differ in repeated stretches), so that every intensity
      and ratio stays the same.
    Group members are read from noninferableProteins and kept only if they are accessions of the
    table, so that a comma inside an ID cannot invent a member.
    The members of a group share all their peptides, so the peptides of the protein do not
    change. Run before coverage and site mapping, which read the protein's sequence: PTM sites
    are placed on the new protein's sequence."""
    group = dict(noninferable.select(pl.col("accession").cast(pl.String), "noninferableProteins").iter_rows())
    chosen = psms.get_column("accession").cast(pl.String).unique().to_list()
    chosen_set = set(chosen)
    new: dict[str, str] = {}
    info = {"groups_of_2_or_more": 0, "renamed": 0, "groups_with_contaminant": 0,
            "renamed_to_contaminant": 0, "groups_without_canonical": 0, "groups_with_several_canonical": 0,
            "kept_for_the_prior": 0, "host_kept_for_the_prior": 0, "groups_with_several_chosen": 0,
            "kept_sites_differ": 0}
    for acc in chosen:
        members = [m for m in group[acc].split(",") if group.get(m) == group[acc]] if acc in group else [acc]
        if len(members) < 2 or acc not in members:
            continue
        info["groups_of_2_or_more"] += 1
        if len(chosen_set.intersection(members)) > 1:
            info["groups_with_several_chosen"] += 1
            continue
        conts = sorted(m for m in members if m in contaminants)
        if conts:  # the contamination takes priority over the canonical member
            info["groups_with_contaminant"] += 1
            if acc in contaminants:
                continue
            if acc in prior:  # unless the global table has the host protein without the contaminant
                conts = [m for m in conts if m in prior]
                if not conts:
                    info["host_kept_for_the_prior"] += 1
                    continue
            if site_check is not None and not site_check(acc, conts[0]):
                info["kept_sites_differ"] += 1
                continue
            new[acc] = conts[0]
            info["renamed_to_contaminant"] += 1
            continue
        if acc in prior:
            members = [m for m in members if m in prior]
        cands = sorted(m for m in members if m in canonical)
        if acc in prior and not cands and any(m in canonical for m in group[acc].split(",") if m in group):
            info["kept_for_the_prior"] += 1
            continue
        if not cands:
            info["groups_without_canonical"] += 1
            continue
        info["groups_with_several_canonical"] += len(cands) > 1
        pick = acc if acc in cands else cands[0]
        if pick != acc and site_check is not None and not site_check(acc, pick):
            info["kept_sites_differ"] += 1
            continue
        if pick != acc:
            new[acc] = pick
    info["renamed"] = len(new)
    clash = (set(new.values()) & (set(chosen) - set(new))) or len(set(new.values())) != len(new)
    if clash:
        raise RuntimeError("canonical choice: two chosen proteins would get the same name")
    if not new:
        return psms, info
    dtype = psms.schema["accession"]
    col = pl.col("accession").cast(pl.String).replace(new).cast(dtype)
    return psms.with_columns(col.alias("accession")), info


def accession_coverage(psms: pl.DataFrame, seqs: dict[str, str]) -> pl.DataFrame:
    """MSnID compute_accession_coverage(): each clean sequence is placed at its first
    match; coverage = 100 x residues covered by the union / protein length.
    Stops if an accession is not in the FASTA or a sequence does not match it."""
    pairs = psms.select("accession", "pepSeq").unique().sort("accession", "pepSeq")
    missing = [a for a in pairs.get_column("accession").unique().to_list() if a not in seqs]
    if missing:
        raise InputError(f"{len(missing)} accession(s) not in the FASTA, for example {missing[:3]}")
    by_acc: dict[str, list[tuple[int, int]]] = defaultdict(list)
    unmapped = []
    for acc, pep in pairs.iter_rows():
        start = seqs[acc].find(pep)
        if start < 0:
            unmapped.append((acc, pep))
            continue
        by_acc[acc].append((start, start + len(pep)))
    if unmapped:
        raise InputError(f"{len(unmapped)} peptide(s) not found in their protein sequence, "
                         f"for example {unmapped[:3]}")
    cov = []
    for acc, iv in by_acc.items():
        iv.sort()
        covered, cur_s, cur_e = 0, iv[0][0], iv[0][1]
        for s, e in iv[1:]:
            if s > cur_e:
                covered += cur_e - cur_s
                cur_s, cur_e = s, e
            else:
                cur_e = max(cur_e, e)
        covered += cur_e - cur_s
        cov.append((acc, 100.0 * covered / len(seqs[acc])))
    cov_df = pl.DataFrame(cov, schema={"accession": pl.String, "percentAACoverage": pl.Float64}, orient="row")
    cov_df = cov_df.with_columns(pl.col("accession").cast(psms.schema["accession"]))
    return psms.join(cov_df, on="accession", how="left", maintain_order="left")
