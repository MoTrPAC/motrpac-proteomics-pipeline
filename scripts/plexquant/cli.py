"""Command line: the MoTrPAC path of PlexedPiper 0.4.1 run_plexedpiper(), step by step
(plan R4), with the changes listed in plan R6 ("Intended differences").

The options are those of scripts/pp.R, plus:
  --bundle-manifest/--bundle-table  database bundle (annotation and canonical proteins);
                      without them the run stops, unless --no-annotation is given
  --no-annotation     debugging only: run without a bundle (no gene annotation, no
                      canonical choice, is_contaminant by PlexedPiper's rule)
  --protein-choice    canonical (default): name each group of indistinguishable
                      proteins after its canonical member; a group with a
                      contaminant after the contaminant (in PTM runs, the global
                      table's protein when the global table has it without the
                      contaminant); first: the first in alphabetical order, as
                      PlexedPiper 0.4.1 (for comparisons)
  --moddefs           PHRP *_ModDefs.txt of each batch, only for PTM results without
                      PHRP's *_syn_ModSummary.txt files (which are read by default);
                      '-' for a batch that has them
  --min-annotation    stop if fewer non-contaminant proteins have a gene symbol
                      or an Entrez ID (default 0.9)
  --fixed-filters     test only: use given FDR filters instead of the search

A raw file of fractions.txt without its PHRP or MASIC results is left out with a warning,
as PlexedPiper does; a whole plex without results stops the run. Besides the two
tables and the run manifest, each run writes PIPELINE-REPORT-<prefix>.md, a short report
for people (raw files left out, FDR filters, PSM counts, tables, warnings).
"""

from __future__ import annotations

import argparse
import datetime as dt
import logging
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl

from . import __version__
from .annotate import annotation_coverage, load_bundle, no_annotation_table
from .constants import (ASSAYS, FDR_MAX, INTERFERENCE_SCORE_MIN, MASIC_SICSTATS_SUFFIX, MODSUMMARY_SUFFIX,
                        PEPTIDE_LETTERS, PTM_ASSAYS)
from .errors import InputError
from .fdr import FilterResult, evaluate_fixed, search_one_score, search_peptide_level
from .inference import (accession_coverage, apply_id_rule_psms, check_accessions_in_fasta, choose_canonical,
                        infer_parsimonious, noninferable_proteins, peptides_per_1000aa, protein_lengths,
                        redundant_accessions)
from .manifest import RunRecord, md5sum
from .report import write_report
from .psm import (add_scores, best_ptm_location, build_psm_table, check_peptides,
                  correct_peak_selection, ptm_filter)
from .ptm import map_sites, same_site_grouping
from .quant import crosstab, parse_references
from .readers import (ModDef, _ascore_files, _masic_files, _phrp_files, list_ascore, list_masic, list_phrp,
                      read_ascore, read_fasta, read_masic_folder, read_moddefs, read_phrp, read_prior,
                      require_file)
from .study_design import read_study_design
from .tables import ANNOTATION_COLUMNS, assemble, summaries, write_table

log = logging.getLogger("plexquant")


def _bool(text: str) -> bool:
    t = text.strip().upper()
    if t in ("TRUE", "T"):
        return True
    if t in ("FALSE", "F"):
        return False
    raise argparse.ArgumentTypeError(f"expected true or false, got '{text}'")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="plexquant", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-p", dest="assay", required=True, type=str.lower, choices=ASSAYS)
    ap.add_argument("-i", dest="phrp", required=True, help="PHRP folder (batch 1)")
    ap.add_argument("-b", dest="phrp2", help="PHRP folder (batch 2)")
    ap.add_argument("-j", dest="masic", required=True, help="MASIC folder (batch 1)")
    ap.add_argument("-e", dest="masic2", help="MASIC folder (batch 2)")
    ap.add_argument("-a", dest="ascore", help="AScore folder (batch 1, PTMs)")
    ap.add_argument("-k", dest="ascore2", help="AScore folder (batch 2, PTMs)")
    ap.add_argument("-f", dest="fasta", required=True)
    ap.add_argument("-s", dest="study_design", required=True)
    ap.add_argument("-c", dest="species", required=True)
    ap.add_argument("-d", dest="database", required=True, type=str.upper,
                    choices=["REFSEQ", "UNIPROT", "GENCODE"])
    ap.add_argument("-g", dest="prior", default="no-prior",
                    help="ratio table of the matching global proteome run, or no-prior")
    ap.add_argument("-u", dest="unique_only", type=_bool, default=False)
    ap.add_argument("-r", dest="refine_prior", type=_bool, default=True)
    ap.add_argument("-n", dest="prefix")
    ap.add_argument("-o", dest="output", required=True)
    ap.add_argument("--bundle-manifest", help="database bundle of the FASTA: <name>.manifest.json")
    ap.add_argument("--bundle-table", help="database bundle of the FASTA: <name>.annotation.tsv")
    ap.add_argument("--no-annotation", action="store_true",
                    help="debugging only: run without a database bundle (annotation columns empty, no "
                         "canonical protein choice, is_contaminant by PlexedPiper's rule)")
    ap.add_argument("--protein-choice", choices=["canonical", "first"],
                    help="name of a group of indistinguishable proteins: its canonical member (default; a group "
                         "with a contaminant is named after the contaminant, except in PTM runs when the global "
                         "table has the protein without it), or the first in alphabetical order as "
                         "PlexedPiper 0.4.1 (default with --no-annotation)")
    ap.add_argument("--moddefs", action="append", default=[],
                    help="PHRP ModDefs file, one per batch in batch order, for PTM results "
                         "without *_syn_ModSummary.txt files ('-' for a batch that has them)")
    ap.add_argument("--min-annotation", type=float, default=0.9)
    ap.add_argument("--no-md5-inputs", dest="md5_inputs", action="store_false",
                    help="do not record the MD5 of the PHRP, MASIC and AScore files in the run manifest")
    ap.add_argument("--fixed-filters", help=argparse.SUPPRESS)
    ap.add_argument("--timestamp", help=argparse.SUPPRESS)
    ap.add_argument("--dump-search-input", help=argparse.SUPPRESS)
    ap.add_argument("--dump-psms", help=argparse.SUPPRESS)
    ap.add_argument("--version", action="version", version=f"plexquant {__version__}")
    return ap


def _counts(psms: pl.DataFrame) -> dict:
    return {"rows": psms.height,
            "psms": psms.select("Dataset", "Scan", "peptide").unique().height,
            "peptides": psms.get_column("peptide").n_unique(),
            "accessions": psms.get_column("accession").n_unique()}


def _parse_fixed_filters(path: str) -> dict[str, dict[str, tuple[str, float]]]:
    """Harness filters.tsv (rows with stage 'final'): the filter strings PlexedPiper applied."""
    require_file(path)
    try:
        df = pl.read_csv(path, separator="\t", quote_char=None, infer_schema=False)
        out: dict[str, dict[str, tuple[str, float]]] = {}
        for level, stage, text in df.select("level", "stage", "filter_string").iter_rows():
            if stage != "final":
                continue
            if not level or not text:
                raise InputError(f"--fixed-filters: a final row without level or filter_string ({level})")
            if level in out:
                raise InputError(f"--fixed-filters: two final rows for {level}")
            clause = r"\((\w+) ([<>]) ([-+0-9.eE]+|Inf|-Inf)\)"
            if not re.fullmatch(rf"{clause}( & {clause})*", text):
                raise InputError(f"--fixed-filters: cannot read the filter '{text}'")
            conds = re.findall(clause, text)
            if len({c for c, _, _ in conds}) != len(conds):
                raise InputError(f"--fixed-filters: repeated condition in '{text}'")
            out[level] = {c: (op, float(v)) for c, op, v in conds}
    except (pl.exceptions.PolarsError, ValueError) as e:
        raise InputError(f"--fixed-filters {path}: {e}") from e
    return out


def _mod_sources(phrp_folders: list[str], moddefs: list[str]
                 ) -> tuple[list[tuple[str, list[Path]]], list[dict[Path, str]]]:
    """The files that give the modification symbols of each batch, and for each batch
    the dataset of each of its ModSummary files (empty for a batch given by --moddefs).

    PHRP's *_syn_ModSummary.txt file of each dataset, next to its *_syn.txt file,
    records the symbols PHRP wrote. The ModDefs file PHRP was given is not enough:
    PHRP also gives a symbol to the modifications of the MS-GF+ parameter file that
    the ModDefs file does not list (the production ac and ub ModDefs files have no
    AcNoTMT or Ubiq_02 line, and PHRP wrote '#' for them). --moddefs is for older
    results without ModSummary files; '-' stands for a batch that has them."""
    out: list[tuple[str, list[Path]]] = []
    owners: list[dict[Path, str]] = []
    for i, folder in enumerate(phrp_folders):
        md = moddefs[i] if moddefs and moddefs[i] != "-" else None
        pairs = [(d, p.with_name(p.name[: -len(".txt")] + MODSUMMARY_SUFFIX)) for d, p in _phrp_files(folder)]
        present = [(d, p) for d, p in pairs if p.is_file()]
        if present and md:
            raise InputError(f"{folder} holds PHRP ModSummary files, which record the modification "
                             "symbols PHRP wrote: do not give a --moddefs file for this batch ('-' instead)")
        if present:
            missing = [p.name for d, p in pairs if not p.is_file()]
            if missing:
                raise InputError(f"{len(missing)} PHRP file(s) of {folder} have no ModSummary file, "
                                 f"for example {missing[:3]}")
            out.append((f"the PHRP ModSummary files of batch {i + 1}", [p for _, p in present]))
            owners.append({p: d for d, p in present})
        elif md:
            out.append((f"the ModDefs file {Path(md).name}", [Path(md)]))
            owners.append({})
        else:
            raise InputError(f"{folder} has no PHRP *_syn_ModSummary.txt files, which record the "
                             "modification symbols PHRP wrote: copy them next to the *_syn.txt files "
                             "(or, for older results without them, give --moddefs for the batch)")
    return out, owners


_MASS_TOL = 0.001  # Da: ModDefs and ModSummary write the same mass to about 1e-5
_TERMINAL_N, _TERMINAL_C = set("<["), set(">]")


def _batch_mods(label: str, files: list[Path]
                ) -> tuple[list[ModDef], dict[Path, dict[str, frozenset]], set[str], dict[str, float]]:
    """The dynamic modifications of one batch over its files, those of each file
    (symbol -> residues), the symbols of its static modifications, and the static mass
    on each residue (for example TMT on K and the N-terminus). A dynamic symbol
    must be a mark (not a letter, digit, space, '.', '-' or a terminus code), have
    residues and a name, and mean one modification of one mass in all files."""
    names: dict[str, set[str]] = {}
    residues: dict[str, set[str]] = {}
    masses: dict[str, list[float]] = {}
    static: set[str] = set()
    static_mods: dict[tuple[str, str], float] = {}  # (residue, name) -> mass
    per_file: dict[Path, dict[str, frozenset]] = {}
    for f in files:
        defs: dict[str, set[str]] = {}
        for m in read_moddefs(f):
            if m.kind != "D":
                static.add(m.symbol)
                for r in m.residues:
                    static_mods[(r, m.name)] = m.mass
                continue
            if m.symbol.isalnum() or m.symbol.isspace() or m.symbol in ".-<>[]":
                raise InputError(f"{label}: '{m.symbol}' cannot be the symbol of a dynamic modification "
                                 f"({m.name}, {Path(f).name})")
            if not m.residues or not m.name:
                raise InputError(f"{label}: dynamic modification '{m.symbol}' needs residues and a name "
                                 f"({Path(f).name})")
            names.setdefault(m.symbol, set()).add(m.name)
            residues.setdefault(m.symbol, set()).update(m.residues)
            masses.setdefault(m.symbol, []).append(m.mass)
            defs.setdefault(m.symbol, set()).update(m.residues)
        per_file[Path(f)] = {k: frozenset(v) for k, v in defs.items()}
    for s, n in names.items():
        if len(n) > 1:
            raise InputError(f"Symbol '{s}' means {sorted(n)} in {label}")
        if s in static:
            raise InputError(f"Symbol '{s}' is both a static and a dynamic modification in {label}")
        if max(masses[s]) - min(masses[s]) > _MASS_TOL:
            raise InputError(f"Symbol '{s}' ({next(iter(n))}) has masses {sorted(set(masses[s]))} in {label}")
    mods = [ModDef(s, masses[s][0], "".join(sorted(residues[s])), "D", next(iter(names[s]))) for s in names]
    static_mass: dict[str, float] = {}
    for (r, _), mass in static_mods.items():
        static_mass[r] = static_mass.get(r, 0.0) + mass
    return mods, per_file, static, static_mass


def _ptm_symbol(assay: str, sources: list[tuple[str, list[Path]]],
                record: RunRecord) -> tuple[str, list[str], dict]:
    """PTM symbol from the modification definitions of each batch (plan R6 'PTM symbols';
    see _mod_sources), chosen over all batches: PlexedPiper's symbol if any batch uses it
    for the assay's modification, else the first one. The other symbols of the assay's
    modifications (ub: '@') are replaced by it. Over the batches, every other symbol must
    keep one meaning and kind (it stays in the peptide keys), and a modification one mass."""
    settings = PTM_ASSAYS[assay]
    per_batch = []
    batch_mods: list[list[ModDef]] = []
    file_defs: list[dict[Path, dict[str, frozenset]]] = []
    statics: list[set[str]] = []
    static_masses: list[dict[str, float]] = []
    symbols: list[str] = []
    for label, files in sources:
        mods, per_file, static, static_mass = _batch_mods(label, files)
        hits = [m for m in mods if m.name in settings.mod_names]
        if not hits:
            raise InputError(f"No {assay} modification ({', '.join(settings.mod_names)}) is defined in "
                             f"{label}: these are not {assay} results")
        bad_res = [m for m in hits if not set(m.residues) <= set(settings.residues)]
        if bad_res:
            raise InputError(f"{label}: {bad_res[0].name} on residues "
                             f"{bad_res[0].residues}, expected {settings.residues}")
        symbols += [m.symbol for m in hits if m.symbol not in symbols]
        batch_mods.append(mods)
        file_defs.append(per_file)
        statics.append(static)
        static_masses.append(static_mass)
        per_batch.append({"source": label, "files": len(files),
                          "dynamic_mods": {m.symbol + m.residues: m.name for m in mods}})
    symbol = settings.plexedpiper_symbol if settings.plexedpiper_symbol in symbols else symbols[0]
    merge = [x for x in symbols if x != symbol]
    assay_marks = {symbol, *merge}
    meaning: dict[str, set[str]] = {}
    mass_of: dict[str, list[float]] = {}
    net: dict[tuple[str, str], list[tuple[float, str]]] = {}  # (symbol, residue) -> (net mass, name)
    for mods, smass in zip(batch_mods, static_masses):
        for m in mods:
            meaning.setdefault(m.symbol, set()).add(m.name)
            mass_of.setdefault(m.name, []).append(m.mass)
            for r in m.residues:  # the change of the residue: dynamic plus static mass
                net.setdefault((m.symbol, r), []).append((m.mass + smass.get(r, 0.0), m.name))
    for (x, r), vals in net.items():
        # other marks stay in the peptide keys: on a residue they must mean the same change
        # in every batch (CbNoTMT and CbNoTMT16 do: +43.0058 Da with TMT-11 or TMT-16 on K)
        ms = [v for v, _ in vals]
        if x not in assay_marks and max(ms) - min(ms) > 0.01:
            raise InputError(f"Symbol '{x}' on {r} means {sorted({n for _, n in vals})} (net masses "
                             f"{sorted({round(v, 4) for v in ms})}) in different batches")
    for x, names in meaning.items():
        other = names - set(settings.mod_names)
        if x in assay_marks and other:
            raise InputError(f"Symbol '{x}' is the {assay} modification in one batch but {sorted(other)} "
                             "in another")
        if any(x in st for st in statics):
            raise InputError(f"Symbol '{x}' is a dynamic modification in one batch and a static one in another")
    for name, ms in mass_of.items():
        if max(ms) - min(ms) > _MASS_TOL:
            raise InputError(f"Modification {name} has masses {sorted(set(ms))} in different batches")
    if symbol != settings.plexedpiper_symbol:
        record.warn(f"PTM symbol '{symbol}' differs from PlexedPiper's '{settings.plexedpiper_symbol}'")
    dynamic = [{m.symbol: set(m.residues) for m in mods} for mods in batch_mods]
    # residues the PTM may sit on: those of the assay's modifications
    residues = "".join(sorted({r for mods in batch_mods for m in mods
                               if m.name in settings.mod_names for r in m.residues}))
    return symbol, merge, {"batches": per_batch, "dynamic": dynamic, "residues": residues,
                           "file_defs": file_defs}


def _definition_groups(sources: list[tuple[str, list[Path]]], owners: list[dict[Path, str]],
                       mod_info: dict, phrp_folders: list[str], phrp_origin: dict[str, str]
                       ) -> list[tuple[str, list[str], dict[str, frozenset]]]:
    """(label, datasets, definitions): the datasets that share the same dynamic
    modifications. With ModSummary files, each dataset has its own file."""
    groups = []
    for i, (label, files) in enumerate(sources):
        if owners[i]:
            by_defs: dict[tuple, list[str]] = {}
            for f in files:
                defs = mod_info["file_defs"][i][f]
                by_defs.setdefault(tuple(sorted(defs.items())), []).append(owners[i][f])
            for key, ds in by_defs.items():
                groups.append((f"{label} ({len(ds)} dataset(s), for example {ds[0]})", ds, dict(key)))
        else:
            batch_ds = [d for d, f in phrp_origin.items() if f == str(phrp_folders[i])]
            groups.append((label, batch_ds, mod_info["file_defs"][i][files[0]]))
    return groups


_RESIDUE = f"[{PEPTIDE_LETTERS}]"


def _check_marks(peptides: pl.Series, defs: dict[str, frozenset], label: str) -> None:
    """Every mark in the peptides (PHRP notation: a mark follows its residue) must be a
    dynamic modification of `defs` defined on that residue; a terminal modification
    (<, [, >, ]) only before or after the first residue, or after the last one. A residue
    carries at most one mark besides a terminal one (true of 4.8 million MoTrPAC peptides)."""
    core = pl.col("p").str.slice(2, pl.col("p").str.len_chars() - 4)
    t = pl.DataFrame({"p": peptides.cast(pl.String).unique()}).select(core.alias("core"))
    toks = t.select(pl.col("core").str.extract(rf"^([^{PEPTIDE_LETTERS}]+)", 1).alias("lead"),
                    pl.col("core").str.extract_all(rf"{_RESIDUE}[^{PEPTIDE_LETTERS}]*").alias("t"))
    def bad(text: str) -> InputError:
        return InputError(f"Peptides carry {text} ({label})")
    for lead in toks.get_column("lead").drop_nulls().unique().to_list():
        for mark in lead:
            if mark not in defs or not (defs[mark] & _TERMINAL_N):
                raise bad(f"the mark '{mark}' before their first residue, which is not an N-terminal "
                          "dynamic modification")
    positions = toks.select(pl.col("t").list.first().alias("first"), pl.col("t").list.last().alias("last"),
                            pl.col("t").list.slice(1, (pl.col("t").list.len() - 2).clip(lower_bound=0)).alias("inner"))
    for where in ("first", "last", "inner"):
        col = positions.get_column(where)
        vals = col.explode() if where == "inner" else col
        for tok in sorted(vals.drop_nulls().unique().to_list()):
            residue, marks = tok[0], tok[1:]
            plain = []
            for mark in marks:
                if mark not in defs:
                    raise bad(f"the mark '{mark}' (after {residue}), which is not a dynamic modification")
                ok_n = where == "first" and bool(defs[mark] & _TERMINAL_N)
                ok_c = where == "last" and bool(defs[mark] & _TERMINAL_C)
                if residue in defs[mark]:
                    plain.append(mark)
                elif not (ok_n or ok_c):
                    raise bad(f"'{mark}' on {residue}, but it is defined on {''.join(sorted(defs[mark]))} only")
            if len(plain) > 1:
                raise bad(f"two marks on one residue ({tok})")
            if len(marks) > 1 and len(set(marks)) < len(marks):
                raise bad(f"the same mark twice on one residue ({tok})")


def _check_modinfo(ascore: pl.DataFrame, dynamic: dict[str, set[str]], label: str) -> dict:
    """AScore ModInfo (for example STY*, K#, M*) must be dynamic modifications of
    the batch (from its ModSummary or ModDefs files)."""
    vals = ascore.get_column("ModInfo").drop_nulls().unique().to_list()
    seen = {}
    for v in sorted(vals):
        if v in ("-", ""):
            continue
        res, sym = v[:-1], v[-1]
        if not res or sym not in dynamic or not set(res) <= dynamic[sym]:
            raise InputError(f"AScore ModInfo '{v}' ({label}) is not a dynamic modification of the "
                             "batch: AScore and PHRP were run with different settings")
        seen[v] = ascore.filter(pl.col("ModInfo") == v).height
    return seen


def _dump(args: argparse.Namespace, psms: pl.DataFrame, step: str, cols: list[str]) -> None:
    """Test only: the PSM table at a step, as the harness writes it (unique rows)."""
    if not args.dump_psms:
        return
    Path(args.dump_psms).mkdir(parents=True, exist_ok=True)
    keep = [c for c in cols if c in psms.columns]
    psms.select(pl.col(c).cast(pl.String) if psms.schema[c] == pl.Categorical else pl.col(c) for c in keep) \
        .unique().write_parquet(Path(args.dump_psms) / f"psms_{step}.parquet")


def run(args: argparse.Namespace) -> int:
    record = RunRecord()
    record.set("version", __version__)
    record.set("image", os.environ.get("PLEXQUANT_IMAGE"))
    record.set("revision", os.environ.get("PLEXQUANT_REVISION"))
    record.set("command", sys.argv)
    record.set("parameters", {k: v for k, v in vars(args).items()})
    assay, database, species = args.assay, args.database, args.species
    is_ptm = assay != "pr"
    phrp_folders = [f for f in (args.phrp, args.phrp2) if f]
    masic_folders = [f for f in (args.masic, args.masic2) if f]
    ascore_folders = [f for f in (args.ascore, args.ascore2) if f]
    if len(phrp_folders) != len(masic_folders):
        raise InputError("Give a MASIC folder (-e) for each PHRP folder (-b)")
    if is_ptm and len(ascore_folders) != len(phrp_folders):
        raise InputError(f"{assay}: give an AScore folder (-a, -k) for each PHRP folder")
    if is_ptm and args.moddefs and len(args.moddefs) != len(phrp_folders):
        raise InputError(f"{assay}: give one --moddefs per batch (a file, or '-' for a batch with "
                         "ModSummary files)")
    if not 0 < args.min_annotation <= 1:
        raise InputError("--min-annotation must be above 0 and at most 1 (to run without annotation, use "
                         "--no-annotation)")
    bundle_given = [p for p in (args.bundle_manifest, args.bundle_table) if p]
    if args.no_annotation:
        if bundle_given:
            raise InputError("--no-annotation runs without a bundle: do not give --bundle-manifest or "
                             "--bundle-table with it")
        if args.protein_choice == "canonical":
            raise InputError("--protein-choice canonical needs the bundle (it marks the canonical proteins)")
        args.protein_choice = "first"
        record.warn("--no-annotation: no bundle, so no gene annotation and no canonical protein choice "
                    "(debugging only; not for release)")
    elif len(bundle_given) != 2:
        raise InputError("No annotation source: give the database bundle of the FASTA (--bundle-manifest and "
                         "--bundle-table, built with python -m plexquant.bundle), or --no-annotation to run "
                         "without annotation (debugging only)")
    args.protein_choice = args.protein_choice or "canonical"
    record.set("protein_choice", args.protein_choice)
    prior_path = None if args.prior in (None, "no-prior") else args.prior
    use_prior = is_ptm and prior_path is not None and not args.unique_only
    if prior_path and not use_prior:
        record.warn("-g is ignored: " + ("pr has no prior" if not is_ptm else "-u true ignores the prior"))

    # ---- small inputs first, so that a wrong one stops the run at once
    prior, prior_members = read_prior(prior_path) if use_prior else ([], set())
    sd = read_study_design(args.study_design)
    for w in sd.warnings:
        record.warn(w)
    parse_references(sd, sd.references.get_column("PlexID").unique().to_list())  # fail early
    for role, p in (("fasta", args.fasta), ("bundle_manifest", args.bundle_manifest),
                    ("bundle_table", args.bundle_table)):
        if p is None:
            continue
        require_file(p)
        record.add_input(role, p)
    for f in ("samples", "fractions", "references"):
        record.add_input("study_design", Path(args.study_design) / f"{f}.txt")
    for p in (args.moddefs if is_ptm else []):
        if p != "-":
            require_file(p)
            record.add_input("moddefs", p)
    if use_prior:
        record.add_input("prior", prior_path)
    fasta_md5 = record.data["inputs"]["fasta"][0]["md5"]
    annotation = None
    if args.no_annotation:
        record.set("bundle", None)
    else:
        annotation, bundle_man = load_bundle(args.bundle_manifest, args.bundle_table, fasta_md5,
                                             database, species)
        record.set("bundle", {k: bundle_man.get(k) for k in ("name", "created_utc", "database", "organism_name",
                                                           "sources", "counts", "canonical")})

    # ---- datasets, from the file names. A raw file of fractions.txt without its PHRP or MASIC
    # file is left out with a warning (as PlexedPiper does); a plex without any results stops.
    phrp_origin = list_phrp(phrp_folders)
    masic_origin = list_masic(masic_folders)
    ascore_origin = list_ascore(ascore_folders) if is_ptm else {}
    frac = set(sd.fractions.get_column("Dataset").to_list())
    frac_plex = dict(sd.fractions.select("Dataset", "PlexID").iter_rows())
    have = {"PHRP": set(phrp_origin), "MASIC": set(masic_origin)}
    for kind, ds in (*have.items(), ("AScore", set(ascore_origin))):
        extra = sorted(ds - frac)
        if extra:
            raise InputError(f"{len(extra)} {kind} file(s) are not in fractions.txt, for example {extra[:3]}")
    missing = [{"dataset": d, "plex": frac_plex[d], "no_file": [k for k, ds in have.items() if d not in ds]}
               for d in sorted(frac) if any(d not in ds for ds in have.values())]
    incomplete = {m["dataset"] for m in missing}
    empty_plexes = sorted(set(frac_plex.values()) - {frac_plex[d] for d in frac - incomplete})
    if empty_plexes:
        raise InputError(f"Plex(es) {empty_plexes}: none of their raw files in fractions.txt has both a PHRP "
                         "and a MASIC file, so all their samples would be missing from the tables. Check the "
                         "study design and the raw files of the job.")
    for m in missing:
        what = {("PHRP", "MASIC"): "no PHRP and no MASIC file: it has no results and is left out",
                ("PHRP",): "no PHRP file: it has no PSMs and is left out",
                ("MASIC",): "no MASIC file: its PSMs count in the FDR and the protein inference, but it is "
                            "not quantified"}[tuple(m["no_file"])]
        record.warn(f"Raw file {m['dataset']} (plex {m['plex']}) has {what}")
    if len(phrp_folders) > 1:
        for i in range(len(phrp_folders)):
            p = {d for d, f in phrp_origin.items() if f == str(phrp_folders[i])}
            m = {d for d, f in masic_origin.items() if f == str(masic_folders[i])}
            a = {d for d, f in ascore_origin.items() if is_ptm and f == str(ascore_folders[i])}
            other = (set(phrp_origin) - p) | (set(masic_origin) - m)  # datasets of the other batch
            if (p - incomplete) != (m - incomplete) or (m & other) or ((a - incomplete) - p) or (a & other):
                raise InputError(f"Batch {i + 1}: the PHRP, MASIC and AScore folders do not hold the same "
                                 "datasets: give the folders (and --moddefs) in the same batch order")
    record.set("datasets", {"fractions": len(frac), "with_results": len(frac - incomplete), "missing": missing})
    mod_sources, owners = _mod_sources(phrp_folders, args.moddefs) if is_ptm else ([], [])
    symbol, merge, mod_info = (_ptm_symbol(assay, mod_sources, record) if is_ptm else (None, [], {}))
    groups = _definition_groups(mod_sources, owners, mod_info, phrp_folders, phrp_origin) if is_ptm else []

    # ---- the result files that will be read, with their MD5 (after the fast checks)
    consumed = {"PHRP": [p for f in phrp_folders for _, p in _phrp_files(f)],
                "MASIC": [p for f in masic_folders for _, p in _masic_files(f)]
                + [Path(f) / (d + MASIC_SICSTATS_SUFFIX) for f in masic_folders
                   for d, _ in _masic_files(f)],
                # the AScore files of datasets that are read (a raw file without PHRP file may keep one)
                "AScore": [p for f in ascore_folders for d, p in _ascore_files(f) if d in phrp_origin]
                if is_ptm else [],
                "ModSummary": sorted((p for o in owners for p in o), key=str)}
    sums: dict = {}
    if args.md5_inputs:
        with ThreadPoolExecutor(max_workers=8) as pool:
            files = [p for v in consumed.values() for p in v]
            sums = dict(zip(files, pool.map(md5sum, files)))
    for kind, paths in consumed.items():
        record.data["inputs"][kind] = [{"file": str(p), "bytes": p.stat().st_size,
                                        **({"md5": sums[p]} if args.md5_inputs else {})} for p in paths]

    raw = read_phrp(phrp_folders)
    ascore = None
    if is_ptm:
        # A dataset may lack an AScore file only if none of its peptides carries the PTM.
        no_ascore = sorted((frac - set(ascore_origin) - incomplete) & set(phrp_origin))
        if no_ascore:
            with_ptm = (raw.filter(pl.col("Dataset").is_in(no_ascore))
                        .select("Dataset", pl.col("Peptide").cast(pl.String)).unique()
                        .filter(pl.col("Peptide").str.contains_any([symbol, *merge]))
                        .get_column("Dataset").unique().to_list())
            if with_ptm:
                raise InputError(f"{len(with_ptm)} dataset(s) with {assay} peptides have no AScore file, "
                                 f"for example {sorted(with_ptm)[:3]}")
            record.warn(f"{len(no_ascore)} dataset(s) have no AScore file and no {assay} peptide: "
                        f"{no_ascore[:5]}")
        ascore = read_ascore(ascore_folders, keep=set(phrp_origin))
        modinfo = {}
        for label, ds, defs in groups:  # each dataset against its own definitions
            modinfo[label] = _check_modinfo(ascore.filter(pl.col("Dataset").is_in(ds)),
                                            {k: set(v) for k, v in defs.items()}, label)
        record.set("ptm", {"symbol": symbol, "merged_symbols": merge, "modifications": mod_info["batches"],
                           "ascore_modinfo_rows": modinfo})

    fasta = read_fasta(args.fasta)
    psms = build_psm_table(raw)
    del raw
    # Every modification mark in the PHRP peptides must be a dynamic modification of its
    # dataset, on a residue it is defined for (PlexedPiper silently drops unknown marks).
    for label, ds, defs in groups:
        _check_marks(psms.filter(pl.col("Dataset").is_in(ds)).get_column("peptide"), defs, label)
    check_accessions_in_fasta(psms, fasta)
    record.step("read", **_counts(psms), decoy_rows=int(psms.get_column("isDecoy").sum()))
    if not psms.get_column("isDecoy").any():
        raise InputError("No decoy PSMs (accessions starting with XXX): the FDR cannot be estimated")

    # ---- PTM site choice and filter, or isotope correction
    if is_ptm:
        ptm_datasets = set(psms.select("Dataset", pl.col("peptide").cast(pl.String)).unique()
                           .filter(pl.col("peptide").str.contains_any([symbol, *merge]))
                           .get_column("Dataset").cast(pl.String).unique().to_list())
        psms = best_ptm_location(psms, ascore, [symbol, *merge])
        del ascore
        check_peptides(psms.select(pl.col("peptide").unique()))  # BestSequence format
        for label, ds, defs in groups:  # the AScore site must be allowed too
            _check_marks(psms.filter(pl.col("Dataset").is_in(ds)).get_column("peptide"), defs,
                         label + " (AScore BestSequence)")
        record.step("ascore_join", **_counts(psms))
        psms = ptm_filter(psms, symbol, merge)
        record.step("ptm_filter", **_counts(psms))
        unscored = psms.filter(pl.col("maxAScore").is_null())
        if unscored.height:
            raise InputError(f"{unscored.height} PSM(s) carry the {assay} modification but their AScore rows have "
                             f"no score for it (ModInfo ending with {[symbol, *merge]}), for example "
                             f"{unscored.select('Dataset', 'Scan', 'peptide').head(2).rows()}")
        lost = sorted(ptm_datasets - set(psms.get_column("Dataset").cast(pl.String).unique().to_list())
                      - incomplete)
        if lost:
            raise InputError(f"{len(lost)} dataset(s) with {assay} peptides in PHRP have none left after the "
                             f"AScore join (empty or wrong AScore file?): {lost[:3]}")
        if psms.get_column("peptide").n_unique() == 0:
            raise InputError(f"{assay}: no peptide carries the PTM symbol '{symbol}'")
    else:
        psms = correct_peak_selection(psms)

    fixed = _parse_fixed_filters(args.fixed_filters) if args.fixed_filters else {}
    if args.fixed_filters:
        need = {"peptide", "accession"} if assay == "pr" else {"peptide"}
        if set(fixed) != need:
            raise InputError(f"--fixed-filters must give the levels {sorted(need)}, got {sorted(fixed)}")
        expected = {"peptide": {"absParentMassErrorPPM": "<", "msmsScore": ">"},
                    "accession": {"peptides_per_1000aa": ">"}}
        for level, conds in fixed.items():
            if {c: op for c, (op, _) in conds.items()} != expected[level]:
                raise InputError(f"--fixed-filters: unexpected {level} filter {conds}")
        record.add_input("fixed_filters", args.fixed_filters)
        record.warn("FDR filters fixed with --fixed-filters (test mode)")

    # ---- peptide-level FDR
    psms = add_scores(psms)
    if args.dump_search_input:
        psms.select("peptide", "isDecoy", "msmsScore", "absParentMassErrorPPM").unique() \
            .write_parquet(args.dump_search_input)
    if "peptide" in fixed:
        conds = fixed["peptide"]
        t, d = evaluate_fixed(psms, "peptide", conds)
        res = FilterResult("peptide", {c: v for c, (_, v) in conds.items()}, t, d, "fixed")
    else:
        res = search_peptide_level(psms.select("peptide", "isDecoy", "msmsScore", "absParentMassErrorPPM"))
    record.data["filters"]["peptide"] = res.as_dict()
    log.info("peptide FDR: %s T=%d D=%d FDR=%.5f", res.cutoffs, res.targets, res.decoys, res.fdr)
    m, s = res.cutoffs["absParentMassErrorPPM"], res.cutoffs["msmsScore"]
    psms = psms.filter((pl.col("absParentMassErrorPPM") < m) & (pl.col("msmsScore") > s))
    record.step("peptide_fdr", **_counts(psms))
    _dump(args, psms, "peptide_fdr", ["Dataset", "Scan", "peptide", "accession", "isDecoy"])

    # ---- protein-level FDR (pr)
    if assay == "pr":
        psms = peptides_per_1000aa(psms, protein_lengths(fasta))
        if "accession" in fixed:
            conds = fixed["accession"]
            t, d = evaluate_fixed(psms.select("accession", "isDecoy", "peptides_per_1000aa").unique(),
                                  "accession", conds)
            res = FilterResult("accession", {c: v for c, (_, v) in conds.items()}, t, d, "fixed")
        else:
            res = search_one_score(psms.select("accession", "isDecoy", "peptides_per_1000aa"),
                                   "accession", "peptides_per_1000aa", FDR_MAX)
        record.data["filters"]["accession"] = res.as_dict()
        log.info("protein FDR: %s T=%d D=%d FDR=%.5f", res.cutoffs, res.targets, res.decoys, res.fdr)
        psms = psms.filter(pl.col("peptides_per_1000aa") > res.cutoffs["peptides_per_1000aa"])
        record.step("protein_fdr", **_counts(psms))

    psms = psms.filter(~pl.col("isDecoy"))
    record.step("remove_decoys", **_counts(psms))
    psms, seqs, removed = apply_id_rule_psms(psms, fasta, database)
    del fasta
    record.step("id_rule", **_counts(psms), rows_on_duplicate_headers=removed)

    redundant = redundant_accessions(psms)
    noninferable = noninferable_proteins(psms)

    if use_prior:
        in_fasta = sum(1 for p in prior if p in seqs)
        record.set("prior", {"proteins": len(prior), "in_fasta": in_fasta})
        if in_fasta == 0:
            raise InputError(f"None of the {len(prior)} prior proteins is in the FASTA "
                             "(after the ID rule): is the prior from another database?")
        if in_fasta < len(prior):
            record.warn(f"{len(prior) - in_fasta} of {len(prior)} prior proteins are not in the FASTA")
    psms, inf_info = infer_parsimonious(psms, args.unique_only, prior, args.refine_prior)
    record.step("inference", **_counts(psms), **inf_info)
    if args.protein_choice == "canonical":
        if is_ptm:
            peps_of = dict(psms.select(pl.col("accession").cast(pl.String), pl.col("peptide").cast(pl.String))
                           .unique().group_by("accession").agg(pl.col("peptide").sort()).iter_rows())

            def same_sites(old: str, new: str) -> bool:
                return same_site_grouping(peps_of.get(old, []), symbol, seqs[old], seqs[new])
        canonical = set(annotation.filter(pl.col("canonical")).get_column("protein_id").to_list())
        contaminants = set(annotation.filter(pl.col("is_contaminant")).get_column("protein_id").to_list())
        psms, can_info = choose_canonical(psms, noninferable, canonical, contaminants, prior_members,
                                          same_sites if is_ptm else None)
        record.step("canonical", **_counts(psms), **can_info)
        log.info("canonical choice: %s", can_info)
    if annotation is None:
        annotation = no_annotation_table(list(seqs), ANNOTATION_COLUMNS[database], species)

    if assay == "pr":
        psms = accession_coverage(psms, seqs)
        record.step("coverage", **_counts(psms))
    else:
        psms, site_info = map_sites(psms, seqs, symbol, mod_info["residues"])
        record.step("sites", **_counts(psms), sites=psms.get_column("SiteID").n_unique(), **site_info)

    _dump(args, psms, "final", ["Dataset", "Scan", "peptide", "accession", "pepSeq", "OriginalPeptide",
                                "maxAScore", "MSGFDB_SpecEValue", "SiteID", "sequenceWindow",
                                "percentAACoverage"])

    # ---- tables
    sum_rii, sum_ratio = summaries(psms, assay, redundant, noninferable)
    rii_key = ["accession", "peptide"] if assay == "pr" else ["accession", "peptide", "SiteID"]
    ratio_key = ["accession"] if assay == "pr" else ["accession", "SiteID"]
    alias_dup = sd.samples.get_column("ReporterAlias").is_duplicated().any()
    rii_parts, ratio_parts, batch_info = [], [], []
    no_psm_all, interference_all = [], []
    for folder in masic_folders:
        b = read_masic_folder(folder, INTERFERENCE_SCORE_MIN)
        record.step("masic", folder=folder, scans=b.rows_before_filter, scans_kept=b.table.height)
        plexes = sorted({frac_plex[d] for d in b.datasets})
        warnings: list[str] = []
        ct_rii = crosstab(psms, rii_key, b.table, b.ions, sd, plexes, True, alias_dup, warnings)
        ct_ratio = crosstab(psms, ratio_key, b.table, b.ions, sd, plexes, False, alias_dup, warnings)
        for w in dict.fromkeys(warnings):
            record.warn(w)
        with_psm = set(psms.get_column("Dataset").unique().to_list()) & set(b.datasets)
        no_psm = sorted(set(b.datasets) - with_psm - incomplete)
        no_psm_all += no_psm
        if no_psm:
            record.warn(f"{len(no_psm)} dataset(s) of {b.folder} have no PSM after the filters: {no_psm[:5]}")
        psm_scans = psms.select("Dataset", "Scan").unique()
        matched = set(psm_scans.join(b.scans_all, on=["Dataset", "Scan"], how="semi")
                      .get_column("Dataset").cast(pl.String).unique().to_list())
        unmatched = sorted(with_psm - matched)
        if unmatched:
            raise InputError(f"{len(unmatched)} dataset(s) have PSMs but none of their scans is in their "
                             f"MASIC file (wrong MASIC file?): {unmatched[:3]}")
        filtered_out = sorted(matched - set(ct_ratio.info["scans_per_dataset"]))
        interference_all += filtered_out
        if filtered_out:
            record.warn(f"{len(filtered_out)} dataset(s) lose all their PSM scans to the interference "
                        f"filter: {filtered_out[:5]}")
        rii_parts.append(ct_rii)
        ratio_parts.append(ct_ratio)
        batch_info.append({"folder": b.folder, "plexes": plexes, "tmt": ct_rii.info["tmt"],
                           "rii_features": ct_rii.info["features"],
                           "ratio_features": ct_ratio.info["features"]})
        del b
    record.set("batches", batch_info)
    record.data["datasets"].update({"no_psm_after_filters": sorted(no_psm_all),
                                    "no_scan_after_interference_filter": sorted(interference_all)})
    unquantified = sorted(set(sd.fractions.get_column("PlexID").unique().to_list())
                          - {x for b in batch_info for x in b["plexes"]})
    if unquantified:
        raise InputError(f"Plex(es) {unquantified} of fractions.txt have no MASIC file")

    def combine(parts, key):
        out, cols = parts[0].table, list(parts[0].samples)
        for p in parts[1:]:
            clash = set(cols) & set(p.samples)
            if clash:
                raise InputError(f"Sample column(s) in both batches: {sorted(clash)[:5]}")
            out = out.join(p.table, on=key, how="full", coalesce=True)
            cols += p.samples
        return out, sorted(cols)

    rii_q, rii_samples = combine(rii_parts, rii_key)
    ratio_q, ratio_samples = combine(ratio_parts, ratio_key)
    rii = assemble("rii", assay, database, rii_q, rii_samples, sum_rii, annotation, species)
    ratio = assemble("ratio", assay, database, ratio_q, ratio_samples, sum_ratio, annotation, species)
    for name, df in (("RII", rii), ("ratio", ratio)):
        if df.height == 0:
            raise InputError(f"The {name} table has no rows")
    cov = annotation_coverage(pl.concat([rii.select("protein_id", "gene_symbol", "entrez_id", "is_contaminant"),
                                         ratio.select("protein_id", "gene_symbol", "entrez_id", "is_contaminant")]))
    per_table = {"RII": annotation_coverage(rii), "ratio": annotation_coverage(ratio)}
    record.set("annotation_coverage", {"rii_and_ratio": cov, "rii": per_table["RII"], "ratio": per_table["ratio"]})
    if cov["proteins"] == 0:
        raise InputError("The tables have no non-contaminant protein")
    log.info("annotation: %d proteins, gene_symbol %.4f, entrez_id %.4f", cov["proteins"],
             cov["gene_symbol"], cov["entrez_id"])
    if not args.no_annotation:  # each table on its own
        for name, c in per_table.items():
            if c["proteins"] and (c["gene_symbol"] < args.min_annotation or c["entrez_id"] < args.min_annotation):
                raise InputError(f"Annotation coverage of the {name} table below {args.min_annotation}: gene_symbol "
                                 f"{c['gene_symbol']:.3f}, entrez_id {c['entrez_id']:.3f}")
    record.step("tables", rii_rows=rii.height, ratio_rows=ratio.height,
                rii_samples=len(rii_samples), ratio_samples=len(ratio_samples))

    # ---- write
    stamp = args.timestamp or dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    prior_used = use_prior and inf_info.get("prior_sequences", 0) > 0
    if use_prior and not prior_used:
        record.warn("The prior selected no peptide: the outputs are not marked -ip")
    prefix = (args.prefix or f"MSGFPLUS_{assay.upper()}") + f"-{stamp}" + ("-ip" if prior_used else "")
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    rii_path = out / f"{prefix}-results_RII-peptide.txt"
    ratio_path = out / f"{prefix}-results_ratio.txt"
    write_table(rii, rii_path)
    write_table(ratio, ratio_path)
    record.set("outputs", {"rii": {"file": rii_path.name, "md5": md5sum(rii_path), "rows": rii.height},
                           "ratio": {"file": ratio_path.name, "md5": md5sum(ratio_path),
                                     "rows": ratio.height}})
    man_path = out / f"{prefix}-run_manifest.json"
    report_path = out / f"PIPELINE-REPORT-{prefix}.md"
    write_report(record, report_path, man_path.name, stamp)
    record.data["outputs"]["report"] = {"file": report_path.name, "md5": md5sum(report_path)}
    record.write(man_path)
    log.info("wrote %s, %s, %s, %s", rii_path, ratio_path, man_path, report_path)
    return 0


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        stream=sys.stderr)
    args = build_parser().parse_args(argv)
    try:
        return run(args)
    except InputError as e:
        log.error("STOP: %s", e)
        return 2


if __name__ == "__main__":
    sys.exit(main())
