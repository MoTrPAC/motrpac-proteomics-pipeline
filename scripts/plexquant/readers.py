"""Readers for the pipeline result files, the FASTA, the ModDefs and ModSummary files and the prior.

Rules (plan R6, "Parsing and types"):
- tab separated, no quote or comment characters;
- only the needed columns are read, with explicit types;
- `NA` and empty cells are missing values, and a missing value in a required
  numeric column stops the run;
- `Dataset` comes from the file name, never from a column.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from .constants import (
    ASCORE_COLUMNS,
    ASCORE_SUFFIX,
    MASIC_REPORTER_SUFFIX,
    MASIC_SICSTATS_SUFFIX,
    PHRP_COLUMNS,
    PHRP_SUFFIXES,
)
from .errors import InputError

# Repeated text (peptides, proteins, dataset names) is stored as categoricals: the
# PSM table of a 168-file GENCODE job has 57 million rows.
_PL_TYPES = {"int": pl.Int64, "i32": pl.Int32, "float": pl.Float64, "str": pl.String,
             "cat": pl.Categorical}
NULL_VALUES = ["NA", ""]


def require_file(path: str | os.PathLike) -> None:
    if not Path(path).is_file():
        raise InputError(f"File not found: {path}")


def read_header(path: str | os.PathLike) -> list[str]:
    require_file(path)
    with open(path, "r", newline="") as fh:
        line = fh.readline()
    return [c.strip("\r\n") for c in line.rstrip("\r\n").split("\t")]


def read_tsv(path: str | os.PathLike, types: dict[str, str]) -> pl.DataFrame:
    """Read the given columns of a tab-separated file with fixed types."""
    header = read_header(path)
    missing = [c for c in types if c not in header]
    if missing:
        raise InputError(f"{path}: missing column(s) {', '.join(missing)}")
    try:
        return pl.read_csv(
            path,
            separator="\t",
            quote_char=None,
            has_header=True,
            columns=list(types),
            schema_overrides={c: _PL_TYPES[t] for c, t in types.items()},
            infer_schema=False,
            null_values=NULL_VALUES,
        )
    except pl.exceptions.PolarsError as e:
        raise InputError(f"{path}: cannot read as a table with the expected types: {e}") from e


def check_no_missing(df: pl.DataFrame, columns: list[str], what: str) -> None:
    """Missing values (and NaN) in required columns stop the run: R would carry them
    through min() and max(), polars would skip them."""
    for c in columns:
        col = df.get_column(c)
        n = col.null_count() + (int((col.is_nan() | col.is_infinite()).sum()) if col.dtype.is_float() else 0)
        if n:
            raise InputError(f"{what}: {n} missing or non-finite value(s) in required column '{c}'")


def list_files(folder: str | os.PathLike, suffix: str) -> list[Path]:
    """Files of a folder whose name ends with `suffix`, sorted by name (byte order)."""
    folder = Path(folder)
    if not folder.is_dir():
        raise InputError(f"Folder not found: {folder}")
    return sorted((p for p in folder.iterdir() if p.is_file() and p.name.endswith(suffix)),
                  key=lambda p: p.name)


def dataset_name(path: Path, suffix: str) -> str:
    return path.name[: -len(suffix)]


# ---- PHRP ---------------------------------------------------------------------

def find_phrp_files(folder: str | os.PathLike) -> tuple[str, list[Path]]:
    """PlexedPiper uses the first suffix that matches any file of the folder."""
    for suffix in PHRP_SUFFIXES:
        files = list_files(folder, suffix)
        if suffix == "_syn.txt":
            # '_msgfplus_syn.txt' files also end with '_syn.txt'; they were found first.
            files = [f for f in files if not f.name.endswith(PHRP_SUFFIXES[:2])]
        if files:
            return suffix, files
    raise InputError(f"No PHRP result files (*_syn.txt) in {folder}")


def _origin(folders: list[str], finder) -> dict[str, str]:
    """dataset -> folder, from the file names; a dataset in two folders stops the run."""
    origin: dict[str, str] = {}
    for folder in folders:
        for ds, _ in finder(folder):
            if ds in origin:
                raise InputError(f"Dataset {ds} has files in two folders ({origin[ds]} and {folder})")
            origin[ds] = str(folder)
    return origin


def _phrp_files(folder: str) -> list[tuple[str, Path]]:
    suffix, files = find_phrp_files(folder)
    return [(dataset_name(p, suffix), p) for p in files]


def list_phrp(folders: list[str]) -> dict[str, str]:
    return _origin(folders, _phrp_files)


def read_phrp(folders: list[str]) -> pl.DataFrame:
    """All PHRP files of all folders as one PSM table (one row per PSM and protein)."""
    frames = []
    for folder in folders:
        for ds, path in _phrp_files(folder):
            df = read_tsv(path, PHRP_COLUMNS)
            check_no_missing(df, list(PHRP_COLUMNS), str(path))
            frames.append(df.with_columns(pl.lit(ds).cast(pl.Categorical).alias("Dataset")))
    if not frames:
        raise InputError("No PHRP files")
    return pl.concat(frames, how="vertical", rechunk=False)


# ---- MASIC --------------------------------------------------------------------

@dataclass
class MasicBatch:
    folder: str
    table: pl.DataFrame  # Dataset, Scan, Ion_* (after the interference filter)
    ions: list[str]
    datasets: list[str]
    rows_before_filter: int
    scans_all: pl.DataFrame | None = None  # Dataset, Scan before the interference filter


def _reporter_columns(header: list[str]) -> list[str]:
    ions = [c[: -len("_SignalToNoise")] for c in header if c.endswith("_SignalToNoise")]
    missing = [c for c in ions if c not in header]
    if not ions or missing:
        raise InputError("MASIC ReporterIons file: no reporter columns, or a "
                         f"*_SignalToNoise column without its intensity column ({missing})")
    return ions


def _masic_files(folder: str) -> list[tuple[str, Path]]:
    rep_files = list_files(folder, MASIC_REPORTER_SUFFIX)
    sic = {dataset_name(p, MASIC_SICSTATS_SUFFIX) for p in list_files(folder, MASIC_SICSTATS_SUFFIX)}
    if not rep_files:
        raise InputError(f"No MASIC *_ReporterIons.txt files in {folder}")
    rep = [(dataset_name(p, MASIC_REPORTER_SUFFIX), p) for p in rep_files]
    no_sic = [d for d, _ in rep if d not in sic]
    if no_sic:
        raise InputError(f"MASIC: {no_sic[0]} has a ReporterIons file but no SICstats file in {folder}")
    extra = sorted(sic - {d for d, _ in rep})
    if extra:
        raise InputError(f"MASIC: SICstats without ReporterIons file in {folder}: {extra[:5]}")
    return rep


def list_masic(folders: list[str]) -> dict[str, str]:
    return _origin(folders, _masic_files)


def read_masic_folder(folder: str, interference_min: float) -> MasicBatch:
    rep_files = [p for _, p in _masic_files(folder)]
    sic_files = {dataset_name(p, MASIC_SICSTATS_SUFFIX): p
                 for p in list_files(folder, MASIC_SICSTATS_SUFFIX)}
    if not rep_files:
        raise InputError(f"No MASIC *_ReporterIons.txt files in {folder}")
    frames = []
    all_scans = []
    ions_ref: list[str] | None = None
    datasets = []
    rows_before = 0
    for path in rep_files:
        ds = dataset_name(path, MASIC_REPORTER_SUFFIX)
        if ds not in sic_files:
            raise InputError(f"MASIC: {ds} has a ReporterIons file but no SICstats file in {folder}")
        header = read_header(path)
        ions = _reporter_columns(header)
        if ions_ref is None:
            ions_ref = ions
        elif set(ions) != set(ions_ref):
            raise InputError(f"MASIC: {path.name} has different reporter columns from "
                             f"the other files of {folder}")
        rep = read_tsv(path, {"ScanNumber": "i32", **{c: "float" for c in ions}})
        check_no_missing(rep, ["ScanNumber"], str(path))
        # PlexedPiper sums with na.rm = TRUE, which drops NA and NaN: make NaN missing.
        rep = rep.with_columns(pl.col(c).fill_nan(None) for c in ions)
        bad = rep.select(pl.sum_horizontal((pl.col(c).is_infinite() | (pl.col(c) < 0)).sum() for c in ions)).item()
        if bad:
            raise InputError(f"MASIC: {bad} infinite or negative reporter intensities in {path}")
        sic = read_tsv(sic_files[ds], {"FragScanNumber": "i32", "InterferenceScore": "float"})
        check_no_missing(sic, ["FragScanNumber"], str(sic_files[ds]))
        # R drops scans whose score is NA or NaN (NaN >= 0.5 is NA); polars would keep NaN.
        sic = sic.with_columns(pl.col("InterferenceScore").fill_nan(None))
        for df, col, name in ((rep, "ScanNumber", path), (sic, "FragScanNumber", sic_files[ds])):
            if df.get_column(col).is_duplicated().any():
                raise InputError(f"MASIC: repeated scan numbers in {name}")
        joined = rep.join(sic, left_on="ScanNumber", right_on="FragScanNumber", how="inner")
        rows_before += joined.height
        all_scans.append(joined.select(pl.lit(ds).cast(pl.Categorical).alias("Dataset"),
                                       pl.col("ScanNumber").alias("Scan")))
        joined = joined.filter(pl.col("InterferenceScore") >= interference_min)
        frames.append(joined.select(
            pl.lit(ds).cast(pl.Categorical).alias("Dataset"), pl.col("ScanNumber").alias("Scan"),
            *[pl.col(c) for c in ions_ref]))
        datasets.append(ds)
    return MasicBatch(folder, pl.concat(frames, how="vertical", rechunk=False), list(ions_ref or []),
                      datasets, rows_before, pl.concat(all_scans, how="vertical"))


# ---- AScore -------------------------------------------------------------------

def _ascore_files(folder: str) -> list[tuple[str, Path]]:
    files = list_files(folder, ASCORE_SUFFIX)
    if not files:
        raise InputError(f"No AScore *_syn_ascore.txt files in {folder}")
    return [(dataset_name(p, ASCORE_SUFFIX), p) for p in files]


def list_ascore(folders: list[str]) -> dict[str, str]:
    return _origin(folders, _ascore_files)


def read_ascore(folders: list[str], keep: set[str] | None = None) -> pl.DataFrame:
    """The AScore files of the folders (only those of the datasets in `keep`, if given)."""
    frames = []
    for folder in folders:
        for ds, path in _ascore_files(folder):
            if keep is not None and ds not in keep:
                continue
            df = read_tsv(path, ASCORE_COLUMNS)
            check_no_missing(df, ["Scan", "OriginalSequence", "BestSequence", "AScore"], str(path))
            frames.append(df.with_columns(pl.lit(ds).cast(pl.Categorical).alias("Dataset")))
    if not frames:  # no AScore file of a dataset that is read
        return pl.DataFrame(schema={**{c: _PL_TYPES[t] for c, t in ASCORE_COLUMNS.items()},
                                    "Dataset": pl.Categorical})
    return pl.concat(frames, how="vertical", rechunk=False)


# ---- FASTA --------------------------------------------------------------------

@dataclass
class FastaEntry:
    header: str  # header line without '>'
    seq: str

    @property
    def first_word(self) -> str:
        # PlexedPiper: sub(" .*", "", name): cut at the first space only.
        return self.header.split(" ", 1)[0]


def read_fasta(path: str | os.PathLike) -> list[FastaEntry]:
    require_file(path)
    entries: list[FastaEntry] = []
    header: str | None = None
    chunks: list[str] = []
    opener = open
    if str(path).endswith(".gz"):
        import gzip
        opener = gzip.open  # type: ignore[assignment]
    with opener(path, "rt") as fh:  # type: ignore[operator]
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    entries.append(FastaEntry(header, "".join(chunks)))
                header = line[1:]
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
    if header is not None:
        entries.append(FastaEntry(header, "".join(chunks)))
    if not entries:
        raise InputError(f"No entries in FASTA {path}")
    return entries


# ---- PHRP ModDefs -------------------------------------------------------------

@dataclass(frozen=True)
class ModDef:
    symbol: str
    mass: float
    residues: str
    kind: str  # S (static) or D (dynamic)
    name: str


# first column name of the optional header line: ModDefs files of the production
# configuration ('mod_symbol') and PHRP's *_syn_ModSummary.txt ('Modification_Symbol')
_MODDEFS_HEADER = ("mod_symbol", "modification_symbol")


def _moddef_shaped(f: list[str]) -> bool:
    """symbol, mass, residues, type, name: a one-character symbol, a number as mass and
    a one-letter type (S, D, T, ...). (A '#' line of this shape is a modification.)"""
    if not (len(f) >= 5 and len(f[0]) == 1 and len(f[3]) == 1 and f[3].isupper()):
        return False
    try:
        float(f[1])
    except ValueError:
        return False
    return True


def read_moddefs(path: str | os.PathLike) -> list[ModDef]:
    """A PHRP ModDefs file, or a PHRP *_syn_ModSummary.txt file (the same first five
    columns, then Occurrence_Count). A header line is allowed as the first line that is
    not empty or a comment."""
    require_file(path)
    out = []
    first = True
    with open(path, "r", newline="") as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = [p.strip() for p in line.split("\t")]
            # '#' is also a modification symbol: a '#' line is a comment unless it has the
            # shape of a modification.
            if line.lstrip().startswith("#") and (parts[0] != "#" or not _moddef_shaped(parts)):
                continue
            if first:
                first = False
                if parts[0].lower() in _MODDEFS_HEADER:
                    continue
            if not _moddef_shaped(parts) or not math.isfinite(float(parts[1])):
                raise InputError(f"{path}:{n}: expected 'symbol, mass, residues, type, name' "
                                 "(a one-character symbol, a finite mass, a one-letter type)")
            out.append(ModDef(parts[0], float(parts[1]), parts[2], parts[3], parts[4]))
    return out


# ---- Prior --------------------------------------------------------------------

def read_prior(path: str | os.PathLike) -> tuple[list[str], set[str]]:
    """The prior proteins of a ratio table, read as text without quote characters (an intended
    difference: PlexedPiper's read.table() loses rows; plan R1). Returns:
    - the proteins inference prefers: for each row, the first member of redundant_ids when
      protein_id is one of its members (PlexedPiper's name of the group, so a table written with
      canonical names gives the same prior as PlexedPiper's), otherwise protein_id;
    - every member of those groups (for the canonical choice of a protein chosen through the prior)."""
    header = read_header(path)
    if "protein_id" not in header:
        raise InputError(f"Prior {path} has no 'protein_id' column; it must be the "
                         "ratio table (results_ratio.txt) of the matching global proteome run")
    cols = {"protein_id": "str", **({"redundant_ids": "str"} if "redundant_ids" in header else {})}
    df = read_tsv(path, cols).filter(pl.col("protein_id").is_not_null())
    ids: list[str] = []
    members: set[str] = set()
    for row in df.iter_rows(named=True):
        pid, grp = row["protein_id"], (row.get("redundant_ids") or "").split(",")
        if pid in grp:
            ids.append(grp[0])
            members.update(grp)
        else:
            ids.append(pid)
            members.add(pid)
    return list(dict.fromkeys(ids)), members
