"""Study design: reading, checks, the Reference expressions and the combination
of two study designs for a merge (replaces scripts/combine_study_design.R).

Files (plan R4 step 1):
- samples.txt: PlexID, [QuantBlock], ReporterName, ReporterAlias, MeasurementName
- fractions.txt: PlexID, Dataset
- references.txt: PlexID, [QuantBlock], Reference
Every column is read as text; leading and trailing spaces are removed; empty
cells and `NA` are missing values (the readr defaults PlexedPiper uses).
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from .errors import InputError
from .readers import read_header

REQUIRED = {
    "samples": ["PlexID", "ReporterName", "ReporterAlias", "MeasurementName"],
    "fractions": ["PlexID", "Dataset"],
    "references": ["PlexID", "Reference"],
}


def read_text_table(path: str | os.PathLike) -> pl.DataFrame:
    read_header(path)  # stops if the file is missing
    # readr::read_tsv (what PlexedPiper uses) understands double quotes, also in the header.
    try:
        df = pl.read_csv(path, separator="\t", quote_char='"', infer_schema=False,
                         has_header=False, null_values=None, truncate_ragged_lines=False)
    except pl.exceptions.PolarsError as e:
        raise InputError(f"{path}: cannot read the table: {e}") from e
    if df.height == 0:
        raise InputError(f"{path}: empty file")
    raw = df.row(0)
    if any(v is None or any(ch in v for ch in "\t\r\n") for v in raw):
        raise InputError(f"{path}: empty names, tabs or line breaks in the header")
    names = [v.strip(" ") for v in raw]
    if any(not nm for nm in names):  # also a quoted "" or a name of spaces
        raise InputError(f"{path}: empty column name in the header")
    if len(set(names)) < len(names):
        raise InputError(f"{path}: repeated column names")
    df = df.slice(1).rename(dict(zip(df.columns, names)))
    bad = [c for c in df.columns if df.get_column(c).str.contains(r"[\t\r\n]").any()]
    if bad:
        raise InputError(f"{path}: tabs or line breaks inside values of {bad}")
    # readr: trim spaces, then "" and "NA" are missing; skip empty rows.
    df = df.with_columns(pl.col(c).str.strip_chars(" ") for c in df.columns)
    df = df.with_columns(
        pl.when(pl.col(c).is_in(["", "NA"])).then(None).otherwise(pl.col(c)).alias(c)
        for c in df.columns)
    return df.filter(~pl.all_horizontal(pl.all().is_null()))


@dataclass
class StudyDesign:
    samples: pl.DataFrame
    fractions: pl.DataFrame
    references: pl.DataFrame
    folder: str = ""
    warnings: list[str] = field(default_factory=list)


def read_study_design(folder: str | os.PathLike) -> StudyDesign:
    folder = Path(folder)
    tables = {}
    for name, cols in REQUIRED.items():
        path = folder / f"{name}.txt"
        if not path.is_file():
            raise InputError(f"Study design file not found: {path}")
        df = read_text_table(path)
        missing = [c for c in cols if c not in df.columns]
        if missing:
            raise InputError(f"{path}: missing column(s) {', '.join(missing)}")
        tables[name] = df
    sd = StudyDesign(tables["samples"], tables["fractions"], tables["references"], str(folder))
    for name in ("samples", "references"):
        df = getattr(sd, name)
        if "QuantBlock" not in df.columns:
            setattr(sd, name, df.with_columns(pl.lit("1").alias("QuantBlock")))
    check_study_design(sd)
    return sd


def _dups(df: pl.DataFrame, cols: list[str]) -> pl.DataFrame:
    return df.group_by(cols).len().filter(pl.col("len") > 1)


def check_study_design(sd: StudyDesign) -> None:
    """Checks that stop the run (plan R4 step 1, R6 'Study design')."""
    s, f, r = sd.samples, sd.fractions, sd.references
    unnamed = s.filter(pl.col("ReporterAlias").is_null())
    if unnamed.height:
        raise InputError(
            f"samples.txt: {unnamed.height} channel(s) have no ReporterAlias, for example "
            f"{unnamed.select('PlexID', 'ReporterName').rows()[:4]}. Give every channel an alias "
            "that is unique within its plex; reference channels keep MeasurementName = NA and "
            "are named in references.txt (for two reference channels, for example "
            "'(Ref1_S1+Ref2_S1)/2')")
    # polars reads '*' and '^...$' as column patterns: such a sample name would vanish
    for c in ("ReporterAlias", "MeasurementName"):
        vals = s.get_column(c).drop_nulls()
        pat = vals.filter(vals.str.contains(r"^\*$|^\^.*\$$"))
        if pat.len():
            raise InputError(f"samples.txt: {c} {pat.head(3).to_list()} cannot be a column name "
                             "('*' and names that start with '^' and end with '$' are read as patterns)")
    for name, df, cols in (("samples", s, ["PlexID", "QuantBlock", "ReporterName", "ReporterAlias"]),
                           ("fractions", f, ["PlexID", "Dataset"]),
                           ("references", r, ["PlexID", "QuantBlock", "Reference"])):
        for c in cols:
            n = df.get_column(c).null_count()
            if n:
                raise InputError(f"{name}.txt: {n} missing value(s) in column {c}")
    d = _dups(f, ["Dataset"])
    if d.height:
        raise InputError(f"fractions.txt: repeated Dataset {d['Dataset'].to_list()[:5]}")
    mn = s.get_column("MeasurementName").drop_nulls()
    rep = mn.filter(mn.is_duplicated()).unique().to_list()
    if rep:
        raise InputError(f"samples.txt: repeated MeasurementName {sorted(rep)[:5]}")
    for cols in (["PlexID", "QuantBlock", "ReporterAlias"], ["PlexID", "ReporterName"]):
        d = _dups(s, cols)
        if d.height:
            raise InputError(f"samples.txt: repeated ({', '.join(cols)}): "
                             f"{d.select(cols).rows()[:5]}")
    plex = {name: set(df.get_column("PlexID").to_list())
            for name, df in (("samples", s), ("fractions", f), ("references", r))}
    if not (plex["samples"] == plex["fractions"] == plex["references"]):
        raise InputError("PlexID differ between the study design files: "
                         + "; ".join(f"{k}: {sorted(v)}" for k, v in plex.items()))
    blocks_s = set(s.select("PlexID", "QuantBlock").unique().rows())
    blocks_r = set(r.select("PlexID", "QuantBlock").unique().rows())
    if blocks_s != blocks_r:
        raise InputError("(PlexID, QuantBlock) differ between samples.txt and references.txt: "
                         f"only in samples {sorted(blocks_s - blocks_r)}, "
                         f"only in references {sorted(blocks_r - blocks_s)}")
    # One denominator per (PlexID, QuantBlock). Identical repeated rows are merged
    # (they come from the no-reference fallback of create_study_design; plan R1).
    uniq = r.select("PlexID", "QuantBlock", "Reference").unique(maintain_order=True)
    if uniq.height < r.height:
        sd.warnings.append(f"references.txt: {r.height - uniq.height} repeated identical "
                           "row(s) merged")
    d = _dups(uniq, ["PlexID", "QuantBlock"])
    if d.height:
        raise InputError("references.txt: different Reference values for the same "
                         f"(PlexID, QuantBlock): {d.select('PlexID', 'QuantBlock').rows()[:5]}")
    sd.references = uniq


# ---- Reference expressions -----------------------------------------------------

_R_SYMBOL = re.compile(r"(?:[A-Za-z]|\.(?![0-9]))[A-Za-z0-9._]*")
# R's reserved words (?Reserved). T, F and pi are ordinary variables in R: a channel of
# that name is found first; any other unknown name stops ("not a channel").
_R_RESERVED = {"TRUE", "FALSE", "NA", "NaN", "Inf", "NULL", "if", "else", "for", "while",
               "repeat", "function", "next", "break", "in", "NA_integer_", "NA_real_",
               "NA_character_", "NA_complex_"}
# '...' and '..1', '..2', ... are also reserved in R
_R_DOTS = re.compile(r"\.\.(\.|[0-9]+)")
_R_NUMBER = re.compile(r"(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?L?")


class UnknownName(InputError):
    """A Reference token that is not a channel of the plex, a number or an operator."""
_OPS = set("+-*/()")


@dataclass
class RefExpr:
    """A parsed Reference: a tree of ('num', x), ('name', alias), (op, a, b), ('neg', a)."""

    text: str
    tree: tuple
    names: list[str]

    @property
    def is_constant(self) -> bool:
        return not self.names


def tokenize_reference(text: str, aliases: list[str]) -> list[tuple[str, str]]:
    """Read the expression as R's parser does (PlexedPiper evaluates it with
    eval(parse())): numbers, the operators + - * / and parentheses, and R names
    (letters, digits, '.', '_'; starting with a letter or a '.' not followed by a
    digit), each read as long as possible. A name must be a ReporterAlias of the
    plex. A channel whose name is not a valid R name (for example 90012015806_1A,
    or A-B) cannot be used in a Reference, as in R without backticks."""
    names = set(aliases)
    tokens: list[tuple[str, str]] = []
    i, n = 0, len(text)
    while i < n:
        ch = text[i]
        if ch.isspace():
            i += 1
            continue
        if ch in _OPS:
            tokens.append(("op", ch))
            i += 1
            continue
        m = _R_NUMBER.match(text, i)
        if m and (ch.isdigit() or ch == "."):
            if m.end() < n and (text[m.end()].isalnum() or text[m.end()] in "._"):
                raise UnknownName(f"Reference '{text}': '{text[i:]}' is not valid R: a channel name "
                                  "cannot start with a digit")
            tokens.append(("num", m.group().rstrip("L")))
            i = m.end()
            continue
        m = _R_SYMBOL.match(text, i)
        if m:
            if m.group() in _R_RESERVED or _R_DOTS.fullmatch(m.group()):
                raise UnknownName(f"Reference '{text}': '{m.group()}' is an R reserved word or constant; "
                                  "it cannot be a channel name in a Reference")
            if m.group() not in names:
                raise UnknownName(f"Reference '{text}': '{m.group()}' is not a channel (ReporterAlias) "
                                  "of this plex")
            tokens.append(("name", m.group()))
            i = m.end()
            continue
        raise UnknownName(f"Reference '{text}': cannot read '{text[i:]}' (only channel names, numbers, "
                          "+ - * / and parentheses)")
    return tokens


def parse_reference(text: str, aliases: list[str]) -> RefExpr:
    tokens = tokenize_reference(text, aliases)
    pos = 0

    def peek() -> tuple[str, str] | None:
        return tokens[pos] if pos < len(tokens) else None

    def take() -> tuple[str, str]:
        nonlocal pos
        if pos >= len(tokens):
            raise InputError(f"Reference '{text}': incomplete expression")
        tok = tokens[pos]
        pos += 1
        return tok

    def expr() -> tuple:
        node = term()
        while (t := peek()) is not None and t[0] == "op" and t[1] in "+-":
            op = take()[1]
            node = (op, node, term())
        return node

    def term() -> tuple:
        node = factor()
        while (t := peek()) is not None and t[0] == "op" and t[1] in "*/":
            op = take()[1]
            node = (op, node, factor())
        return node

    def factor() -> tuple:
        kind, val = take()
        if kind == "num":
            return ("num", float(val))
        if kind == "name":
            return ("name", val)
        if val == "(":
            node = expr()
            if take() != ("op", ")"):
                raise InputError(f"Reference '{text}': missing ')'")
            return node
        if val in "+-":
            inner = factor()
            return inner if val == "+" else ("neg", inner)
        raise InputError(f"Reference '{text}': unexpected '{val}'")

    tree = expr()
    if pos != len(tokens):
        raise InputError(f"Reference '{text}': unexpected '{tokens[pos][1]}'")
    names = [v for k, v in tokens if k == "name"]
    return RefExpr(text, tree, names)


def eval_constant(tree: tuple) -> float:
    kind = tree[0]
    if kind == "num":
        return tree[1]
    if kind == "neg":
        return -eval_constant(tree[1])
    a, b = eval_constant(tree[1]), eval_constant(tree[2])
    if kind == "/" and b == 0:
        raise InputError("Reference: division by zero")
    return {"+": a + b, "-": a - b, "*": a * b, "/": a / b if kind == "/" else 0.0}[kind]


def to_polars(tree: tuple, column_of: dict[str, str]) -> pl.Expr:
    kind = tree[0]
    if kind == "num":
        return pl.lit(tree[1], dtype=pl.Float64)
    if kind == "name":
        return pl.col(column_of[tree[1]])
    if kind == "neg":
        return -to_polars(tree[1], column_of)
    a, b = to_polars(tree[1], column_of), to_polars(tree[2], column_of)
    return {"+": a + b, "-": a - b, "*": a * b, "/": a / b}[kind]


# ---- Combination of two study designs (combine_study_design.R) -----------------

def make_unique(values: list[str | None]) -> list[str]:
    """R's make.unique(): later duplicates get '.1', '.2', ... avoiding every name
    already present (including later ones). NA counts as the text 'NA'."""
    names = ["NA" if v is None else v for v in values]
    taken = set(names)
    seen: set[str] = set()
    counts: dict[str, int] = {}
    out = list(names)
    for i, nm in enumerate(names):
        if nm not in seen:
            seen.add(nm)
            continue
        k = counts.get(nm, 1)
        while f"{nm}.{k}" in taken:
            k += 1
        out[i] = f"{nm}.{k}"
        taken.add(out[i])
        counts[nm] = k + 1
    return out




def suffix_reference_symbols(text: str, suffix: str) -> str:
    """Like the getParseData() step of combine_study_design.R: every R symbol gets
    the suffix, numbers and operators are kept, and the tokens are joined
    without spaces."""
    out = []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch.isspace():
            i += 1
            continue
        m = _R_NUMBER.match(text, i)
        if m and (ch.isdigit() or ch == "."):
            out.append(m.group())
            i = m.end()
            continue
        m = _R_SYMBOL.match(text, i)
        if m:
            out.append(m.group() + suffix)
            i = m.end()
            continue
        if ch in _OPS:
            out.append(ch)
            i += 1
            continue
        raise InputError(f"Reference '{text}': cannot parse '{text[i:]}' as an R expression")
    return "".join(out)


def combine_study_designs(folders: list[str], labels: list[str]) -> dict[str, pl.DataFrame]:
    """What scripts/combine_study_design.R does, for any batch labels, with two
    fixes: each Reference is rewritten through the map from the batch's original
    channel names to their final names (R adds the suffix to the original name, so
    a reference renamed by make.unique, such as Pool -> Pool.1_1C, no longer
    matches), and a batch without a
    QuantBlock column gets QuantBlock 1 (R would leave it missing)."""
    if len(folders) != len(labels) or len(folders) < 2:
        raise InputError("Give at least two study design folders and one label per folder")
    if len(set(labels)) < len(labels) or any(not re.fullmatch(r"[A-Za-z0-9._]+", lb) for lb in labels):
        raise InputError("Batch labels must be different and made of letters, digits, '.' or '_'")
    designs = [read_study_design(f) for f in folders]
    out = {}
    alias_map: dict[tuple[str, str], dict[str, str]] = {}
    for name in ("samples", "fractions", "references"):
        frames = []
        for sd, label in zip(designs, labels):
            df = getattr(sd, name)
            if name == "references":
                # Combine the rows as read, before the identical-row merge.
                df = read_text_table(Path(sd.folder) / "references.txt")
                if "QuantBlock" not in df.columns:
                    df = df.with_columns(pl.lit("1").alias("QuantBlock"))
            frames.append(df.with_columns(pl.lit(label).alias("__pass__")))
        df = pl.concat(frames, how="diagonal")
        if name == "samples":
            orig = df.select("__pass__", "PlexID", "QuantBlock", "ReporterAlias").rows()
        for col in ("ReporterAlias", "MeasurementName"):
            if col in df.columns:
                vals = df.get_column(col).to_list()
                uniq = make_unique(vals)
                keep = [v is None or re.match(r"(?i)^ref", v) is not None for v in vals]
                df = df.with_columns(pl.Series(col, [v if k else u for v, u, k in zip(vals, uniq, keep)],
                                               dtype=pl.String))
        for col in ("ReporterAlias", "MeasurementName", "PlexID"):
            if col in df.columns:
                df = df.with_columns(
                    pl.when(pl.col(col).is_null()).then(None)
                    .otherwise(pl.col(col) + "_" + pl.col("__pass__")).alias(col))
        if name == "samples":
            for (label, plex, block, old), new in zip(orig, df.get_column("ReporterAlias").to_list()):
                alias_map.setdefault((label, plex, block), {})[old] = new
        if name == "references":
            refs = []
            for ref, label, plex, block in df.select("Reference", "__pass__", "PlexID", "QuantBlock").iter_rows():
                plex0 = plex[: -len(label) - 1]
                amap = alias_map.get((label, plex0, block), {})
                # The source Reference must be valid in its own design (no fallback: R's
                # suffixing of an unknown name can match a renamed channel by chance).
                parse_reference(ref, list(amap))  # the whole expression must be valid
                tokens = tokenize_reference(ref, list(amap))
                refs.append("".join(amap[v] if k == "name" else v for k, v in tokens))
            df = df.with_columns(pl.Series("Reference", refs))
        out[name] = df.drop("__pass__")
    # The combined design must pass the run checks, and every Reference must name
    # channels of its plex (a constant other than 1 stops, as at run time).
    combined = StudyDesign(out["samples"], out["fractions"], out["references"])
    check_study_design(combined)
    for ref, plex, block in combined.references.select("Reference", "PlexID", "QuantBlock").iter_rows():
        aliases = combined.samples.filter((pl.col("PlexID") == plex) & (pl.col("QuantBlock") == block)) \
            .get_column("ReporterAlias").to_list()
        check_constant(parse_reference(ref, aliases), plex)
    # a repeated reference row is written once, with the first row's other columns
    # (PlexedPiper would count the repeats)
    out["references"] = out["references"].unique(subset=["PlexID", "QuantBlock", "Reference"],
                                                  keep="first", maintain_order=True)
    return out


def check_constant(expr: "RefExpr", plex: str) -> None:
    """Only the constant 1 is accepted (the no-reference fallback of create_study_design)."""
    if expr.is_constant:
        value = eval_constant(expr.tree)
        if value != 1:
            raise InputError(f"references.txt: plex {plex}: Reference '{expr.text}' is the constant "
                             f"{value:g}, not a channel of the plex; only 1 is accepted (a channel whose "
                             "name is a number cannot be used as a reference)")


def write_text_table(df: pl.DataFrame, path: str | os.PathLike) -> None:
    """write.table(quote = FALSE, row.names = FALSE, sep = '\\t'): missing as NA."""
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join(df.columns) + "\n")
        for row in df.iter_rows():
            fh.write("\t".join("NA" if v is None else str(v) for v in row) + "\n")
