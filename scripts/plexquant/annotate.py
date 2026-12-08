"""Load a database bundle and check it against the run (plan R6 'Consistency checks', R7)."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl

from .bundle import BUNDLE_FORMAT, read_bundle_table
from .errors import InputError
from .manifest import md5sum


def no_annotation_table(protein_ids: list[str], columns: list[str], organism: str) -> pl.DataFrame:
    """--no-annotation (debugging): every annotation column empty, is_contaminant by
    PlexedPiper's rule (grepl('Contaminant', protein_id)), no canonical protein."""
    df = pl.DataFrame({"protein_id": sorted(set(protein_ids))}, schema={"protein_id": pl.String})
    return df.with_columns(*(pl.lit(None, dtype=pl.String).alias(c) for c in columns if c != "protein_id"),
                           pl.lit(organism).alias("organism_name"),
                           pl.col("protein_id").str.contains("Contaminant", literal=True).alias("is_contaminant"),
                           pl.lit(False).alias("canonical"))


def load_bundle(manifest_path: str, table_path: str, fasta_md5: str, database: str,
                organism: str) -> tuple[pl.DataFrame, dict]:
    try:
        with open(manifest_path) as fh:
            man = json.load(fh)
    except (OSError, json.JSONDecodeError) as e:
        raise InputError(f"Cannot read the bundle manifest {manifest_path}: {e}") from e
    if not isinstance(man, dict) or not isinstance(man.get("fasta"), dict) \
            or not isinstance(man.get("annotation_table"), dict):
        raise InputError(f"Bundle manifest {manifest_path} is not a plexquant bundle manifest")
    if man.get("bundle_format") == 1:
        raise InputError(f"Bundle {Path(manifest_path).name} was built before the canonical protein rule "
                         "(bundle_format 1): rebuild it with this version of plexquant.bundle")
    if man.get("bundle_format") != BUNDLE_FORMAT:
        raise InputError(f"Bundle {Path(manifest_path).name}: unknown bundle_format {man.get('bundle_format')}")
    if man.get("database") != database:
        raise InputError(f"Bundle {Path(manifest_path).name} is for {man.get('database')}, "
                         f"but -d is {database}")
    if man.get("organism_name") != organism:
        raise InputError(f"Bundle {Path(manifest_path).name} is for '{man.get('organism_name')}', "
                         f"but -c is '{organism}'")
    if man.get("fasta", {}).get("md5") != fasta_md5:
        raise InputError(f"Bundle {Path(manifest_path).name} was built for the FASTA "
                         f"{man.get('fasta', {}).get('file')} (md5 {man.get('fasta', {}).get('md5')}), "
                         f"not for the FASTA given with -f (md5 {fasta_md5})")
    table_md5 = md5sum(table_path)
    if man.get("annotation_table", {}).get("md5") != table_md5:
        raise InputError(f"Bundle table {table_path} does not match its manifest (md5 differs)")
    table = read_bundle_table(table_path)
    need = ["protein_id", "gene_symbol", "entrez_id", "organism_name", "is_contaminant", "canonical"]
    missing = [c for c in need if c not in table.columns]
    if missing:
        raise InputError(f"Bundle table {table_path}: missing column(s) {missing}")
    if any(table.get_column(c).null_count() for c in ("protein_id", "is_contaminant", "canonical")):
        raise InputError(f"Bundle table {table_path}: missing protein_id, is_contaminant or canonical values")
    if not table.filter(~pl.col("is_contaminant")).get_column("canonical").any():
        raise InputError(f"Bundle table {table_path}: no non-contaminant protein is marked canonical")
    if table.get_column("protein_id").is_duplicated().any():
        raise InputError("Bundle table has repeated protein_id values")
    bad = table.filter(pl.col("entrez_id").is_not_null() & ~pl.col("entrez_id").str.contains(r"^[1-9][0-9]*$"))
    if bad.height:
        raise InputError(f"Bundle table {table_path}: {bad.height} entrez_id values are not GeneIDs, for "
                         f"example {bad.get_column('entrez_id').head(3).to_list()}")
    return table, man


def annotation_coverage(df: pl.DataFrame) -> dict:
    """Share of distinct non-contaminant proteins with a gene symbol / Entrez ID."""
    prot = df.filter(~pl.col("is_contaminant")).select("protein_id", "gene_symbol", "entrez_id").unique("protein_id")
    n = prot.height
    if n == 0:
        return {"proteins": 0, "gene_symbol": None, "entrez_id": None}
    return {"proteins": n,
            "gene_symbol": prot.get_column("gene_symbol").is_not_null().sum() / n,
            "entrez_id": prot.get_column("entrez_id").is_not_null().sum() / n}
