"""The MoTrPAC database bundle: a JSON manifest and an annotation table, one row per FASTA entry.

The annotation table has, among others, the columns fasta_id (first word of the FASTA header, as search
engines report it), protein_id (the canonical MoTrPAC protein ID), gene_symbol, entrez_id, organism_name and
is_contaminant. lfquant uses it only as data; it does not depend on the code that builds bundles.
"""

from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

ANNOTATION_COLUMNS = ("fasta_id", "protein_id", "gene_symbol", "entrez_id", "organism_name", "is_contaminant")


@dataclass
class Bundle:
    name: str
    database: str
    organism: str
    fasta_file: str
    fasta_md5: str
    by_fasta_id: dict[str, dict]

    def annotate(self, fasta_id: str) -> dict:
        if fasta_id not in self.by_fasta_id:
            raise SystemExit(f"protein {fasta_id} of the FragPipe results is not in the bundle {self.name}")
        return self.by_fasta_id[fasta_id]


def md5(path: str | Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_bundle(manifest: str | Path, table: str | Path, fasta: str | Path) -> Bundle:
    """Read the bundle; stop if its table was changed or if it was made for another FASTA than the one searched."""
    meta = json.loads(Path(manifest).read_text())
    made_for = meta.get("fasta", {})
    if md5(fasta) != made_for.get("md5"):
        raise SystemExit(f"the bundle {meta.get('name', '')} was made for {made_for.get('file')} (MD5 {made_for.get('md5')}), "
                         f"not for the FASTA that was searched, {Path(fasta).name} (MD5 {md5(fasta)})")
    expected = meta.get("annotation_table", {}).get("md5")
    if expected and md5(table) != expected:
        raise SystemExit(f"{table} does not match the bundle manifest (MD5 differs)")
    rows = {}
    with open(table, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in ANNOTATION_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"bundle table lacks the column(s) {missing}")
        for r in reader:
            rows[r["fasta_id"]] = r
    return Bundle(name=meta.get("name", ""), database=meta.get("database", ""),
                  organism=meta.get("organism_name", ""), fasta_file=made_for.get("file", ""),
                  fasta_md5=made_for["md5"], by_fasta_id=rows)
