"""Database bundle: an annotation table and a manifest, built once for a search FASTA.

The annotation table has one row per protein_id (the FASTA ID after the ID rule
of the database, plan R4 step 11). When several FASTA headers give the same
protein_id, the first header is kept (as PlexedPiper keeps it) and the others
are listed in the manifest. Columns:

    protein_id, gene_symbol, entrez_id, gene_id, organism_name, is_contaminant,
    canonical, fasta_id, entrez_source, then the header columns that PlexedPiper
    0.4.1 writes for UniProt or GENCODE.

Gene symbols come from the release itself: the RefSeq GFF3 file of the genome
annotation the FASTA was made from, `GN=` in UniProt headers, field 7 of
GENCODE headers. Entrez Gene IDs come from the GFF3 (RefSeq), GENCODE's
metadata.EntrezGene (by transcript) and NCBI gene_info (by Ensembl gene, then by
symbol, the lookup PlexedPiper makes in the OrgDb). Contaminants are marked by
the rules listed in the manifest. Nothing is downloaded.

`canonical` is TRUE for the canonical protein of a gene (plexquant names each group
of indistinguishable proteins after its canonical member):
- UniProt: an accession without an isoform suffix (P12345, not P12345-2), read
  from the FASTA headers.
- RefSeq: the protein of an mRNA tagged "RefSeq Select" or "MANE Select" in the
  NCBI GFF3 (--refseq-gff, required), same accession and version.
- GENCODE: the protein of the transcript tagged "Ensembl_canonical" (or the tag
  given with --gencode-canonical-tag) in the GENCODE GTF (--gencode-gtf,
  required), matched by the transcript ID in the FASTA header. A FASTA that
  dropped duplicate sequences (basicPCnr) may lack that protein: then the FASTA
  protein of the same gene with the identical sequence is canonical, found in
  --gencode-translations (gencode.vNN.pc_translations.fa.gz).
The build stops when the source is missing, has no tags, or gives a canonical
protein to fewer than half of the genes (an annotation of another release).

Usage:
    python -m plexquant.bundle --fasta db.fasta --database GENCODE \
        --organism "Homo sapiens" --gene-info Homo_sapiens.gene_info.gz \
        --gencode-entrez gencode.v50.metadata.EntrezGene.gz \
        --gencode-gtf gencode.v50.annotation.gtf.gz \
        --gencode-translations gencode.v50.pc_translations.fa.gz --out bundles/gencode_v50
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import json
import logging
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

import polars as pl

from .errors import InputError
from .manifest import md5sum
from .readers import FastaEntry, read_fasta, require_file

log = logging.getLogger("plexquant")

UNIPROT_ID_RE = re.compile(r"((sp|tr)\|)?([^|]*)(.*)?")
GENCODE_ID_RE = re.compile(r"(ENSP[^|]+).*")
TAXON = {"Homo sapiens": "9606", "Rattus norvegicus": "10116", "Mus musculus": "10090"}

UNIPROT_EXTRA = ["feature", "database", "uniprot_acc", "isoform", "entry_name", "description",
                 "organism", "organism_id", "protein_existence", "sequence_version"]
GENCODE_EXTRA = ["transcript_id", "havana_gene", "havana_transcript", "transcript",
                 "protein_length"]
INTEGER_COLUMNS = ["isoform", "organism_id", "protein_existence", "sequence_version",
                   "protein_length"]
BASE_COLUMNS = ["protein_id", "gene_symbol", "entrez_id", "gene_id", "organism_name",
                "is_contaminant", "canonical", "fasta_id", "entrez_source"]
BOOLEAN_COLUMNS = ["is_contaminant", "canonical"]
BUNDLE_FORMAT = 2  # 2: with the canonical column (2026-12-05)
REFSEQ_CANONICAL_TAGS = ("RefSeq Select", "MANE Select")
GENCODE_CANONICAL_TAGS = ("Ensembl_canonical", "MANE_Select")
MIN_GENES_WITH_CANONICAL = 0.5
MIN_IDS_IN_ANNOTATION = 0.9  # share of the FASTA's IDs found in the GFF3 or GTF (same release: 100%)
MIN_TRANSLATIONS_FOUND = 0.9  # share of the dropped canonical transcripts found in --gencode-translations


def apply_id_rule(database: str, first_word: str) -> str:
    """The ID rule of run_plexedpiper() 0.4.1 (lines 184-206): R sub() keeps the
    text before the match, replaces the match by the group."""
    if database == "REFSEQ":
        return first_word
    rx, grp = (UNIPROT_ID_RE, 3) if database == "UNIPROT" else (GENCODE_ID_RE, 1)
    m = rx.search(first_word)
    if not m:
        return first_word
    return first_word[: m.start()] + (m.group(grp) or "") + first_word[m.end():]


def id_rule_expr(database: str, col: pl.Expr) -> pl.Expr:
    if database == "REFSEQ":
        return col
    if database == "UNIPROT":
        return col.str.replace(r"((sp|tr)\|)?([^|]*)(.*)?", "${3}")
    return col.str.replace(r"(ENSP[^|]+).*", "${1}")


# ---- Header parsers (MSnID parse_FASTA_names) -------------------------------------

_UNIPROT_HEADER = re.compile(
    r"(?P<feature>^(?P<database>[^|]+)\|(?P<unique_id>(?P<uniprot_acc>[^|-]+)-?(?P<isoform>\d*))"
    r"\|(?P<entry_name>\w+))\s+(?P<description>.*)\s+OS=(?P<organism>.*)\s+OX=(?P<organism_id>\d+).*$")
_GN = re.compile(r".*(?<=GN=)(\S+).*")
_PE = re.compile(r".*(?<=PE=)(\d+).*")
_SV = re.compile(r".*(?<=SV=)(\d+)")
_GENCODE_HEADER = re.compile(r"\|".join([r"([^|]+)"] * 8) + r".*")


def _na(value: str | None, header: str | None) -> str | None:
    if value is None or value in ("", "-") or value == header:
        return None
    return value


def _int_or_none(value: str | None) -> str | None:
    """R's as.numeric(): text that is not a number becomes NA."""
    return value if value is not None and value.isascii() and value.isdigit() else None


_UNIPROT_FIRST = re.compile(r"^(?P<feature>(?P<database>[^|]+)\|(?P<unique_id>(?P<uniprot_acc>[^|-]+)-?"
                            r"(?P<isoform>\d*))\|(?P<entry_name>\w+))(?:\s+(?P<rest>.*))?$")
_TAG = re.compile(r"\s(OS|OX|GN|PE|SV)=")


def _uniprot_tags(header: str) -> dict | None:
    """Fallback for headers without OX= (UniProt releases before late 2017):
    the tags are read one by one. MSnID's pattern needs OX= and would return NA."""
    m = _UNIPROT_FIRST.match(header)
    if not m:
        return None
    rest = " " + (m.group("rest") or "")  # a bare header has no description and no tags
    parts = _TAG.split(rest)
    out = {k: m.group(k) for k in ("feature", "database", "unique_id", "uniprot_acc", "isoform", "entry_name")}
    out["description"] = parts[0].strip()
    tags = dict(zip(parts[1::2], (v.strip() for v in parts[2::2])))
    out["organism"] = tags.get("OS")
    out["organism_id"] = tags.get("OX")
    return out


def parse_uniprot_header(header: str) -> dict | None:
    if header.lower().startswith("contaminant"):
        return None
    m = _UNIPROT_HEADER.search(header)
    if m:
        out = {k: _na(m.group(k), header) for k in
               ("feature", "database", "unique_id", "uniprot_acc", "isoform", "entry_name",
                "description", "organism", "organism_id")}
    else:
        t = _uniprot_tags(header)
        if t is None:
            return None
        out = {k: _na(v, None) for k, v in t.items()}  # a bare header is its own feature
    out["gene"] = _na(_GN.sub(r"\1", header, count=1), header)
    out["protein_existence"] = _na(_PE.sub(r"\1", header, count=1), header)
    out["sequence_version"] = _na(_SV.sub(r"\1", header, count=1), header)
    for k in ("isoform", "organism_id", "protein_existence", "sequence_version"):
        out[k] = _int_or_none(out[k])
    return out


def parse_gencode_header(header: str) -> dict | None:
    if header.lower().startswith("contaminant"):
        return None
    m = _GENCODE_HEADER.search(header)
    if not m:
        return None
    names = ["protein_id", "transcript_id", "gene_id", "havana_gene", "havana_transcript",
             "transcript", "gene", "protein_length"]
    out = {k: _na(v, header) for k, v in zip(names, m.groups())}
    out["protein_length"] = _int_or_none(out["protein_length"])
    return out


_REFSEQ_ORGANISM = re.compile(r"\[([^\[\]]+)\]\s*$")


def refseq_organism(header: str) -> str | None:
    m = _REFSEQ_ORGANISM.search(header)
    return m.group(1) if m else None


# ---- Annotation sources --------------------------------------------------------

def _open_text(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def read_refseq_gff(path: str | Path) -> tuple[dict[str, tuple[str | None, set[str]]],
                                               dict[str, dict[str | None, set[str]]]]:
    """protein_id (with version) -> (gene symbol, GeneIDs) from CDS features, and, for the
    proteins whose CDS rows name several genes with different GeneIDs, the genes. The
    symbol and the GeneIDs always come from the same gene: the one with a GeneID, then a
    symbol, then the smallest GeneID (build_bundle applies the NCBI rule when it can)."""
    genes: dict[str, dict[str | None, set[str]]] = {}
    with _open_text(path) as fh:
        for line in fh:
            if "\tCDS\t" not in line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            prot = gene = None
            gids: set[str] = set()
            for field in parts[8].split(";"):
                key, _, val = field.partition("=")
                val = unquote(val)
                if key == "protein_id":
                    prot = val
                elif key == "gene":
                    gene = val
                elif key == "Dbxref":
                    gids.update(x[7:] for x in val.split(",") if x.startswith("GeneID:") and valid_gene_id(x[7:]))
            if prot:
                genes.setdefault(prot, {}).setdefault(gene, set()).update(gids)
    out: dict[str, tuple[str | None, set[str]]] = {}
    several: dict[str, dict[str | None, set[str]]] = {}
    for prot, by_gene in genes.items():
        named = [g for g in by_gene if g is not None]
        if None in by_gene and len(named) == 1:  # rows of one gene, some without gene=
            by_gene[named[0]].update(by_gene.pop(None))
        elif None in by_gene and named and not by_gene[None]:
            del by_gene[None]
        if len(named) > 1 and len(set().union(*by_gene.values())) > 1:
            several[prot] = by_gene
        gene = sorted(by_gene, key=lambda g: (not by_gene[g], g is None,
                                              min((int(x) for x in by_gene[g]), default=10**12), g or ""))[0]
        out[prot] = (gene, by_gene[gene])
    return out, several


def read_refseq_canonical(path: str | Path) -> tuple[set[str], int]:
    """Proteins of the mRNAs tagged "RefSeq Select" or "MANE Select" in an NCBI GFF3: the
    tag is on the mRNA row, the protein on the CDS rows whose Parent is that mRNA.
    Returns the protein IDs (with version) and the number of tagged mRNAs."""
    tagged: set[str] = set()
    prot_of: dict[str, set[str]] = defaultdict(set)
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or ("\tmRNA\t" not in line and "\tCDS\t" not in line):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2] not in ("mRNA", "CDS"):
                continue
            attrs = dict(f.partition("=")[::2] for f in parts[8].split(";") if f)
            if parts[2] == "mRNA":
                tags = {unquote(t).strip() for t in attrs.get("tag", "").split(",")}
                if tags & set(REFSEQ_CANONICAL_TAGS) and attrs.get("ID"):
                    tagged.add(unquote(attrs["ID"]))
            elif attrs.get("protein_id"):
                for parent in attrs.get("Parent", "").split(","):
                    if parent:
                        prot_of[unquote(parent)].add(unquote(attrs["protein_id"]))
    return {p for m in tagged for p in prot_of.get(m, ())}, len(tagged)


_GTF_TX = re.compile(r'transcript_id "([^"]+)"')
_GTF_GENE = re.compile(r'gene_id "([^"]+)"')


def read_gencode_canonical(path: str | Path, tag: str) -> tuple[dict[str, str], set[str]]:
    """transcript_id -> gene_id of the GTF transcript rows that carry `tag "<tag>"` and have CDS
    rows (coding), and the IDs of all transcript rows (to check that the GTF is of the FASTA's
    release)."""
    want = f'tag "{tag}"'
    out: dict[str, str] = {}
    every: set[str] = set()
    coding: set[str] = set()
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if "\tCDS\t" in line:
                tx = _GTF_TX.search(line)
                if tx:
                    coding.add(tx.group(1))
                continue
            if "\ttranscript\t" not in line:
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9 or parts[2] != "transcript":
                continue
            tx = _GTF_TX.search(parts[8])
            if not tx:
                continue
            every.add(tx.group(1))
            gene = _GTF_GENE.search(parts[8]) if want in parts[8] else None
            if gene:
                out[tx.group(1)] = gene.group(1)
    if coding:  # a non-coding canonical transcript has no protein: its gene has no canonical protein
        out = {t: g for t, g in out.items() if t in coding}
    return out, every


def read_gencode_translations(path: str | Path, transcripts: set[str]) -> dict[str, str]:
    """transcript_id (field 2 of the header) -> protein sequence, for the given
    transcripts (GENCODE pc_translations FASTA)."""
    out: dict[str, str] = {}
    for e in read_fasta(path):
        f = e.first_word.split("|")
        if len(f) > 1 and f[1] in transcripts:
            out[f[1]] = e.seq
    return out


class GeneInfo:
    """NCBI gene_info for one taxon: GeneID -> symbol and type, symbol -> GeneIDs,
    Ensembl gene (no version) -> GeneIDs."""

    def __init__(self, path: str | Path, taxon: str | None):
        self.symbol: dict[str, str] = {}
        self.gtype: dict[str, str] = {}
        self.by_symbol: dict[str, set[str]] = defaultdict(set)
        self.by_ensembl: dict[str, set[str]] = defaultdict(set)
        with _open_text(path) as fh:
            header = fh.readline().lstrip("#").rstrip("\r\n").split("\t")
            ix = {c: i for i, c in enumerate(header)}
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                if len(f) < len(header):
                    continue
                if taxon and f[ix["tax_id"]] != taxon:
                    continue
                gid, sym = f[ix["GeneID"]], f[ix["Symbol"]]
                if not valid_gene_id(gid):
                    continue
                self.symbol[gid] = sym
                self.gtype[gid] = f[ix["type_of_gene"]]
                self.by_symbol[sym].add(gid)
                for x in f[ix["dbXrefs"]].split("|"):
                    if x.startswith("Ensembl:"):
                        self.by_ensembl[x[8:].split(".")[0]].add(gid)

    def choose(self, gids: set[str], symbol: str | None) -> str | None:
        """Several GeneIDs for one protein: the one whose symbol equals the
        protein's symbol, then protein-coding, then the smallest number."""
        if not gids:
            return None
        return sorted(gids, key=lambda g: (symbol is None or self.symbol.get(g) != symbol,
                                           self.gtype.get(g) != "protein-coding",
                                           int(g) if g.isdigit() else 10**12))[0]


def read_mapping_tsv(path: str | Path) -> dict[str, tuple[str | None, set[str]]]:
    """Generic source: a tab-separated file with the columns protein_id, gene_symbol,
    entrez_id (any release; for example exported from an OrgDb). A protein may have
    several rows; the symbols must agree."""
    records: dict[str, list[tuple[str | None, str | None]]] = defaultdict(list)
    with _open_text(path) as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        try:
            ip, isym, ient = (header.index(c) for c in ("protein_id", "gene_symbol", "entrez_id"))
        except ValueError as e:
            raise InputError(f"{path}: needs the columns protein_id, gene_symbol, entrez_id") from e
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if len(f) < len(header):
                continue
            sym = f[isym] if f[isym] not in ("", "NA", "-") else None
            gid = f[ient] if valid_gene_id(f[ient]) else None
            if (sym, gid) not in records[f[ip]]:
                records[f[ip]].append((sym, gid))
    return dict(records)


_GENE_ID = re.compile(r"[1-9][0-9]*")


def valid_gene_id(g: str | None) -> bool:
    """NCBI GeneIDs are positive integers written without leading zeros (the rule of
    annotate.load_bundle); anything else ('-', '', 'NA', '0123') is missing."""
    return bool(g) and _GENE_ID.fullmatch(g) is not None


def choose_record(recs: list[tuple[str | None, str | None]], symbol: str | None
                  ) -> tuple[tuple[str | None, str | None] | None, bool]:
    """One whole (symbol, GeneID) record of a mapping table: the one whose symbol is
    the protein's symbol (when known), then one with both values, then the smallest
    GeneID. Returns the record and whether the choice was ambiguous."""
    if not recs:
        return None, False
    def key(r):
        return (symbol is not None and r[0] != symbol, (r[0] is None) + (r[1] is None),
                int(r[1]) if r[1] else 10**12)
    ranked = sorted(recs, key=key)
    ambiguous = len({r[1] for r in recs if r[1]}) > 1
    return ranked[0], ambiguous


def mapping_gene_ids(recs: list[tuple[str | None, str | None]], symbol: str | None) -> set[str]:
    """GeneIDs a mapping table gives a protein whose gene symbol is `symbol` (UniProt GN=,
    GENCODE field 7): those of its records with that symbol, else of its records without a
    symbol; for a protein without a symbol, all of them. The choice among several (NCBI
    symbol, protein-coding, smallest) is made afterwards, as for every source."""
    if symbol is None:
        return {r[1] for r in recs if r[1]}
    same = {r[1] for r in recs if r[0] == symbol and r[1]}
    return same or {r[1] for r in recs if r[0] is None and r[1]}


def read_gencode_entrez(path: str | Path) -> dict[str, set[str]]:
    out: dict[str, set[str]] = defaultdict(set)
    with _open_text(path) as fh:
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if len(f) >= 2 and valid_gene_id(f[1]):
                out[f[0]].add(f[1])
    return out


def _by_base(table: dict[str, tuple[str | None, set[str]]]) -> dict[str, str]:
    """accession without version -> the key with the highest version."""
    best: dict[str, tuple[int, str]] = {}
    for key in table:
        base, _, ver = key.rpartition(".")
        if not base or not ver.isdigit():
            continue
        if base not in best or int(ver) > best[base][0]:
            best[base] = (int(ver), key)
    return {b: k for b, (_, k) in best.items()}


def read_contaminant_ids(path: str | Path) -> set[str]:
    """First words of the headers of a contaminant FASTA."""
    return {e.first_word for e in read_fasta(path)}


# ---- Builder --------------------------------------------------------------------

def build_bundle(fasta: str, database: str, organism: str, out_prefix: str,
                 refseq_gff: str | None = None, gene_info: str | None = None,
                 gencode_entrez: str | None = None, name: str | None = None,
                 mapping_tsv: str | None = None, contaminants: str | None = None,
                 taxon_id: str | None = None, gencode_gtf: str | None = None,
                 gencode_translations: str | None = None,
                 gencode_canonical_tag: str = "Ensembl_canonical") -> dict:
    database = database.upper()
    if database not in ("REFSEQ", "UNIPROT", "GENCODE"):
        raise InputError(f"Unknown database {database}")
    # The canonical source of each database (plexquant names a group of indistinguishable
    # proteins after its canonical member): checked first, so that a missing one stops at once.
    if database == "REFSEQ" and not refseq_gff:
        raise InputError("RefSeq bundles need --refseq-gff (the NCBI GFF3 of the FASTA's annotation "
                         "release): it gives the canonical proteins (mRNAs tagged 'RefSeq Select' or "
                         "'MANE Select') and the genes")
    if database == "GENCODE" and not gencode_gtf:
        raise InputError("GENCODE bundles need --gencode-gtf (gencode.vNN.annotation.gtf[.gz] of the FASTA's "
                         f"release): it gives the canonical transcripts (tag {gencode_canonical_tag})")
    if database == "GENCODE" and gencode_canonical_tag not in GENCODE_CANONICAL_TAGS:
        raise InputError(f"--gencode-canonical-tag must be one of {list(GENCODE_CANONICAL_TAGS)}")
    if database != "GENCODE" and (gencode_gtf or gencode_translations):
        raise InputError("--gencode-gtf and --gencode-translations are for GENCODE bundles only")
    for p in (fasta, refseq_gff, gene_info, gencode_entrez, mapping_tsv, contaminants, gencode_gtf,
              gencode_translations):
        if p:
            require_file(p)  # before anything is written
    taxon = taxon_id or TAXON.get(organism)
    if taxon is None and (gene_info or database == "UNIPROT"):
        raise InputError(f"No NCBI taxon ID known for '{organism}': give --taxon-id")
    contaminant_ids = read_contaminant_ids(contaminants) if contaminants else set()
    entries: list[FastaEntry] = read_fasta(fasta)
    log.info("FASTA %s: %d entries", fasta, len(entries))
    decoys = [e for e in entries if e.first_word.startswith("XXX_")]
    if decoys:  # a target-decoy FASTA: decoys never reach the annotation step
        log.info("skipping %d decoy (XXX_) entries", len(decoys))
        entries = [e for e in entries if not e.first_word.startswith("XXX_")]
    fmt = {"REFSEQ": re.compile(r"^[NXYWA]P_\d+(\.\d+)?$"), "UNIPROT": re.compile(r"^(sp|tr)\|"),
           "GENCODE": re.compile(r"^ENSP\d+")}[database]
    def uniprot_species(header: str) -> bool | None:
        """True or False when OX= (or, without OX=, OS=) names the species; None without both."""
        ox = re.search(r"\sOX=(\d+)", header)
        if ox:
            return ox.group(1) == taxon if taxon else None
        os_m = re.search(r"\sOS=(.+?)(?:\s(?:OX|GN|PE|SV)=|$)", header)
        return os_m.group(1).strip() == organism if os_m else None

    def foreign(e: FastaEntry) -> bool:
        if database == "UNIPROT":
            return uniprot_species(e.header) is False
        org = refseq_organism(e.header) if database == "REFSEQ" else None
        return bool(org and org != organism)
    likely = [e for e in entries if "contaminant" not in e.first_word.lower() and not e.first_word.startswith("CON__")
              and e.first_word not in contaminant_ids and not foreign(e)]
    target_canonical = set()
    if database == "UNIPROT":
        for e in entries:
            f = _UNIPROT_FIRST.match(e.header)
            if f and uniprot_species(e.header):
                target_canonical.add(f.group("uniprot_acc"))
    has_swissprot = database == "UNIPROT" and any(e.first_word.startswith("sp|") for e in likely)
    share = sum(1 for e in likely if fmt.match(e.first_word)) / max(len(likely), 1)
    if share < 0.5:
        raise InputError(f"Only {share:.1%} of the FASTA entries look like {database} entries: "
                         "is --database right?")
    ginfo = GeneInfo(gene_info, taxon) if gene_info else None
    gff, gff_several = read_refseq_gff(refseq_gff) if refseq_gff else (None, {})
    mapping = read_mapping_tsv(mapping_tsv) if mapping_tsv else None
    genc = read_gencode_entrez(gencode_entrez) if gencode_entrez else None
    genc_norm: dict[str, set[str]] | None = None  # keys without _PAR_Y
    if genc is not None:
        genc_norm = defaultdict(set)
        for k, v in genc.items():
            genc_norm[k.replace("_PAR_Y", "")].update(v)
    refseq_canonical: set[str] = set()
    if database == "REFSEQ":
        refseq_canonical, n_tagged = read_refseq_canonical(refseq_gff)
        if not n_tagged:
            raise InputError(f"{Path(refseq_gff).name} has no mRNA tagged {' or '.join(REFSEQ_CANONICAL_TAGS)}: "
                             "it cannot give the canonical proteins (annotation releases before 2019 lack "
                             "the tag)")
    gencode_tx: dict[str, str] = {}
    gtf_all: set[str] = set()
    if database == "GENCODE":
        gencode_tx, gtf_all = read_gencode_canonical(gencode_gtf, gencode_canonical_tag)
        if not gencode_tx:
            raise InputError(f"{Path(gencode_gtf).name} has no transcript tagged {gencode_canonical_tag}")
    # RefSeq sources in priority order: the GFF3, then the mapping table.
    mapping_one = None
    if mapping is not None:  # whole records, for the RefSeq lookups below
        mapping_one = {}
        for k, recs in mapping.items():
            r, _ = choose_record(recs, None)  # the symbol of the protein; then all its GeneIDs
            sym = r[0] if r else None
            mapping_one[k] = (sym, mapping_gene_ids(recs, sym))
    refseq_sources = [(t, lbl, _by_base(t)) for t, lbl in ((gff, "gff"), (mapping_one, "mapping_tsv")) if t]

    rows: dict[str, dict] = {}
    duplicates: list[dict] = []
    rule_counts: Counter = Counter()
    source_counts: Counter = Counter()
    multi_gene = Counter()
    gencode_seq: dict[str, str] = {}
    for e in entries:
        fid = e.first_word
        pid = apply_id_rule(database, fid)
        if pid in rows:
            duplicates.append({"protein_id": pid, "kept": rows[pid]["fasta_id"], "dropped": fid})
            continue
        row = {c: None for c in BASE_COLUMNS}
        row.update(protein_id=pid, fasta_id=fid, organism_name=organism)
        # Contaminant rules
        rules = []
        if "contaminant" in fid.lower():
            rules.append("word 'Contaminant' in the ID, any case (PlexedPiper rule)")
        if fid.startswith("CON__"):
            rules.append("MaxQuant CON__ prefix")
        if fid in contaminant_ids:
            rules.append("in the --contaminants FASTA")
        if database == "GENCODE" and not fid.startswith("ENSP"):
            rules.append("GENCODE entry without an ENSP ID")
        if database == "UNIPROT":  # the species tags; for untagged entries, the contaminant list if given
            m = re.search(r"\sOX=(\d+)", e.header)
            os_m = re.search(r"\sOS=(.+?)(?:\s(?:OX|GN|PE|SV)=|$)", e.header)
            if m and m.group(1) != taxon:
                rules.append("UniProt OX= of another species")
            elif not m and os_m and os_m.group(1).strip() != organism:
                rules.append("UniProt OS= of another species (no OX=)")
            elif not m and not os_m and not contaminant_ids:
                f = _UNIPROT_FIRST.match(e.header)
                if not (f and f.group("uniprot_acc") in target_canonical):
                    rules.append("UniProt entry without OS= and OX=")
        if database == "REFSEQ":
            org = refseq_organism(e.header)
            if org and org != organism:
                rules.append("RefSeq [organism] of another species")
        for r in rules:
            rule_counts[r] += 1
        row["is_contaminant"] = bool(rules)
        row["canonical"] = database == "REFSEQ" and not rules and fid in refseq_canonical

        gids: set[str] = set()
        src = None
        several_offered = False
        if database == "REFSEQ" and not rules:
            hit = None
            base = fid.rsplit(".", 1)[0]
            for table, label, by_base in refseq_sources:
                cand, csrc, ckey = None, None, None
                if fid in table:
                    cand, csrc, ckey = table[fid], label, fid
                elif base in by_base:  # the version differs between releases
                    cand, csrc, ckey = table[by_base[base]], f"{label}_other_version", by_base[base]
                elif base in table:  # a table without versions (for example an OrgDb)
                    cand, csrc, ckey = table[base], f"{label}_no_version", base
                if cand is None:
                    continue
                offered = False  # did this source offer several GeneIDs?
                if label == "gff" and ckey in gff_several:
                    offered = True
                    groups = gff_several[ckey]
                    if ginfo:  # the NCBI rule over the genes: own symbol, protein-coding, smallest
                        best = sorted(groups, key=lambda g: (
                            not groups[g], not any(ginfo.symbol.get(x) == g for x in groups[g]),
                            not any(ginfo.gtype.get(x) == "protein-coding" for x in groups[g]),
                            min((int(x) for x in groups[g]), default=10**12), g or ""))[0]
                        cand = (best, groups[best])
                if label == "mapping_tsv":
                    if hit is not None and hit[0] is not None:  # the GeneIDs of the GFF's symbol
                        cand = (hit[0], mapping_gene_ids(mapping.get(ckey, []), hit[0]))
                    offered = len({r[1] for r in mapping.get(ckey, []) if r[1]}) > 1
                if hit is None:
                    hit, src, several_offered = cand, csrc, offered
                elif not hit[1] and cand[1] and (hit[0] is None or cand[0] in (None, hit[0])):
                    hit, src = (hit[0] or cand[0], cand[1]), f"{src}+{csrc}"  # GeneID from the next source
                    several_offered = offered
                if hit[1]:
                    break
            if hit is not None:
                row["gene_symbol"] = hit[0]
                gids = set(hit[1])
        elif database == "UNIPROT":
            f = parse_uniprot_header(e.header)
            if f:
                for k in UNIPROT_EXTRA:
                    row[k] = f.get(k)
                row["gene_symbol"] = f["gene"]
                row["canonical"] = (not rules and bool(f.get("uniprot_acc")) and f.get("isoform") is None
                                    and (f.get("database") == "sp" or not has_swissprot))
            if mapping is not None and not rules:
                acc = row.get("uniprot_acc")
                for k, label in ((pid, "mapping_tsv"), (acc, "mapping_tsv_canonical")):
                    recs = mapping.get(k, []) if k else []
                    ids = mapping_gene_ids(recs, row["gene_symbol"])
                    if ids:
                        gids, src = ids, label
                        several_offered = len({r[1] for r in recs if r[1]}) > 1
                        break
            if not gids and row["gene_symbol"] and ginfo and not rules:
                gids = set(ginfo.by_symbol.get(row["gene_symbol"], set()))
                src = "gene_info_symbol" if gids else None
        else:  # GENCODE
            f = parse_gencode_header(e.header) if not rules else None
            if f:
                for k in GENCODE_EXTRA:
                    row[k] = f.get(k)
                row["gene_id"] = f.get("gene_id")
                row["gene_symbol"] = f.get("gene")
                tx = f.get("transcript_id") or ""
                row["canonical"] = tx in gencode_tx
                gencode_seq[pid] = e.seq
                if mapping is not None and pid in mapping:
                    ids = mapping_gene_ids(mapping[pid], row["gene_symbol"])
                    if ids:
                        gids, src = ids, "mapping_tsv"
                        several_offered = len({r[1] for r in mapping[pid] if r[1]}) > 1
                for t in (tx, tx.replace("_PAR_Y", "")):
                    for table in (genc, genc_norm):
                        if not gids and table is not None and t in table:
                            gids, src = set(table[t]), "gencode_metadata_EntrezGene"
                if not gids and ginfo and row["gene_id"]:
                    gids = set(ginfo.by_ensembl.get(row["gene_id"].split(".")[0], set()))
                    src = "gene_info_ensembl" if gids else None
                if not gids and ginfo and row["gene_symbol"]:
                    gids = set(ginfo.by_symbol.get(row["gene_symbol"], set()))
                    src = "gene_info_symbol" if gids else None
        if gids and (len(gids) > 1 or several_offered):  # the source offered several GeneIDs
            multi_gene[src] += 1
        if gids:
            row["entrez_id"] = (ginfo.choose(gids, row["gene_symbol"]) if ginfo
                                else sorted(gids, key=lambda g: int(g) if g.isdigit() else 10**12)[0])
            row["entrez_source"] = src
            if database == "REFSEQ":
                row["gene_id"] = row["entrez_id"]
            source_counts[src] += 1
        rows[pid] = row

    # ---- GENCODE: canonical proteins that the FASTA dropped as duplicate sequences (basicPCnr)
    found_by_sequence = not_found = 0
    if database == "GENCODE":
        fasta_tx = {r["transcript_id"] for r in rows.values() if r.get("transcript_id")}
        fasta_genes = {r["gene_id"] for r in rows.values() if r["gene_id"] and not r["is_contaminant"]}
        absent = {tx: g for tx, g in gencode_tx.items() if tx not in fasta_tx and g in fasta_genes}
        if absent and not gencode_translations:
            raise InputError(f"{len(absent)} canonical transcripts of genes in the FASTA have no protein in it "
                             "(dropped as duplicate sequences?): give --gencode-translations "
                             "(gencode.vNN.pc_translations.fa[.gz]) to find their proteins by sequence")
        if absent:
            seq_of = read_gencode_translations(gencode_translations, set(absent))
            found = len(seq_of) / len(absent)
            if found < MIN_TRANSLATIONS_FOUND:
                raise InputError(f"--gencode-translations holds only {len(seq_of)} of the {len(absent)} canonical "
                                 f"transcripts missing from the FASTA ({found:.1%}): is it "
                                 "gencode.vNN.pc_translations.fa of the FASTA's release?")
            by_gene_seq: dict[tuple[str, str], list[str]] = defaultdict(list)
            for pid, r in rows.items():
                if pid in gencode_seq and r["gene_id"]:
                    by_gene_seq[(r["gene_id"], gencode_seq[pid])].append(pid)
            for tx, g in sorted(absent.items()):
                hits = by_gene_seq.get((g, seq_of[tx]), []) if tx in seq_of else []
                not_found += not hits
                for pid in hits:
                    if not rows[pid]["canonical"]:
                        rows[pid]["canonical"] = True
                        found_by_sequence += 1

    # ---- the annotation file must be of the FASTA's release, and give most genes a canonical protein
    gene_key = "gene_symbol" if database == "UNIPROT" else "gene_id"
    target_rows = [r for r in rows.values() if not r["is_contaminant"]]
    src = Path(refseq_gff).name if database == "REFSEQ" else Path(gencode_gtf).name if database == "GENCODE" \
        else "the FASTA headers"
    ids_share = None
    if database in ("REFSEQ", "GENCODE"):
        ids = [r["fasta_id"] for r in target_rows] if database == "REFSEQ" \
            else [r["transcript_id"] for r in target_rows if r.get("transcript_id")]
        known = gff if database == "REFSEQ" else gtf_all
        ids_share = sum(1 for i in ids if i in known) / len(ids) if ids else 0.0
        if ids_share < MIN_IDS_IN_ANNOTATION:
            what = "proteins" if database == "REFSEQ" else "transcripts"
            raise InputError(f"Only {ids_share:.1%} of the FASTA's {what} are in {src}: it is not the annotation "
                             "of the FASTA's release")
    genes = {r[gene_key] for r in target_rows if r[gene_key]}
    per_gene = Counter(r[gene_key] for r in target_rows if r[gene_key] and r["canonical"])
    gene_share = len(per_gene) / len(genes) if genes else 0.0
    if genes and gene_share < MIN_GENES_WITH_CANONICAL:
        raise InputError(f"Only {len(per_gene)} of {len(genes)} genes of the FASTA ({gene_share:.1%}) get a "
                         f"canonical protein from {src}: is it the annotation of the FASTA's release?")
    if not any(r["canonical"] for r in target_rows):
        raise InputError(f"No protein of the FASTA gets a canonical mark from {src}")
    canonical_info = {
        "rule": {"UNIPROT": "UniProt accession without an isoform suffix (P12345, not P12345-2), from the "
                            "FASTA headers; Swiss-Prot (sp|) entries only, when the FASTA has any",
                 "REFSEQ": "protein of an mRNA tagged 'RefSeq Select' or 'MANE Select' in the NCBI GFF3, same "
                           "accession and version",
                 "GENCODE": f"protein of the coding transcript tagged '{gencode_canonical_tag}' in the GENCODE GTF, "
                            "matched by the transcript ID of the FASTA header; if the FASTA dropped it as a "
                            "duplicate sequence, the FASTA protein of the same gene with the identical "
                            "sequence"}[database],
        "proteins": sum(1 for r in rows.values() if r["canonical"]),
        "genes": len(genes),
        "genes_with_canonical": len(per_gene),
        "genes_with_several_canonical": sum(1 for v in per_gene.values() if v > 1),
    }
    if ids_share is not None:
        canonical_info["fasta_ids_in_annotation_file"] = round(ids_share, 6)
    if database == "REFSEQ":
        canonical_info.update(mrnas_tagged=n_tagged, tagged_proteins=len(refseq_canonical))
    if database == "GENCODE":
        canonical_info.update(tag=gencode_canonical_tag, transcripts_tagged=len(gencode_tx),
                              found_by_sequence=found_by_sequence,
                              canonical_transcripts_of_fasta_genes_not_found=not_found)

    extra = UNIPROT_EXTRA if database == "UNIPROT" else GENCODE_EXTRA if database == "GENCODE" else []
    columns = BASE_COLUMNS + extra
    table = pl.DataFrame([{c: r.get(c) for c in columns} for r in rows.values()],
                         schema={c: (pl.Boolean if c in BOOLEAN_COLUMNS else pl.String) for c in columns})
    out_prefix_p = Path(out_prefix)
    out_prefix_p.parent.mkdir(parents=True, exist_ok=True)
    table_path = out_prefix_p.with_name(out_prefix_p.name + ".annotation.tsv")
    man_path = out_prefix_p.with_name(out_prefix_p.name + ".manifest.json")
    tmp_table = table_path.with_name(table_path.name + ".partial")
    tmp_man = man_path.with_name(man_path.name + ".partial")
    write_bundle_table(table, tmp_table)
    if read_bundle_table(tmp_table).height != table.height:
        raise RuntimeError(f"{tmp_table}: the table read back has a different number of rows")

    targets = table.filter(~pl.col("is_contaminant"))
    sources = []
    for role, p in (("refseq_gff", refseq_gff), ("gene_info", gene_info),
                    ("gencode_entrez", gencode_entrez), ("gencode_gtf", gencode_gtf),
                    ("gencode_translations", gencode_translations), ("mapping_tsv", mapping_tsv),
                    ("contaminants", contaminants)):
        if p:
            sources.append({"role": role, "file": Path(p).name, "md5": md5sum(p),
                            "bytes": Path(p).stat().st_size})
    manifest = {
        "bundle_format": BUNDLE_FORMAT,
        "name": name or out_prefix_p.name,
        "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "database": database,
        "organism_name": organism,
        "taxon_id": taxon,
        "id_rule": {"REFSEQ": "first word of the header, unchanged",
                    "UNIPROT": r"sub('((sp|tr)\|)?([^|]*)(.*)?', '\3', first word)",
                    "GENCODE": r"sub('(ENSP[^|]+).*', '\1', first word)"}[database],
        "fasta": {"file": Path(fasta).name, "md5": md5sum(fasta), "bytes": Path(fasta).stat().st_size,
                  "entries": len(entries) + len(decoys), "decoy_entries_skipped": len(decoys)},
        "annotation_table": {"file": table_path.name, "md5": md5sum(tmp_table), "rows": table.height},
        "sources": sources,
        "counts": {
            "proteins": table.height,
            "contaminants": int(table.get_column("is_contaminant").sum()),
            "targets": targets.height,
            "targets_with_gene_symbol": int(targets.get_column("gene_symbol").is_not_null().sum()),
            "targets_with_entrez_id": int(targets.get_column("entrez_id").is_not_null().sum()),
            "entrez_id_source": dict(source_counts),
            "proteins_with_several_gene_ids": dict(multi_gene),
            "duplicate_headers_dropped": len(duplicates),
        },
        "canonical": canonical_info,
        "contaminant_rules": dict(rule_counts),
        "several_gene_ids_rule": ("the GeneID whose NCBI symbol equals the protein's symbol, "
                                  "then protein-coding, then the smallest number") if ginfo
                                 else "the smallest GeneID number",
        "duplicate_headers": duplicates,
    }
    with open(tmp_man, "w") as fh:
        json.dump(manifest, fh, indent=2)
        fh.write("\n")
    os.replace(tmp_table, table_path)  # both files change only when the whole build succeeded
    os.replace(tmp_man, man_path)
    log.info("bundle written: %s, %s", table_path, man_path)
    return manifest


_CONTROL = re.compile(r"[\t\r\n]+")


def write_bundle_table(df: pl.DataFrame, path: Path) -> None:
    """Tab separated; tabs and line breaks inside values become spaces."""
    def fmt(v):
        if v is None:
            return "NA"
        if v is True or v is False:
            return "TRUE" if v else "FALSE"
        return _CONTROL.sub(" ", str(v))
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join(df.columns) + "\n")
        for row in df.iter_rows():
            fh.write("\t".join(fmt(v) for v in row) + "\n")


def read_bundle_table(path: str | Path) -> pl.DataFrame:
    try:
        df = pl.read_csv(path, separator="\t", quote_char=None, infer_schema=False,
                         null_values=["NA"])
    except (OSError, pl.exceptions.PolarsError) as e:
        raise InputError(f"Cannot read the bundle table {path}: {e}") from e
    if "is_contaminant" not in df.columns or "protein_id" not in df.columns:
        raise InputError(f"Bundle table {path}: no protein_id or is_contaminant column")
    try:
        df = df.with_columns(pl.col(c).replace_strict({"TRUE": True, "FALSE": False}, return_dtype=pl.Boolean)
                             for c in BOOLEAN_COLUMNS if c in df.columns)
        ints = [c for c in INTEGER_COLUMNS if c in df.columns]
        return df.with_columns(pl.col(c).cast(pl.Int64) for c in ints)
    except pl.exceptions.PolarsError as e:
        raise InputError(f"Bundle table {path}: bad TRUE/FALSE or integer values: {e}") from e


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="plexquant.bundle", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--database", required=True, type=str.upper, choices=["REFSEQ", "UNIPROT", "GENCODE"])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--out", required=True, help="output prefix: <out>.annotation.tsv, <out>.manifest.json")
    ap.add_argument("--name", help="bundle name (default: the output prefix)")
    ap.add_argument("--refseq-gff", help="RefSeq (required): GFF3 of the annotation release (genomic.gff[.gz]); "
                    "genes and canonical proteins (RefSeq Select, MANE Select)")
    ap.add_argument("--gene-info", help="NCBI <Species>.gene_info[.gz]")
    ap.add_argument("--gencode-entrez", help="GENCODE: gencode.vNN.metadata.EntrezGene[.gz]")
    ap.add_argument("--gencode-gtf", help="GENCODE (required): gencode.vNN.annotation.gtf[.gz] of the FASTA's "
                    "release; canonical transcripts")
    ap.add_argument("--gencode-translations", help="GENCODE: gencode.vNN.pc_translations.fa[.gz]; needed when "
                    "the FASTA dropped canonical proteins as duplicate sequences (basicPCnr)")
    ap.add_argument("--gencode-canonical-tag", default="Ensembl_canonical", choices=list(GENCODE_CANONICAL_TAGS),
                    help="GTF tag of the canonical transcript (default Ensembl_canonical, one per gene; "
                         "MANE_Select is a stricter subset)")
    ap.add_argument("--mapping-tsv", help="any release: TSV with protein_id, gene_symbol, entrez_id "
                    "(RefSeq IDs with or without version); for RefSeq used after --refseq-gff")
    ap.add_argument("--contaminants", help="FASTA of the contaminants added to the database "
                    "(their first words are marked as contaminants)")
    ap.add_argument("--taxon-id", help="NCBI taxon ID of --organism (known: "
                    + ", ".join(f"{k} {v}" for k, v in TAXON.items()) + ")")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        m = build_bundle(args.fasta, args.database, args.organism, args.out, args.refseq_gff,
                         args.gene_info, args.gencode_entrez, args.name, args.mapping_tsv,
                         args.contaminants, args.taxon_id, args.gencode_gtf, args.gencode_translations,
                         args.gencode_canonical_tag)
    except InputError as e:
        log.error("%s", e)
        return 2
    print(json.dumps({**m["counts"], "canonical": m["canonical"]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
