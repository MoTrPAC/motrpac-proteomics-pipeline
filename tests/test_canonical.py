"""Canonical proteins in the database bundle (2026-12-05): where each database gives them,
the stops when the source is missing, and the choice after inference."""

import gzip
import json

import polars as pl
import pytest

from plexquant.bundle import build_bundle, read_bundle_table
from plexquant.errors import InputError
from plexquant.inference import choose_canonical


def _rows(prefix):
    return {r["protein_id"]: r for r in read_bundle_table(str(prefix) + ".annotation.tsv").to_dicts()}


def test_uniprot_canonical_is_the_accession_without_isoform_suffix(tmp_path):
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAAK\n"
                     ">sp|P12345-2|FOO_HUMAN Isoform 2 of Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAK\n"
                     ">tr|A0A024R161|A0A024R161_HUMAN Protein Bar OS=Homo sapiens OX=9606 GN=BAR PE=4 SV=1\nMKKR\n"
                     ">sp|P00761|TRYP_PIG Trypsin OS=Sus scrofa OX=9823 GN=PRSS1 PE=1 SV=1\nMRRR\n")
    man = build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"))
    rows = _rows(tmp_path / "b")
    # with Swiss-Prot entries in the FASTA, a TrEMBL entry is not canonical (review round 6)
    assert {k: v["canonical"] for k, v in rows.items()} == {
        "P12345": True, "P12345-2": False, "A0A024R161": False, "P00761": False}
    assert man["bundle_format"] == 2 and man["canonical"]["proteins"] == 1
    tr = tmp_path / "tr.fasta"  # a TrEMBL-only FASTA: its entries are canonical
    tr.write_text(">tr|A0A024R161|A0A024R161_HUMAN Protein Bar OS=Homo sapiens OX=9606 GN=BAR PE=4 SV=1\nMKKR\n")
    build_bundle(str(tr), "UNIPROT", "Homo sapiens", str(tmp_path / "t"))
    assert _rows(tmp_path / "t")["A0A024R161"]["canonical"] is True


def _gff(path, prots):
    """prots: (protein, gene, GeneID, tag or None)."""
    lines = ["##gff-version 3"]
    for i, (prot, gene, gid, tag) in enumerate(prots):
        rna = f"rna-NM_{i}"
        lines.append(f"c\tRefSeq\tmRNA\t1\t9\t.\t+\t.\tID={rna};gene={gene};Dbxref=GeneID:{gid}"
                     + (f";tag={tag}" if tag else ""))
        lines.append(f"c\tRefSeq\tCDS\t1\t9\t.\t+\t0\tParent={rna};protein_id={prot};gene={gene};Dbxref=GeneID:{gid}")
    path.write_text("\n".join(lines) + "\n")


def _refseq_fasta(path, ids):
    path.write_text("".join(f">{p} protein [Homo sapiens]\nMAAAK{'R' * i}\n" for i, p in enumerate(ids)))


def test_refseq_canonical_from_refseq_select_and_mane_select(tmp_path):
    fasta = tmp_path / "r.fasta"
    _refseq_fasta(fasta, ["NP_000001.1", "XP_000002.1", "NP_000003.2", "NP_000004.1"])
    gff = tmp_path / "g.gff"
    _gff(gff, [("NP_000001.1", "A", "1", "RefSeq Select"), ("XP_000002.1", "A", "1", None),
               ("NP_000003.2", "B", "2", "MANE Select,RefSeq Select"), ("NP_000004.1", "C", "3", None),
               ("NP_000003.1", "B", "2", None)])
    man = build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), refseq_gff=str(gff))
    assert {k: v["canonical"] for k, v in _rows(tmp_path / "b").items()} == {
        "NP_000001.1": True, "XP_000002.1": False, "NP_000003.2": True, "NP_000004.1": False}
    c = man["canonical"]
    assert (c["genes"], c["genes_with_canonical"], c["mrnas_tagged"]) == (3, 2, 2)


def test_refseq_without_canonical_source_stops(tmp_path):
    fasta = tmp_path / "r.fasta"
    _refseq_fasta(fasta, ["NP_000001.1", "NP_000002.1", "NP_000003.1"])
    m = tmp_path / "m.tsv"
    m.write_text("protein_id\tgene_symbol\tentrez_id\nNP_000001.1\tA\t1\n")
    with pytest.raises(InputError, match="need --refseq-gff"):
        build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), mapping_tsv=str(m))
    gff = tmp_path / "g.gff"
    _gff(gff, [("NP_000001.1", "A", "1", None)])
    with pytest.raises(InputError, match="no mRNA tagged"):  # a release before the tag
        build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), refseq_gff=str(gff))
    _gff(gff, [("NP_000001.1", "A", "1", "RefSeq Select"), ("NP_000002.1", "B", "2", None),
               ("NP_000003.1", "C", "3", None)])
    with pytest.raises(InputError, match="is it the annotation of the FASTA's release"):  # 1 gene of 3
        build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), refseq_gff=str(gff))
    assert not (tmp_path / "b.annotation.tsv").exists()


def _gencode(tmp_path):
    """Gene A: canonical ENST1 in the FASTA. Gene B: canonical ENST3 (ENSP3) was dropped as a
    duplicate of ENSP4 (same sequence); ENSP5 is another isoform of B."""
    def h(p, t, g, name, gene, seq):
        return f">ENSP{p}.1|ENST{t}.1|ENSG{g}.1|OTTHUMG{g}|OTTHUMT{t}|{name}|{gene}|{len(seq)}\n{seq}\n"
    fasta = tmp_path / "gc.fasta"
    fasta.write_text(h(1, 1, 1, "A-201", "A", "MAAAK") + h(2, 2, 1, "A-202", "A", "MAAK")
                     + h(4, 4, 2, "B-202", "B", "MKKKR") + h(5, 5, 2, "B-203", "B", "MKR")
                     + ">sp|P00761|TRYP_PIG contaminant\nMRRR\n")
    gtf = tmp_path / "g.gtf.gz"
    with gzip.open(gtf, "wt") as fh:
        for t, g, tags in ((1, 1, ["basic", "Ensembl_canonical", "MANE_Select"]), (2, 1, ["basic"]),
                           (3, 2, ["basic", "Ensembl_canonical"]), (4, 2, ["basic"]), (5, 2, ["basic"])):
            attrs = f'gene_id "ENSG{g}.1"; transcript_id "ENST{t}.1"; ' + "".join(f'tag "{x}"; ' for x in tags)
            fh.write(f"chr1\tHAVANA\ttranscript\t1\t9\t.\t+\t.\t{attrs}\n")
            fh.write(f"chr1\tHAVANA\texon\t1\t9\t.\t+\t.\t{attrs}\n")
    tr = tmp_path / "tr.fa"
    tr.write_text(h(1, 1, 1, "A-201", "A", "MAAAK") + h(3, 3, 2, "B-201", "B", "MKKKR")
                  + h(4, 4, 2, "B-202", "B", "MKKKR"))
    return fasta, gtf, tr


def test_gencode_canonical_by_transcript_and_by_sequence(tmp_path):
    fasta, gtf, tr = _gencode(tmp_path)
    man = build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"), gencode_gtf=str(gtf),
                       gencode_translations=str(tr))
    can = {k: v["canonical"] for k, v in _rows(tmp_path / "b").items()}
    assert can == {"ENSP1.1": True, "ENSP2.1": False, "ENSP4.1": True, "ENSP5.1": False, "sp|P00761|TRYP_PIG": False}
    c = man["canonical"]
    assert (c["found_by_sequence"], c["genes_with_canonical"], c["tag"]) == (1, 2, "Ensembl_canonical")
    assert {s["role"] for s in man["sources"]} >= {"gencode_gtf", "gencode_translations"}
    # MANE_Select instead: gene B has none
    build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "m"), gencode_gtf=str(gtf),
                 gencode_translations=str(tr), gencode_canonical_tag="MANE_Select")
    assert [k for k, v in _rows(tmp_path / "m").items() if v["canonical"]] == ["ENSP1.1"]


def test_gencode_missing_sources_stop(tmp_path):
    fasta, gtf, tr = _gencode(tmp_path)
    with pytest.raises(InputError, match="need --gencode-gtf"):
        build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"))
    with pytest.raises(InputError, match="give --gencode-translations"):  # ENSP3 is not in the FASTA
        build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"), gencode_gtf=str(gtf))
    other = tmp_path / "other.gtf"  # another release: no transcript ID matches
    other.write_text('chr1\tHAVANA\ttranscript\t1\t9\t.\t+\t.\tgene_id "ENSG9.1"; transcript_id "ENST9.1"; '
                     'tag "Ensembl_canonical";\n')
    with pytest.raises(InputError, match="not the annotation of the FASTA's release"):
        build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"), gencode_gtf=str(other))
    with pytest.raises(InputError, match="holds only 0 of the 1"):  # the search FASTA given as translations
        build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"), gencode_gtf=str(gtf),
                     gencode_translations=str(fasta))


def test_choose_canonical_rules():
    psms = pl.DataFrame({"accession": ["B", "B", "X", "M", "Q"], "peptide": ["p1", "p2", "p3", "p4", "p5"]},
                        schema={"accession": pl.Categorical, "peptide": pl.String})
    non = pl.DataFrame({"accession": ["A", "B", "C", "X", "Y", "M", "N", "O", "Q"],
                        "noninferableProteins": ["A,B,C", "A,B,C", "A,B,C", "X,Y", "X,Y", "M,N,O", "M,N,O",
                                                 "M,N,O", "Q"]})
    # A,B,C: B chosen (prior), C canonical -> C; X,Y: none canonical -> X stays;
    # M,N,O: N and O canonical -> N (first canonical); Q: alone
    out, info = choose_canonical(psms, non, {"C", "N", "O", "Q"})
    assert out.get_column("accession").cast(pl.String).to_list() == ["C", "C", "X", "N", "Q"]
    assert info == {"groups_of_2_or_more": 3, "renamed": 2, "groups_with_contaminant": 0,
                    "renamed_to_contaminant": 0, "groups_without_canonical": 1, "groups_with_several_canonical": 1,
                    "kept_for_the_prior": 0, "host_kept_for_the_prior": 0, "groups_with_several_chosen": 0,
                    "kept_sites_differ": 0}
    assert out.schema["accession"] == pl.Categorical
    # a chosen protein that is canonical keeps its name, even if another member is canonical too
    out, info = choose_canonical(psms.filter(pl.col("accession") == "M"), non, {"M", "N"})
    assert out.get_column("accession").cast(pl.String).to_list() == ["M"] and info["renamed"] == 0


def test_load_bundle_needs_canonical_column(tmp_path):
    from plexquant.annotate import load_bundle
    from plexquant.manifest import md5sum
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAAK\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"))
    man, tab = tmp_path / "b.manifest.json", tmp_path / "b.annotation.tsv"
    load_bundle(str(man), str(tab), md5sum(fasta), "UNIPROT", "Homo sapiens")
    t = tab.read_text().splitlines()
    i = t[0].split("\t").index("canonical")
    tab.write_text("\n".join("\t".join(x for k, x in enumerate(r.split("\t")) if k != i) for r in t) + "\n")
    m = json.loads(man.read_text())
    m["annotation_table"]["md5"] = md5sum(tab)
    man.write_text(json.dumps(m))
    with pytest.raises(InputError, match="missing column"):
        load_bundle(str(man), str(tab), md5sum(fasta), "UNIPROT", "Homo sapiens")


def test_group_with_a_contaminant_is_named_after_it():
    """The contamination takes priority over the canonical member (decision of 2026-12-06): a group
    with a contaminant is named after it, the first in alphabetical order when there are several; a
    contaminant already chosen stays; a PTM rename that would regroup the sites is not made.
    With a prior (decision of 2026-12-07): a protein chosen through it stays when no contaminant of
    the group is in the prior (rat Tpm2 alone in the global table, bovine Tpm2 in the PTM group);
    when a contaminant is in the prior, the group is named after that one."""
    psms = pl.DataFrame({"accession": ["NP_1", "Contaminant_K1"], "peptide": ["p1", "p2"]},
                        schema={"accession": pl.Categorical, "peptide": pl.String})
    non = pl.DataFrame({"accession": ["NP_1", "NP_2", "Contaminant_C", "Contaminant_B", "Contaminant_K1", "NP_9"],
                        "noninferableProteins": ["Contaminant_B,Contaminant_C,NP_1,NP_2"] * 4
                        + ["Contaminant_K1,NP_9"] * 2})
    conts = {"Contaminant_B", "Contaminant_C", "Contaminant_K1"}
    names = lambda out: out.get_column("accession").cast(pl.String).to_list()
    out, info = choose_canonical(psms, non, {"NP_2", "NP_9"}, conts)
    assert names(out) == ["Contaminant_B", "Contaminant_K1"]
    assert (info["groups_with_contaminant"], info["renamed_to_contaminant"], info["renamed"]) == (2, 1, 1)
    assert out.schema["accession"] == pl.Categorical
    out, info = choose_canonical(psms, non, {"NP_2", "NP_9"}, conts, prior={"NP_1", "NP_2"})
    assert names(out) == ["NP_1", "Contaminant_K1"]
    assert (info["host_kept_for_the_prior"], info["renamed"]) == (1, 0)
    out, info = choose_canonical(psms, non, {"NP_2", "NP_9"}, conts, prior={"NP_1", "Contaminant_C"})
    assert names(out) == ["Contaminant_C", "Contaminant_K1"] and info["host_kept_for_the_prior"] == 0
    out, info = choose_canonical(psms, non, {"NP_2"}, conts, site_check=lambda old, new: False)
    assert names(out) == ["NP_1", "Contaminant_K1"]
    assert (info["kept_sites_differ"], info["renamed"]) == (1, 0)


def test_prior_protein_keeps_its_name_and_several_chosen_are_left_alone():
    """Round-6 review (Gemini B, findings 1 and 2)."""
    non = pl.DataFrame({"accession": ["A", "B", "C"], "noninferableProteins": ["A,B,C"] * 3})
    one = pl.DataFrame({"accession": ["B"], "peptide": ["p1"]}, schema={"accession": pl.Categorical, "peptide": pl.String})
    # B chosen through the prior; the canonical C is not in the prior: B stays (it matches the global table)
    out, info = choose_canonical(one, non, {"C"}, prior={"B"})
    assert out["accession"].cast(pl.String).to_list() == ["B"] and info["kept_for_the_prior"] == 1
    # the canonical C is in the prior too: C
    out, _ = choose_canonical(one, non, {"C"}, prior={"B", "C"})
    assert out["accession"].cast(pl.String).to_list() == ["C"]
    # -r false: A and B both chosen in one group: no renaming, no crash
    two = pl.DataFrame({"accession": ["A", "B"], "peptide": ["p1", "p1"]},
                       schema={"accession": pl.Categorical, "peptide": pl.String})
    out, info = choose_canonical(two, non, {"B"}, prior={"A", "B"})
    assert out["accession"].cast(pl.String).to_list() == ["A", "B"] and info["groups_with_several_chosen"] == 2


def test_bundle_with_only_contaminants_canonical_stops(tmp_path):
    from plexquant.annotate import load_bundle
    from plexquant.manifest import md5sum
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAAK\n"
                     ">sp|P00761|TRYP_PIG Trypsin OS=Sus scrofa OX=9823 GN=PRSS1 PE=1 SV=1\nMRRR\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"))
    man, tab = tmp_path / "b.manifest.json", tmp_path / "b.annotation.tsv"
    df = read_bundle_table(tab).with_columns(pl.col("is_contaminant").alias("canonical"))  # only the pig trypsin
    from plexquant.bundle import write_bundle_table
    write_bundle_table(df, tab)
    m = json.loads(man.read_text())
    m["annotation_table"]["md5"] = md5sum(tab)
    man.write_text(json.dumps(m))
    with pytest.raises(InputError, match="no non-contaminant protein is marked canonical"):
        load_bundle(str(man), str(tab), md5sum(fasta), "UNIPROT", "Homo sapiens")


def test_gencode_noncoding_canonical_transcript_is_not_asked_for(tmp_path):
    """With CDS rows in the GTF, a non-coding canonical transcript (no protein) does not count:
    a FASTA with every protein needs no translations file (review round 6, Gemini A5)."""
    fasta = tmp_path / "gc.fasta"
    fasta.write_text(">ENSP1.1|ENST1.1|ENSG1.1|OTTHUMG1|OTTHUMT1|A-201|A|5\nMAAAK\n"
                     ">ENSP2.1|ENST2.1|ENSG2.1|OTTHUMG2|OTTHUMT2|B-201|B|5\nMKKKR\n")
    gtf = tmp_path / "g.gtf"
    rows = []
    for t, g, tags, cds in ((1, 1, ["Ensembl_canonical"], True), (2, 2, [], True), (3, 2, ["Ensembl_canonical"], False)):
        attrs = f'gene_id "ENSG{g}.1"; transcript_id "ENST{t}.1"; ' + "".join(f'tag "{x}"; ' for x in tags)
        rows.append(f"chr1\tHAVANA\ttranscript\t1\t9\t.\t+\t.\t{attrs}")
        if cds:
            rows.append(f"chr1\tHAVANA\tCDS\t1\t9\t.\t+\t0\t{attrs}")
    gtf.write_text("\n".join(rows) + "\n")
    man = build_bundle(str(fasta), "GENCODE", "Homo sapiens", str(tmp_path / "b"), gencode_gtf=str(gtf))
    assert [k for k, v in _rows(tmp_path / "b").items() if v["canonical"]] == ["ENSP1.1"]
    assert man["canonical"]["canonical_transcripts_of_fasta_genes_not_found"] == 0


def test_failed_build_leaves_the_old_bundle(tmp_path):
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAAK\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"))
    before = (tmp_path / "b.annotation.tsv").read_bytes(), (tmp_path / "b.manifest.json").read_bytes()
    with pytest.raises(InputError):
        build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"), gene_info=str(tmp_path / "missing"))
    assert ((tmp_path / "b.annotation.tsv").read_bytes(), (tmp_path / "b.manifest.json").read_bytes()) == before
