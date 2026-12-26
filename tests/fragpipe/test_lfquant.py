"""Tests of lfquant on small, made-up FragPipe tables."""
import hashlib
import json

import numpy as np
import pandas as pd
import pytest

from lfquant import cli
from lfquant.bundle import load_bundle
from lfquant.report import tool_versions, workflow_settings
from lfquant.samples import load_samples
from lfquant.tables import peptide_table, protein_tables

BUNDLE_ROWS = [
    # fasta_id, protein_id, gene_symbol, entrez_id, organism_name, is_contaminant
    ("sp|P02768|ALBU_HUMAN", "P02768", "ALB", "213", "Homo sapiens", "FALSE"),
    ("sp|P02768-2|ALBU_HUMAN", "P02768-2", "ALB", "213", "Homo sapiens", "FALSE"),
    ("sp|P01024|CO3_HUMAN", "P01024", "C3", "718", "Homo sapiens", "FALSE"),
    ("Contaminant_P00761", "Contaminant_P00761", "NA", "NA", "Sus scrofa", "TRUE"),
]


@pytest.fixture
def files(tmp_path):
    table = tmp_path / "bundle.annotation.tsv"
    pd.DataFrame(BUNDLE_ROWS, columns=["fasta_id", "protein_id", "gene_symbol", "entrez_id", "organism_name",
                                       "is_contaminant"]).to_csv(table, sep="\t", index=False)
    fasta = tmp_path / "x.fasta"
    fasta.write_text(">sp|P02768|ALBU_HUMAN\nMKWVTF\n")
    manifest = tmp_path / "bundle.manifest.json"
    manifest.write_text(json.dumps({"name": "test", "database": "UNIPROT", "organism_name": "Homo sapiens",
                                    "fasta": {"file": "x.fasta", "md5": hashlib.md5(fasta.read_bytes()).hexdigest()},
                                    "annotation_table": {"md5": hashlib.md5(table.read_bytes()).hexdigest()}}))
    meta = tmp_path / "metadata_sample.txt"
    meta.write_text("raw_file\tsample_id\tsample_type\tinjection_order\n"
                    "RAW/b.raw\t90000000001\tSample\t2\n"
                    "RAW/a.raw\tQCpool.1\tQC-PlateControl\t1\n"
                    "RAW/c.raw\tBlank.1\tQC-Blank\t3\n")
    exps = tmp_path / "experiments.tsv"
    exps.write_text("raw_file\tsample_id\tsample_type\texperiment\n"
                    "b.raw\t90000000001\tSample\t90000000001\n"
                    "a.raw\tQCpool.1\tQC-PlateControl\tQCpool_1\n")
    prot = tmp_path / "combined_protein.tsv"
    pd.DataFrame({
        "Protein": ["sp|P02768|ALBU_HUMAN", "sp|P01024|CO3_HUMAN", "Contaminant_P00761", "contam_sp|P00000|X",
                    "sp|Q99999|NEW_HUMAN"],
        "Protein Probability": [1.0, 0.99, 1.0, 1.0, 0.95],
        "Combined Total Peptides": [40, 30, 5, 2, 1],
        "90000000001 Intensity": [1024.0, 0.0, 50.0, 10.0, 8.0],
        "QCpool_1 Intensity": [2048.0, 256.0, 60.0, 20.0, 0.0],
        "90000000001 MaxLFQ Intensity": [1000.0, 0.0, 0.0, 0.0, 0.0],
        "QCpool_1 MaxLFQ Intensity": [2000.0, 250.0, 0.0, 0.0, 0.0],
        "Indistinguishable Proteins": ["sp|P02768-2|ALBU_HUMAN", None, None, None, None],
    }).to_csv(prot, sep="\t", index=False)
    pep = tmp_path / "combined_peptide.tsv"
    pd.DataFrame({
        "Peptide Sequence": ["LVNEVTEFAK", "AEFAEVSK", "IVQEPTK"],
        "Protein": ["sp|P02768|ALBU_HUMAN", "sp|P01024|CO3_HUMAN", "Contaminant_P00761"],
        "Mapped Proteins": ["sp|P02768-2|ALBU_HUMAN", None, None],
        "90000000001 Intensity": [512.0, 0.0, 5.0],
        "QCpool_1 Intensity": [256.0, 64.0, 5.0],
        "90000000001 Match Type": ["MBR", "MS/MS", "MS/MS"],  # AEFAEVSK: identified, intensity 0
        "QCpool_1 Match Type": ["MBR", "MS/MS", "MS/MS"],
    }).to_csv(pep, sep="\t", index=False)
    wf = tmp_path / "fragpipe.workflow"
    wf.write_text("# Workflow: LFQ-MBR\nionquant.normalization=0\nmsfragger.fragment_mass_tolerance=0.5\n"
                  "msfragger.table.var-mods=15.9949,M,true,3; 42.0106,[^,true,1; 79.96633,STY,false,3\n")
    log = tmp_path / "log.txt"
    log.write_text("Version info:\nFragPipe version 25.0\nMSFragger version 4.5\nIonQuant version 1.17.3\n")
    return dict(fasta=fasta, table=table, manifest=manifest, meta=meta, exps=exps, prot=prot, pep=pep, wf=wf, log=log,
                tmp=tmp_path)


def test_bundle_md5_is_checked(files):
    assert len(load_bundle(files["manifest"], files["table"], files["fasta"]).by_fasta_id) == 4
    files["table"].write_text(files["table"].read_text() + "extra\n")
    with pytest.raises(SystemExit, match="MD5 differs"):
        load_bundle(files["manifest"], files["table"], files["fasta"])


def test_bundle_of_another_fasta_is_rejected(files):
    files["fasta"].write_text(">other\nMK\n")
    with pytest.raises(SystemExit, match="not for the FASTA that was searched"):
        load_bundle(files["manifest"], files["table"], files["fasta"])


def test_samples_follow_injection_order(files):
    s = load_samples(files["meta"], files["exps"])
    assert [x["sample_id"] for x in s] == ["QCpool.1", "90000000001"]
    assert s[0]["experiment"] == "QCpool_1"


def test_protein_tables(files):
    bundle = load_bundle(files["manifest"], files["table"], files["fasta"])
    samples = load_samples(files["meta"], files["exps"])
    prot = pd.read_csv(files["prot"], sep="\t")
    inten, lfq, counts = protein_tables(prot, samples, bundle)
    assert counts["contaminants"] == 2 and counts["decoys"] == 0 and counts["not_in_bundle"] == 1
    assert list(inten.columns[-2:]) == ["QCpool.1", "90000000001"]
    alb = inten.set_index("protein_id").loc["P02768"]
    assert alb["gene_symbol"] == "ALB" and alb["indistinguishable_protein_ids"] == "P02768-2"
    assert alb["90000000001"] == pytest.approx(10.0) and alb["QCpool.1"] == pytest.approx(11.0)
    assert np.isnan(inten.set_index("protein_id").loc["P01024", "90000000001"])
    assert "sp|Q99999|NEW_HUMAN" in set(inten["protein_id"])  # not in the bundle: FragPipe's ID is kept
    assert len(lfq) == 2  # only proteins with a MaxLFQ value in some sample


def test_peptide_table(files):
    bundle = load_bundle(files["manifest"], files["table"], files["fasta"])
    samples = load_samples(files["meta"], files["exps"])
    pep, counts = peptide_table(pd.read_csv(files["pep"], sep="\t"), samples, bundle)
    assert counts["contaminants"] == 1 and len(pep) == 2
    row = pep.set_index("peptide_sequence").loc["LVNEVTEFAK"]
    assert row["unique_to_protein"] == "FALSE" and row["other_protein_ids"] == "P02768-2"
    assert counts["match_types"]["QCpool.1"].tolist() == ["MBR", "MS/MS"]


def test_versions_and_settings(files):
    assert tool_versions(files["log"].read_text()) == {"FragPipe": "25.0", "MSFragger": "4.5", "IonQuant": "1.17.3"}
    s = workflow_settings(files["wf"].read_text())
    assert s["ionquant.normalization"] == "0"
    assert s["msfragger.table.var-mods"] == "15.9949,M,true,3; 42.0106,[^,true,1"


def test_cli_writes_all_outputs(files):
    out = files["tmp"] / "out"
    rc = cli.main(["--protein", str(files["prot"]), "--peptide", str(files["pep"]), "--experiments",
                   str(files["exps"]), "--metadata", str(files["meta"]), "--fasta", str(files["fasta"]),
                   "--bundle-manifest", str(files["manifest"]),
                   "--bundle-table", str(files["table"]), "--fragpipe-workflow", str(files["wf"]),
                   "--fragpipe-log", str(files["log"]), "--prefix", "t", "--out", str(out)])
    assert rc == 0
    names = sorted(p.name for p in out.iterdir())
    assert names == ["PIPELINE-REPORT-t.md", "t-peptide-intensity.txt", "t-protein-intensity.txt",
                     "t-protein-maxlfq.txt", "t-run_manifest.json", "t-samples.txt"]
    man = json.loads((out / "t-run_manifest.json").read_text())
    assert man["counts"]["samples"] == 2 and man["fragpipe_settings"]["ionquant.normalization"] == "0"
    samples = pd.read_csv(out / "t-samples.txt", sep="\t")
    assert samples["peptides_by_mbr_pct"].tolist() == [50.0, 100.0]
