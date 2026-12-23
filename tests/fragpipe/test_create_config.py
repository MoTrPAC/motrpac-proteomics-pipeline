"""Tests of the checks and config building in scripts/create_config_fragpipe.py (no GCP access needed)."""
import json

import pytest

import create_config_fragpipe as cc

META = (
    "raw_file\tsample_id\tsample_type\tinjection_order\n"
    "RAW/a.raw\t90000000002\tSample\t1\n"
    "RAW/b.raw\tQCpool.1\tQC-PlateControl\t2\n"
    "RAW/c.raw\tBlank.1\tQC-Blank\t3\n"
)


def test_read_metadata_needs_columns():
    assert len(cc.read_metadata(META)) == 3
    with pytest.raises(SystemExit, match="lacks the column"):
        cc.read_metadata("raw_file\tsample_type\nRAW/a.raw\tSample\n")


def test_check_runs_accepts_matching_sets():
    rows = cc.read_metadata(META)
    cc.check_runs(rows, {"RAW/a.raw": 10, "RAW/b.raw": 10, "RAW/c.raw": 1})


@pytest.mark.parametrize("bucket, message", [
    ({"RAW/a.raw": 1, "RAW/b.raw": 1}, "1 listed but missing"),
    ({"RAW/a.raw": 1, "RAW/b.raw": 1, "RAW/c.raw": 1, "RAW/d.raw": 1}, "1 in RAW/ but not listed"),
])
def test_check_runs_rejects_differences(bucket, message):
    with pytest.raises(SystemExit, match=message):
        cc.check_runs(cc.read_metadata(META), bucket)


def test_check_runs_rejects_duplicates():
    dup_file = META + "RAW/a.raw\tX\tSample\t4\n"
    with pytest.raises(SystemExit, match="raw files listed more than once"):
        cc.check_runs(cc.read_metadata(dup_file), {"RAW/a.raw": 1})
    dup_id = META + "RAW/d.raw\tQCpool.1\tQC-PlateControl\t4\n"
    with pytest.raises(SystemExit, match="sample_id used more than once"):
        cc.check_runs(cc.read_metadata(dup_id), {})


def test_size_machine_scales_with_files_and_bytes():
    small = cc.size_machine(30, int(39.3e9))
    assert small == {"ncpu": 16, "ramGB": 64, "disk": 168}
    assert cc.size_machine(988, int(1.32e12))["ncpu"] == 64


def test_build_config_fills_template():
    template = json.loads(cc.TEMPLATE.read_text())
    cfg = cc.build_config(template, raw_files=["gs://b/x/RAW/a.raw"], metadata="gs://b/x/m_metadata_sample.txt",
                          sample_types=["Sample"], fasta="gs://f.fasta", bundle_manifest="gs://m.json",
                          bundle_table="gs://t.tsv", package="gs://p.zip", workflow_name="LFQ-MBR",
                          workflow_overrides="gs://o.overrides",
                          docker_repository="us-docker.pkg.dev/proj/repo/", results_prefix="pilot",
                          machine={"ncpu": 16, "ramGB": 64, "disk": 168})
    assert cfg["proteomics_fragpipe.raw_file"] == ["gs://b/x/RAW/a.raw"]
    assert cfg["proteomics_fragpipe.fragpipe_docker"].startswith("us-docker.pkg.dev/proj/repo/fragpipe-base:")
    assert cfg["proteomics_fragpipe.lfquant_docker"].startswith("us-docker.pkg.dev/proj/repo/lfquant:")
    assert not any("gcp-" in str(v) or "docker-repository" in str(v) for v in cfg.values())
    assert set(cfg) == set(template)


def test_build_config_without_overrides_drops_the_key():
    template = json.loads(cc.TEMPLATE.read_text())
    cfg = cc.build_config(template, raw_files=[], metadata="gs://m", sample_types=["Sample"], fasta="gs://f",
                          bundle_manifest="gs://m.json", bundle_table="gs://t.tsv", package="gs://p.zip",
                          workflow_name="LFQ-MBR", workflow_overrides=None, docker_repository="r",
                          results_prefix="p", machine={"ncpu": 16, "ramGB": 64, "disk": 100})
    assert "proteomics_fragpipe.fragpipe_workflow_overrides" not in cfg
