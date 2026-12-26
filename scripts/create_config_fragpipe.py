#!/usr/bin/env python3
"""Write the Caper/Cromwell config (JSON) for wdl/proteomics_fragpipe.wdl from a submission folder in GCS.

A MoTrPAC label-free submission folder (one batch) looks like

    gs://<bucket>/<PHASE>/<TISSUE>/PROT_<ASSAY>/<BATCH>/
        RAW/<run>.raw ...
        MOTRPAC_<PHASE>_<TISSUE>_<ASSAY>_<SITE>_<DATE>_metadata_sample.txt

metadata_sample.txt has one row per raw file, with at least the columns raw_file (RAW/<run>.raw), sample_id
and sample_type (Sample, QC-PlateControl, QC-ExternalStandard, QC-Blank, ...). This script

  1. checks that the raw files listed in metadata_sample.txt and the raw files in RAW/ are the same;
  2. keeps the runs whose sample_type is in --sample-types (default: Sample and, if the
     batch has them, QC-PlateControl);
  3. fills inputs/templates/fragpipe/config-fragpipe-lfq.json with those raw files, the metadata file, the
     FASTA, the database bundle, the licensed FragPipe package, the FragPipe workflow name and the
     overrides file, and sizes the machine from the number and total size of the raw files.

The workflow reads metadata_sample.txt itself, so no extra sample sheet is written.
Usage: python scripts/create_config_fragpipe.py --help   (needs google-cloud-storage and GCP credentials)
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import sys
from pathlib import Path

REQUIRED_COLUMNS = ("raw_file", "sample_id", "sample_type")
DEFAULT_SAMPLE_TYPES = ("Sample", "QC-PlateControl")
TEMPLATE = Path(__file__).resolve().parent.parent / "inputs" / "templates" / "fragpipe" / "config-fragpipe-lfq.json"
WF = "proteomics_fragpipe"


def split_gs(url: str) -> tuple[str, str]:
    if not url.startswith("gs://"):
        raise SystemExit(f"not a gs:// path: {url}")
    bucket, _, path = url[5:].partition("/")
    return bucket, path.strip("/")


def read_metadata(text: str) -> list[dict]:
    rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
    if not rows:
        raise SystemExit("metadata_sample.txt has no rows")
    missing = [c for c in REQUIRED_COLUMNS if c not in rows[0]]
    if missing:
        raise SystemExit(f"metadata_sample.txt lacks the column(s) {missing}")
    return rows


def check_runs(rows: list[dict], raw_in_bucket: dict[str, int]) -> None:
    """The raw files in the metadata and in RAW/ must be the same set (names relative to the batch folder)."""
    listed = [r["raw_file"] for r in rows]
    dup = sorted({x for x in listed if listed.count(x) > 1})
    if dup:
        raise SystemExit(f"raw files listed more than once in metadata_sample.txt: {dup[:5]}")
    ids = [r["sample_id"] for r in rows]
    dup_ids = sorted({x for x in ids if ids.count(x) > 1})
    if dup_ids:
        raise SystemExit(f"sample_id used more than once in metadata_sample.txt: {dup_ids[:5]}")
    not_in_bucket = sorted(set(listed) - set(raw_in_bucket))
    not_listed = sorted(set(raw_in_bucket) - set(listed))
    if not_in_bucket or not_listed:
        raise SystemExit(f"metadata and RAW/ differ: {len(not_in_bucket)} listed but missing {not_in_bucket[:3]}, "
                         f"{len(not_listed)} in RAW/ but not listed {not_listed[:3]}")


def select_types(requested: str | None, present: set[str]) -> list[str]:
    """The sample types to process: those requested (all must be in the batch), or the default ones it has."""
    if requested is None:
        types = [t for t in DEFAULT_SAMPLE_TYPES if t in present]
    else:
        types = [t.strip() for t in requested.split(",") if t.strip()]
        unknown = sorted(set(types) - present)
        if unknown:
            raise SystemExit(f"--sample-types not present in metadata_sample.txt: {unknown}")
    if not types:
        raise SystemExit(f"no runs to process; sample types in metadata_sample.txt: {sorted(present)}")
    return types


def size_machine(n_files: int, total_bytes: int) -> dict:
    """CPU, memory and disk for the FragPipe task. The disk holds the raw files plus FragPipe's work files
    (search results and quantification indexes, assumed at most twice the raw size) and the package."""
    cpu = 16 if n_files <= 40 else 32 if n_files <= 200 else 64
    return {"ncpu": cpu, "ramGB": cpu * 4, "disk": int(math.ceil(3 * total_bytes / 1e9)) + 50}


def build_config(template: dict, *, raw_files: list[str], metadata: str, sample_types: list[str], fasta: str,
                 bundle_manifest: str, bundle_table: str, package: str, workflow_name: str,
                 workflow_overrides: str, docker_repository: str,
                 results_prefix: str, machine: dict) -> dict:
    cfg = {}
    for key, value in template.items():
        if isinstance(value, str) and "docker-repository" in value:
            value = value.replace("docker-repository", docker_repository.rstrip("/"))
        cfg[key] = value
    cfg.update({
        f"{WF}.raw_file": raw_files,
        f"{WF}.metadata_sample": metadata,
        f"{WF}.sample_types": ",".join(sample_types),
        f"{WF}.fasta_sequence_db": fasta,
        f"{WF}.db_bundle_manifest": bundle_manifest,
        f"{WF}.db_bundle_table": bundle_table,
        f"{WF}.fragpipe_package": package,
        f"{WF}.fragpipe_workflow_name": workflow_name,
        f"{WF}.fragpipe_workflow_overrides": workflow_overrides,
        f"{WF}.results_prefix": results_prefix,
        f"{WF}.fragpipe_ncpu": machine["ncpu"],
        f"{WF}.fragpipe_ramGB": machine["ramGB"],
        f"{WF}.fragpipe_disk": machine["disk"],
    })
    return cfg


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--raw-folder", required=True,
                   help="gs:// path of the batch folder that holds RAW/ and *metadata_sample.txt")
    p.add_argument("--fasta", required=True, help="gs:// path of the protein FASTA (targets and contaminants)")
    p.add_argument("--bundle-manifest", required=True, help="gs:// path of the database bundle manifest (JSON)")
    p.add_argument("--bundle-table", required=True, help="gs:// path of the database bundle annotation table (TSV)")
    p.add_argument("--fragpipe-package", required=True,
                   help="gs:// path of your licensed FragPipe Linux zip (FragPipe 25.0 or later)")
    p.add_argument("--workflow-name", default="LFQ-MBR",
                   help="built-in FragPipe workflow to run (default: %(default)s)")
    p.add_argument("--workflow-overrides", required=True,
                   help="gs:// path of a file of key=value FragPipe settings that replace the workflow's, e.g. "
                        "parameters/fragpipe/lfq-mbr_iontrap-ms2.overrides for ion-trap MS2 data")
    p.add_argument("--docker-repository", required=True,
                   help="registry with the pipeline images, e.g. us-docker.pkg.dev/your-project/your-repo")
    p.add_argument("--results-prefix", required=True, help="prefix of the result file names")
    p.add_argument("--sample-types", default=None,
                   help="comma-separated sample_type values to process (default: Sample and, if the batch has "
                        "them, QC-PlateControl)")
    p.add_argument("--gcp-project", default=None, help="GCP project for the storage client (default: from credentials)")
    p.add_argument("-o", "--output", required=True, help="local path of the JSON config to write")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    from google.cloud import storage  # imported here so the helpers above can be tested without it

    client = storage.Client(project=args.gcp_project)
    bucket, folder = split_gs(args.raw_folder)
    blobs = list(client.list_blobs(bucket, prefix=folder + "/"))
    metas = [b for b in blobs if b.name.rsplit("/", 1)[0] == folder and b.name.endswith("metadata_sample.txt")]
    if len(metas) != 1:
        raise SystemExit(f"{args.raw_folder} must hold one *metadata_sample.txt, found {len(metas)}")
    raw = {b.name[len(folder) + 1:]: b.size for b in blobs
           if b.name.startswith(folder + "/RAW/") and b.name.lower().endswith(".raw")}
    rows = read_metadata(metas[0].download_as_text())
    check_runs(rows, raw)

    types = select_types(args.sample_types, {r["sample_type"] for r in rows})
    keep = [r for r in rows if r["sample_type"] in types]
    raw_files = [f"gs://{bucket}/{folder}/{r['raw_file']}" for r in keep]
    total = sum(raw[r["raw_file"]] for r in keep)
    machine = size_machine(len(keep), total)

    template = json.loads(TEMPLATE.read_text())
    cfg = build_config(template, raw_files=raw_files, metadata=f"gs://{bucket}/{metas[0].name}", sample_types=types,
                       fasta=args.fasta, bundle_manifest=args.bundle_manifest, bundle_table=args.bundle_table,
                       package=args.fragpipe_package, workflow_name=args.workflow_name,
                       workflow_overrides=args.workflow_overrides,
                       docker_repository=args.docker_repository, results_prefix=args.results_prefix,
                       machine=machine)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(json.dumps(cfg, indent=4) + "\n")

    counts = {t: sum(1 for r in rows if r["sample_type"] == t) for t in sorted({r["sample_type"] for r in rows})}
    print(f"metadata: {metas[0].name}")
    print(f"runs in the batch by sample_type: {counts}")
    print(f"kept {len(keep)} runs ({', '.join(types)}), {total / 1e9:.1f} GB of raw files")
    print(f"FragPipe machine: {machine['ncpu']} CPUs, {machine['ramGB']} GB memory, {machine['disk']} GB disk")
    print(f"config written: {args.output}")


if __name__ == "__main__":
    sys.exit(main())
