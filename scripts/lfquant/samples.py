"""The samples of a run: the site's metadata_sample.txt joined with the experiment names FragPipe used.

experiments.tsv (written by run_fragpipe.sh) has the columns raw_file and experiment, one row per run given to
FragPipe. The sample order of the output tables is the injection order when metadata_sample.txt has it, otherwise
the order of experiments.tsv.
"""

from __future__ import annotations

import csv


def read_tsv(path) -> list[dict]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_samples(metadata_path, experiments_path) -> list[dict]:
    meta = {r["raw_file"].rsplit("/", 1)[-1]: r for r in read_tsv(metadata_path)}
    out = []
    for e in read_tsv(experiments_path):
        out.append({**meta[e["raw_file"]], **e})
    if all(str(r.get("injection_order", "")).strip().isdigit() for r in out):
        out.sort(key=lambda r: int(r["injection_order"]))
    return out
