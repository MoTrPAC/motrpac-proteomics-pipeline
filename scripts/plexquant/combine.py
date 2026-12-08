"""Combine the study designs of two batches for a merge (replaces
scripts/combine_study_design.R, which needs PlexedPiper).

Usage:
    python -m plexquant.combine --design batch1_folder --label 1A \
        --design batch2_folder --label 1C -o combined_folder

What it does, exactly as combine_study_design.R:
1. bind the tables of the batches, in the order given;
2. make.unique() the combined ReporterAlias values and, separately, the combined
   MeasurementName values, leaving missing values and values that start with
   'ref' (any case) unchanged;
3. add _<label> to every non-missing ReporterAlias, MeasurementName and PlexID;
4. add _<label> to every name inside the Reference expressions.
"""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
import tempfile
from pathlib import Path

from .errors import InputError
from .study_design import combine_study_designs, read_study_design, write_text_table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="plexquant.combine", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design", action="append", required=True, help="study design folder")
    ap.add_argument("--label", action="append", required=True, help="batch label, e.g. 1A")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        tables = combine_study_designs(args.design, args.label)
        out = Path(args.output)
        if out.exists() and (not out.is_dir() or any(out.iterdir())):
            raise InputError(f"Output {out} exists and is not an empty folder")
        # Write to a temporary folder first: the combined design must pass the run checks.
        with tempfile.TemporaryDirectory() as tmp:
            for name, df in tables.items():
                write_text_table(df, Path(tmp) / f"{name}.txt")
            read_study_design(tmp)
            out.mkdir(parents=True, exist_ok=True)
            for name in tables:
                shutil.copyfile(Path(tmp) / f"{name}.txt", out / f"{name}.txt")
    except InputError as e:
        logging.error("STOP: %s", e)
        return 2
    logging.info("combined study design written to %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
