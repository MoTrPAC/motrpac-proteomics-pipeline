"""Command line: python -m lfquant --protein combined_protein.tsv --peptide combined_peptide.tsv ... --out DIR"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from . import __version__
from .bundle import load_bundle
from .report import tool_versions, workflow_settings, write_outputs
from .samples import load_samples
from .tables import peptide_table, protein_tables, sample_summary


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(prog="lfquant", description="MoTrPAC tables and report from FragPipe label-free results")
    p.add_argument("--protein", required=True, help="FragPipe combined_protein.tsv")
    p.add_argument("--peptide", required=True, help="FragPipe combined_peptide.tsv")
    p.add_argument("--experiments", required=True, help="experiments.tsv written by run_fragpipe.sh")
    p.add_argument("--metadata", required=True, help="the site's MoTrPAC metadata_sample.txt")
    p.add_argument("--fasta", required=True, help="the protein FASTA that was searched (without decoys)")
    p.add_argument("--bundle-manifest", required=True, help="database bundle manifest (JSON)")
    p.add_argument("--bundle-table", required=True, help="database bundle annotation table (TSV)")
    p.add_argument("--fragpipe-workflow", required=True, help="the workflow file FragPipe ran (fragpipe.workflow)")
    p.add_argument("--fragpipe-log", required=True, help="FragPipe's log (log_*.txt)")
    p.add_argument("--prefix", required=True, help="prefix of the output file names")
    p.add_argument("--out", required=True, help="output folder")
    p.add_argument("--version", action="version", version=f"lfquant {__version__}")
    return p.parse_args(argv)


def write_table(df: pd.DataFrame, path: Path) -> Path:
    df.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.5f")
    return path


def main(argv=None) -> int:
    a = parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    bundle = load_bundle(a.bundle_manifest, a.bundle_table, a.fasta)
    samples = load_samples(a.metadata, a.experiments)
    prot_in = pd.read_csv(a.protein, sep="\t", low_memory=False)
    pep_in = pd.read_csv(a.peptide, sep="\t", low_memory=False)

    prot_int, prot_lfq, prot_counts = protein_tables(prot_in, samples, bundle)
    pep, pep_counts = peptide_table(pep_in, samples, bundle)
    summary = sample_summary(samples, prot_int, pep, pep_counts)

    outputs = [
        write_table(prot_int, out / f"{a.prefix}-protein-intensity.txt"),
        write_table(prot_lfq, out / f"{a.prefix}-protein-maxlfq.txt"),
        write_table(pep, out / f"{a.prefix}-peptide-intensity.txt"),
        write_table(summary, out / f"{a.prefix}-samples.txt"),
    ]
    inputs = {"combined_protein": a.protein, "combined_peptide": a.peptide, "experiments": a.experiments,
              "metadata_sample": a.metadata, "fasta_sequence_db": a.fasta, "bundle_manifest": a.bundle_manifest,
              "bundle_table": a.bundle_table, "fragpipe_workflow": a.fragpipe_workflow}
    versions = tool_versions(Path(a.fragpipe_log).read_text(errors="replace"))
    settings = workflow_settings(Path(a.fragpipe_workflow).read_text(errors="replace"))
    man, rep = write_outputs(out, a.prefix, inputs, versions, settings, prot_counts, pep_counts, summary,
                             prot_int, outputs, samples, bundle)
    print(f"lfquant {__version__}: {len(samples)} samples, {prot_counts['quantified']['intensity']} protein groups, "
          f"{pep_counts['quantified']} peptides")
    for p in outputs + [man, rep]:
        print(f"  wrote {p}")
    return 0
