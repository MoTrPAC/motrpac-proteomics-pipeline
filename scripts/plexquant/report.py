"""PIPELINE-REPORT-<prefix>.md: a short report of a plexquant run, for people.

Everything in it comes from the run record. The run manifest (JSON) holds the same facts in
full, with every input file and its MD5 checksum.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any

from .manifest import RunRecord, peak_memory_mb

STEP_LABELS = {
    "read": "read from the PHRP files (targets and decoys)",
    "ascore_join": "after the AScore site choice",
    "ptm_filter": "peptides that carry the PTM",
    "peptide_fdr": "after the peptide-level FDR filter",
    "protein_fdr": "after the protein-level FDR filter",
    "remove_decoys": "after removing the decoys",
    "id_rule": "after the protein ID rule of the database",
    "inference": "after the protein inference",
    "canonical": "after the canonical protein choice",
    "coverage": "with protein coverage",
    "sites": "with PTM sites",
}
FILTER_TEXT = {
    "absParentMassErrorPPM": "precursor mass error (ppm)",
    "msmsScore": "MS-GF+ peptide q-value score (-log10 PepQValue)",
    "peptides_per_1000aa": "peptides per 1000 amino acids",
}
WHAT_WAS_DONE = {
    ("PHRP", "MASIC"): "left out (no results)",
    ("PHRP",): "left out (no PSMs)",
    ("MASIC",): "PSMs used in the FDR and the inference, not quantified",
}


def _num(x: Any) -> str:
    if isinstance(x, float):
        return f"{x:.4g}"
    if isinstance(x, int):
        return f"{x:,}"
    return str(x)


def _name(path: Any) -> str:
    return Path(str(path)).name if path else ""


def _table(header: list[str], rows: list[list[Any]]) -> list[str]:
    def cell(x: Any) -> str:
        return _num(x).replace("|", "\\|")

    out = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    out += ["| " + " | ".join(cell(x) for x in r) + " |" for r in rows]
    return out


def _listing(items: list[str], none: str = "none") -> str:
    return ", ".join(f"`{x}`" for x in items) if items else none


def render(data: dict, prefix: str, manifest_name: str, stamp: str, run_seconds: float, peak_mb: float) -> str:
    par = data.get("parameters", {})
    lines = [f"# Pipeline report: {prefix}", ""]
    lines += [f"plexquant {data.get('version')} quantified this job. The run manifest `{manifest_name}` holds "
              "every input file with its MD5 checksum, all parameters and the numbers below.", ""]

    # ---- run
    fasta = (data.get("inputs", {}).get("fasta") or [{}])[0]
    bundle = data.get("bundle")
    prior = par.get("prior")
    if prior in (None, "no-prior"):
        prior_text = "none"
    elif "prior" in data:
        p = data["prior"]
        prior_text = f"`{_name(prior)}` ({_num(p['proteins'])} proteins, {_num(p['in_fasta'])} in the FASTA)"
    else:
        prior_text = f"`{_name(prior)}`, not used (see the warnings)"
    rows = [
        ["Job name (results prefix)", par.get("prefix") or ""],
        ["Time stamp of the output files", stamp],
        ["Assay", par.get("assay", "")],
        ["Protein database", f"{par.get('database', '')}, FASTA `{_name(fasta.get('path'))}`"
                             + (f" (MD5 {fasta['md5']})" if fasta.get("md5") else "")],
        ["Database bundle", f"`{bundle.get('name')}` (built {bundle.get('created_utc')})" if bundle
         else "none (--no-annotation)"],
        ["Species", par.get("species", "")],
        ["Prior (global ratio table)", prior_text],
        ["Unique peptides only (-u)", str(par.get("unique_only")).lower()],
        ["Refine the prior (-r)", str(par.get("refine_prior")).lower()],
        ["Protein names", data.get("protein_choice", "")],
        ["Image", data.get("image") or "not recorded"],
        ["Code revision", data.get("revision") or "not recorded"],
        ["Run time and peak memory", f"{run_seconds:.0f} s, {peak_mb / 1024:.1f} GB"],
    ]
    lines += ["## Run", ""] + _table(["Item", "Value"], rows) + [""]

    # ---- raw files
    ds = data.get("datasets", {})
    missing = ds.get("missing", [])
    lines += ["## Raw files", "",
              f"{_num(ds.get('fractions', 0))} raw files are listed in `fractions.txt`; "
              f"{_num(ds.get('with_results', 0))} have both PHRP and MASIC results.", ""]
    if missing:
        lines += _table(["Raw file", "Plex", "Missing results", "What plexquant did"],
                        [[f"`{m['dataset']}`", m["plex"], " and ".join(m["no_file"]),
                          WHAT_WAS_DONE[tuple(m["no_file"])]] for m in missing])
        lines += ["", "plexquant sees only the result files given to it. The reason a raw file has no results "
                  "lies in the earlier steps of the job: for example, the raw file was left out of the job, or "
                  "one of its steps produced no output.", ""]
    else:
        lines += ["Every raw file of `fractions.txt` has its results.", ""]
    lines += [f"Raw files with results but no PSM left after the filters: "
              f"{_listing(ds.get('no_psm_after_filters', []))}.", "",
              f"Raw files whose PSM scans were all removed by the MASIC interference filter: "
              f"{_listing(ds.get('no_scan_after_interference_filter', []))}.", ""]

    # ---- FDR filters
    lines += ["## FDR filters", ""]
    rows = []
    for level, f in data.get("filters", {}).items():
        cut = f.get("cutoffs", {})
        ops = {"absParentMassErrorPPM": "<"}
        text = "; ".join(f"{FILTER_TEXT.get(k, k)} {ops.get(k, '>')} {_num(v)}" for k, v in cut.items())
        fdr = f.get("fdr")
        rows.append([{"accession": "protein"}.get(level, level), text, f"{fdr:.4f}" if isinstance(fdr, float) else "",
                     _num(f.get("targets", "")), _num(f.get("decoys", "")), f.get("method", "")])
    lines += _table(["Level", "Kept when", "FDR", "Targets", "Decoys", "Method"], rows) + [""]

    # ---- PSMs at each step
    steps = [s for s in data.get("steps", []) if "psms" in s]
    lines += ["## PSMs at each step", ""]
    lines += _table(["Step", "PSMs", "Peptides", "Protein IDs"],
                    [[STEP_LABELS.get(s["step"], s["step"]), s["psms"], s["peptides"], s["accessions"]]
                     for s in steps]) + [""]

    # ---- tables
    out = data.get("outputs", {})
    tab = next((s for s in data.get("steps", []) if s["step"] == "tables"), {})
    cov = data.get("annotation_coverage", {})

    def share(name: str, key: str) -> str:
        c = cov.get(name, {})
        return f"{100 * c[key]:.1f}%" if c.get("proteins") else ""

    lines += ["## Tables", ""]
    lines += _table(["Table", "File", "Rows", "Samples", "Proteins with a gene symbol", "With an Entrez ID"],
                    [["RII", f"`{out.get('rii', {}).get('file', '')}`", out.get("rii", {}).get("rows", ""),
                      tab.get("rii_samples", ""), share("rii", "gene_symbol"), share("rii", "entrez_id")],
                     ["ratio", f"`{out.get('ratio', {}).get('file', '')}`", out.get("ratio", {}).get("rows", ""),
                      tab.get("ratio_samples", ""), share("ratio", "gene_symbol"), share("ratio", "entrez_id")]])
    lines += [""]

    # ---- warnings
    warnings = data.get("warnings", [])
    lines += ["## Warnings", ""]
    lines += [f"- {w}" for w in warnings] if warnings else ["None."]
    return "\n".join(lines) + "\n"


def write_report(record: RunRecord, path: str | Path, manifest_name: str, stamp: str) -> None:
    """Write the report to path (PIPELINE-REPORT-<prefix>.md)."""
    path = Path(path)
    prefix = path.name.removeprefix("PIPELINE-REPORT-").removesuffix(".md")
    text = render(record.data, prefix, manifest_name, stamp, time.time() - record.t0, peak_memory_mb())
    path.write_text(text)
