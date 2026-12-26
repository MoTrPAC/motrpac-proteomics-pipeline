"""Run manifest (JSON) and pipeline report (Markdown) for an lfquant run."""

from __future__ import annotations

import datetime
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .bundle import md5

# FragPipe settings shown in the report and kept in the manifest
SETTINGS = [
    "msfragger.precursor_mass_lower", "msfragger.precursor_mass_upper", "msfragger.precursor_mass_units",
    "msfragger.fragment_mass_tolerance", "msfragger.fragment_mass_units", "msfragger.deisotope",
    "msfragger.calibrate_mass", "msfragger.search_enzyme_name_1", "msfragger.allowed_missed_cleavage_1",
    "msfragger.digest_min_length", "msfragger.digest_max_length", "msfragger.table.var-mods",
    "msbooster.run-msbooster", "percolator.run-percolator", "phi-report.filter-method",
    "ionquant.mbr", "ionquant.mbrtoprun", "ionquant.ionfdr", "ionquant.maxlfq", "ionquant.normalization",
    "ionquant.requantify", "database.decoy-tag",
]


def tool_versions(log_text: str) -> dict:
    """Versions from the "Version info" block at the top of FragPipe's log ("<Tool> version <x>")."""
    out = {}
    for line in log_text.splitlines()[:200]:
        m = re.match(r"^\s*([A-Za-z][\w\- ]*?) version (\S+)\s*$", line)
        if m and m.group(1) not in out:
            out[m.group(1)] = m.group(2)
    return out


def workflow_settings(text: str) -> dict:
    kv = dict(line.split("=", 1) for line in text.splitlines() if "=" in line and not line.startswith("#"))
    out = {k: kv.get(k, "") for k in SETTINGS}
    out["msfragger.table.var-mods"] = "; ".join(
        m.strip() for m in out["msfragger.table.var-mods"].split(";") if m.strip().split(",")[2:3] == ["true"])
    return out


def file_record(path) -> dict:
    p = Path(path)
    return {"file": p.name, "bytes": p.stat().st_size, "md5": md5(p)}


def correlation_summary(prot: pd.DataFrame, ids: list[str]) -> dict:
    if len(ids) < 2:
        return {}
    c = prot[ids].corr(method="pearson", min_periods=50).to_numpy()
    upper = c[np.triu_indices_from(c, k=1)]
    upper = upper[~np.isnan(upper)]
    return {"median": round(float(np.median(upper)), 3), "min": round(float(upper.min()), 3)} if len(upper) else {}


def qc_cv(prot: pd.DataFrame, samples: list[dict], sample_type: str = "QC-PlateControl") -> dict:
    """Median coefficient of variation (linear intensities) of the proteins quantified in all QC samples."""
    ids = [s["sample_id"] for s in samples if s.get("sample_type") == sample_type]
    if len(ids) < 2:
        return {}
    lin = np.power(2.0, prot[ids].dropna())
    if lin.empty:
        return {"samples": len(ids), "proteins": 0}
    cv = lin.std(axis=1, ddof=1) / lin.mean(axis=1)
    return {"samples": len(ids), "proteins": int(len(lin)), "median_cv_pct": round(100 * float(cv.median()), 1)}


def write_outputs(out: Path, prefix: str, inputs: dict, versions: dict, settings: dict, prot_counts: dict,
                  pep_counts: dict, summary: pd.DataFrame, prot: pd.DataFrame, outputs: list[Path],
                  samples: list[dict], bundle) -> tuple[Path, Path]:
    ids = [s["sample_id"] for s in samples]
    values = prot[ids]
    missing_pct = round(100 * float(values.isna().to_numpy().mean()), 1) if values.size else float("nan")
    complete = int(values.notna().all(axis=1).sum())
    corr = correlation_summary(prot, ids)
    cv = qc_cv(prot, samples)
    created = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest = {
        "lfquant_version": __version__,
        "created_utc": created,
        "results_prefix": prefix,
        "inputs": {k: file_record(v) for k, v in inputs.items()},
        "database_bundle": {"name": bundle.name, "database": bundle.database, "organism": bundle.organism,
                            "fasta_file": bundle.fasta_file, "fasta_md5": bundle.fasta_md5},
        "fragpipe_versions": versions,
        "fragpipe_settings": settings,
        "counts": {
            "samples": len(ids),
            "protein_groups": {k: v for k, v in prot_counts.items()},
            "peptides": {k: v for k, v in pep_counts.items() if k != "match_types"},
            "protein_missing_values_pct": missing_pct,
            "proteins_quantified_in_all_samples": complete,
        },
        "sample_correlation_log2_intensity": corr,
        "qc_plate_control_cv": cv,
        "outputs": [file_record(p) for p in outputs],
    }
    man_path = out / f"{prefix}-run_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2) + "\n")

    per = summary.set_index("sample_id")
    lines = [
        f"# Pipeline report: {prefix}",
        "",
        "Label-free proteomics with FragPipe (wdl/proteomics_fragpipe.wdl); tables by lfquant.",
        "",
        "| Item | Value |",
        "|---|---|",
        f"| lfquant version | {__version__} |",
        f"| Run time (UTC) | {created} |",
        f"| FragPipe | {versions.get('FragPipe', 'unknown')} |",
        f"| MSFragger / IonQuant | {versions.get('MSFragger', 'unknown')} / {versions.get('IonQuant', 'unknown')} |",
        f"| Database | {bundle.name} ({bundle.database}, {bundle.organism}); FASTA {bundle.fasta_file} |",
        f"| Samples | {len(ids)} ({', '.join(f'{t}: {n}' for t, n in summary['sample_type'].value_counts().items())}) |",
        "",
        "## Results",
        "",
        f"- Protein groups reported by FragPipe: {prot_counts['rows']}; contaminants left out: "
        f"{prot_counts['contaminants']}; decoys left out: {prot_counts['decoys']}.",
        f"- Protein groups in the tables (quantified in at least one sample): "
        f"{prot_counts['quantified']['intensity']} (intensity), {prot_counts['quantified']['maxlfq']} (MaxLFQ).",
        f"- Protein groups quantified in every sample: {complete}. Missing values in the protein intensity "
        f"table: {missing_pct}%.",
        f"- Peptides in the table: {pep_counts['quantified']} (contaminant peptides left out: "
        f"{pep_counts['contaminants']}).",
    ]
    if prot_counts.get("not_in_bundle"):
        lines.append(f"- Protein groups whose lead protein is not in the database bundle (IDs kept as FragPipe "
                     f"wrote them): {prot_counts['not_in_bundle']}.")
    if corr:
        lines.append(f"- Pearson correlation of log2 protein intensities between samples: median {corr['median']}, "
                     f"lowest {corr['min']}.")
    if cv:
        lines.append(f"- Plate controls (QC-PlateControl, {cv['samples']} runs): median CV "
                     f"{cv.get('median_cv_pct', 'NA')}% over the {cv['proteins']} proteins quantified in all of them.")
    lines += [
        "",
        "Intensities are as IonQuant measured them (ionquant.normalization = "
        f"{settings.get('ionquant.normalization') or 'unknown'}; 0 means not normalised between runs). "
        "MaxLFQ intensities are in a separate table. No values are imputed.",
        "",
        "## Samples",
        "",
        "| Sample | Type | Injection | Proteins | Peptides | Peptides by MBR (%) | Median log2 intensity |",
        "|---|---|---|---|---|---|---|",
    ]
    for sid in ids:
        r = per.loc[sid]
        lines.append(f"| {sid} | {r.get('sample_type', '')} | {r.get('injection_order', '')} | "
                     f"{r['proteins_quantified']} | {r['peptides_quantified']} | {r['peptides_by_mbr_pct']} | "
                     f"{r['protein_median_log2_intensity']} |")
    lines += ["", "## FragPipe settings", "", "| Setting | Value |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in settings.items()]
    lines += ["", "## Files", "", "| File | MD5 |", "|---|---|"]
    lines += [f"| input: {v['file']} | {v['md5']} |" for v in manifest["inputs"].values()]
    lines += [f"| output: {o['file']} | {o['md5']} |" for o in manifest["outputs"]]
    lines += ["", "Please cite MSFragger, IonQuant and FragPipe (University of Michigan) in publications that use "
              "these results; see https://fragpipe.nesvilab.org/ for the references.", ""]
    rep_path = out / f"PIPELINE-REPORT-{prefix}.md"
    rep_path.write_text("\n".join(lines))
    return man_path, rep_path
