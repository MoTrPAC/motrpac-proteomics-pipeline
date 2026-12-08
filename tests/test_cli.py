"""End-to-end runs of the command line on a small synthetic dataset, and the stops
of plan R6 that need the whole tool."""

import json
from pathlib import Path

import polars as pl

from plexquant.bundle import build_bundle
from plexquant.cli import main
from plexquant.constants import PROTON_MASS

PROTEINS = {
    "NP_000001.1": "MSTKLLYEEKAAAPEPTIDEKSSSPEPTIDERGGGSAMPLEKTTTPEPTIDEXR",
    "NP_000002.1": "MKKLLPEPTIDERQQQWWWSAMPLEKYYYNNNPEPTIDEKR",
    "NP_000003.1": "MVVVDDDAAAKLLLEEEGGGRSAMPLER",
}
CHANNELS = ["126", "127", "128", "129", "130", "131"]


def _peptides():
    """(peptide, protein, decoy, score) rows: targets with good scores, one bad decoy."""
    rows = []
    targets = [("K.AAAPEPTIDEK.S", "NP_000001.1"), ("K.SSSPEPTIDER.G", "NP_000001.1"),
               ("R.GGGSAMPLEK.T", "NP_000001.1"), ("K.LLPEPTIDER.Q", "NP_000002.1"),
               ("R.QQQWWWSAMPLEK.Y", "NP_000002.1"), ("K.LLLEEEGGGR.S", "NP_000003.1"),
               ("K.KLLPEPTIDER.Q", "NP_000002.1")]
    for i, (pep, prot) in enumerate(targets):
        rows.append((pep, prot, 1e-6 * (i + 1)))
    rows.append(("K.DECOYPEPK.A", "XXX_NP_000003.1", 0.5))
    return rows


def _write(path: Path, header: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


TWIN = "NP_000009.1"  # same sequence and gene as NP_000002.1, and the canonical one (RefSeq Select)
CONT_TWIN = "sp|Q99999|CONTAMINANT_BOVIN"  # same sequence as NP_000002.1, a contaminant sorting after it


def _gff(path: Path, twin: bool) -> None:
    """NCBI-style GFF3: an mRNA row (tag=RefSeq Select for the canonical ones) and a CDS row
    per protein."""
    prots = [("NP_000001.1", "Gene1", "101", True), ("NP_000002.1", "Gene2", "102", False),
             ("NP_000003.1", "Gene3", "103", True)] + ([(TWIN, "Gene2", "102", True)] if twin else [])
    lines = ["##gff-version 3"]
    for prot, gene, gid, select in prots:
        rna = "rna-NM_" + prot[3:]
        tag = ";tag=RefSeq Select" if select else ""
        lines.append(f"chr1\tBestRefSeq\tmRNA\t1\t90\t.\t+\t.\tID={rna};Parent=gene-{gene};"
                     f"Dbxref=GeneID:{gid};gene={gene}{tag}")
        lines.append(f"chr1\tBestRefSeq\tCDS\t1\t90\t.\t+\t0\tID=cds-{prot};Parent={rna};"
                     f"Dbxref=GeneID:{gid};gene={gene};protein_id={prot}")
    path.write_text("\n".join(lines) + "\n")


def make_dataset(root: Path, ptm: bool = False, twin: bool = False, cont_twin: bool = False) -> dict:
    root.mkdir(parents=True, exist_ok=True)
    fasta = root / "db.fasta"
    with open(fasta, "w") as fh:
        for pid, seq in PROTEINS.items():
            fh.write(f">{pid} test protein [Rattus norvegicus]\n{seq}\n")
        if twin:
            fh.write(f">{TWIN} test protein [Rattus norvegicus]\n{PROTEINS['NP_000002.1']}\n")
        if cont_twin:
            fh.write(f">{CONT_TWIN} contaminant\n{PROTEINS['NP_000002.1']}\n")
        fh.write(">Contaminant_TRYP_PIG trypsin\nMKWVTFISLLLLFSSAYSR\n")
    gff = root / "genomic.gff"
    _gff(gff, twin)
    build_bundle(str(fasta), "REFSEQ", "Rattus norvegicus", str(root / "bundle"), refseq_gff=str(gff))
    phrp_cols = ["ResultID", "Scan", "Charge", "PrecursorMZ", "MH", "Peptide", "Protein",
                 "MSGFDB_SpecEValue", "PepQValue"]
    datasets = ["run_f01", "run_f02"]
    for d in datasets:
        rows, rep, sic, asc = [], [], [], []
        for scan, (pep, prot, q) in enumerate(_peptides(), start=100):
            if ptm:
                pep = pep[:3] + pep[3:].replace("S", "S*", 1) if "S" in pep[2:-2] else pep
            mh = 1000.0 + scan
            rows.append([scan, scan, 2, (mh + PROTON_MASS) / 2, mh, pep, prot, q / 10, q])
            for other, on in ((TWIN, twin), (CONT_TWIN, cont_twin)):
                if on and prot == "NP_000002.1":  # one row per PSM and protein, as in PHRP
                    rows.append([scan, scan, 2, (mh + PROTON_MASS) / 2, mh, pep, other, q / 10, q])
            rep.append([0, scan] + [1000.0 * (k + 1) + scan for k in range(6)] + [10.0] * 6)
            sic.append([0, scan, 0.9])
            if ptm:
                asc.append([0, scan, pep, pep, 0, 30 if "*" in pep else -1, 0, 0, "---",
                            "STY*" if "*" in pep else "-"])
        _write(root / "phrp" / f"{d}_syn.txt", phrp_cols, rows)
        ions = [f"Ion_{c}" for c in CHANNELS]
        _write(root / "masic" / f"{d}_ReporterIons.txt",
               ["Dataset", "ScanNumber", *ions, *[f"{c}_SignalToNoise" for c in ions]], rep)
        _write(root / "masic" / f"{d}_SICstats.txt", ["Dataset", "FragScanNumber", "InterferenceScore"], sic)
        if ptm:
            _write(root / "ascore" / f"{d}_syn_ascore.txt",
                   ["Job", "Scan", "OriginalSequence", "BestSequence", "PeptideScore", "AScore",
                    "numSiteIonsPoss", "numSiteIonsMatched", "SecondSequence", "ModInfo"], asc)
    sd = root / "study_design"
    _write(sd / "samples.txt", ["PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"],
           [["S1", 1, c, f"V{c}" if c != "131" else "Ref_S1", f"V{c}" if c != "131" else "NA"] for c in CHANNELS])
    _write(sd / "fractions.txt", ["Dataset", "PlexID"], [[d, "S1"] for d in datasets])
    _write(sd / "references.txt", ["PlexID", "QuantBlock", "Reference"], [["S1", 1, "Ref_S1"]])
    moddefs = root / "moddefs.txt"
    moddefs.write_text("-\t57.021465\tC\tS\tIodoAcet\n*\t79.966331\tS\tD\tPhosph\n*\t79.966331\tT\tD\tPhosph\n"
                       "*\t79.966331\tY\tD\tPhosph\n")
    return {"root": root, "fasta": fasta, "sd": sd, "moddefs": moddefs}


def args_for(ds: dict, assay: str = "pr", moddefs: bool = True, **extra) -> list[str]:
    r = ds["root"]
    a = ["-p", assay, "-i", str(r / "phrp"), "-j", str(r / "masic"), "-f", str(ds["fasta"]), "-d", "RefSeq",
         "-s", str(ds["sd"]), "-c", "Rattus norvegicus", "-o", str(r / "out"), "-n", "TEST",
         "--bundle-manifest", str(r / "bundle.manifest.json"), "--bundle-table", str(r / "bundle.annotation.tsv"),
         "--timestamp", "T", "--min-annotation", "0.5"]
    if assay != "pr":
        a += ["-a", str(r / "ascore")] + (["--moddefs", str(ds["moddefs"])] if moddefs else [])
    for k, v in extra.items():
        a += [k, v]
    return a


def test_pr_end_to_end(tmp_path):
    ds = make_dataset(tmp_path)
    assert main(args_for(ds)) == 0
    out = tmp_path / "out"
    ratio = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    rii = pl.read_csv(out / "TEST-T-results_RII-peptide.txt", separator="\t", null_values=["NA"])
    assert ratio.columns[:9] == ["protein_id", "organism_name", "gene_symbol", "entrez_id", "redundant_ids",
                                 "percent_coverage", "protein_score", "num_peptides", "is_contaminant"]
    assert sorted(ratio.columns[9:]) == ratio.columns[9:] == ["V126", "V127", "V128", "V129", "V130"]
    assert "Ref_S1" in rii.columns and "XXX_NP_000003.1" not in ratio["protein_id"].to_list()
    assert set(ratio["gene_symbol"].to_list()) <= {"Gene1", "Gene2", "Gene3"}
    man = json.loads((out / "TEST-T-run_manifest.json").read_text())
    assert man["filters"]["peptide"]["decoys"] == 0 and man["outputs"]["ratio"]["rows"] == ratio.height
    # the same input gives the same bytes
    first = (out / "TEST-T-results_ratio.txt").read_bytes()
    assert main(args_for(ds)) == 0
    assert (out / "TEST-T-results_ratio.txt").read_bytes() == first


def test_ph_end_to_end_and_ip_rule(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    prior = tmp_path / "prior.txt"
    prior.write_text("protein_id\tgene_symbol\nNP_000002.1\tGene2\n")
    assert main(args_for(ds, "ph", **{"-g": str(prior)})) == 0
    out = tmp_path / "out"
    ratio = pl.read_csv(out / "TEST-T-ip-results_ratio.txt", separator="\t", null_values=["NA"])
    assert all("_S" in p for p in ratio["ptm_id"].to_list())
    assert ratio["confident_site"].to_list() == [True] * ratio.height


def test_stops(tmp_path):
    ds = make_dataset(tmp_path)
    # prior without protein_id (the HUMAN TR01 T10 PH case)
    bad_prior = tmp_path / "vial_metadata.txt"
    bad_prior.write_text("vial_label\tplex\n1\tS1\n")
    dsp = make_dataset(tmp_path / "ph", ptm=True)
    assert main(args_for(dsp, "ph", **{"-g": str(bad_prior)})) == 2
    # the bundle of another database
    assert main(args_for(ds)[:9] + ["GENCODE"] + args_for(ds)[10:]) == 2


def test_stop_unnamed_channel_and_numeric_reference(tmp_path):
    ds = make_dataset(tmp_path)
    s = (ds["sd"] / "samples.txt").read_text().replace("V127\tV127", "NA\tNA")
    (ds["sd"] / "samples.txt").write_text(s)
    assert main(args_for(ds)) == 2
    ds = make_dataset(tmp_path / "b")
    (ds["sd"] / "references.txt").write_text("PlexID\tQuantBlock\tReference\nS1\t1\t2\n")
    assert main(args_for(ds)) == 2


def test_empty_ascore_file_of_a_modified_fraction_stops(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    f = tmp_path / "ascore" / "run_f02_syn_ascore.txt"
    f.write_text(f.read_text().splitlines()[0] + "\n")  # header only
    assert main(args_for(ds, "ph")) == 2


def test_interference_filter_loss_is_a_warning(tmp_path):
    ds = make_dataset(tmp_path)
    f = tmp_path / "masic" / "run_f02_SICstats.txt"
    lines = f.read_text().splitlines()
    f.write_text("\n".join([lines[0]] + [ln.rsplit("\t", 1)[0] + "\t0.3" for ln in lines[1:]]) + "\n")
    assert main(args_for(ds)) == 0
    man = json.loads((tmp_path / "out" / "TEST-T-run_manifest.json").read_text())
    assert any("interference filter" in w for w in man["warnings"])


def test_ascore_file_without_ptm_rows_of_a_modified_fraction_stops(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    f = tmp_path / "ascore" / "run_f02_syn_ascore.txt"
    lines = f.read_text().splitlines()
    f.write_text("\n".join([lines[0]] + [ln for ln in lines[1:] if "*" not in ln]) + "\n")
    assert main(args_for(ds, "ph")) == 2



def test_ptm_peptide_without_an_ascore_row_of_its_ptm_stops(tmp_path):
    """A PTM peptide whose AScore rows score only other modifications (here none) has no
    confident_score: the run stops instead of writing an empty score."""
    ds = make_dataset(tmp_path, ptm=True)
    f = tmp_path / "ascore" / "run_f02_syn_ascore.txt"
    f.write_text(f.read_text().replace("\tSTY*\n", "\t-\n"))
    assert main(args_for(ds, "ph")) == 2

MODSUMMARY = ("Modification_Symbol\tModification_Mass\tTarget_Residues\tModification_Type\t"
              "Mass_Correction_Tag\tOccurrence_Count\r\n-\t57.021465\tC\tS\tIodoAcet\t10\r\n"
              "*\t79.966331\tSTY\tD\tPhosph\t7\r\n")


def _write_modsummary(ds: dict, text: str = MODSUMMARY, skip: tuple = ()) -> None:
    for f in sorted((ds["root"] / "phrp").glob("*_syn.txt")):
        if f.name not in skip:
            f.with_name(f.name[:-4] + "_ModSummary.txt").write_text(text)


def test_ptm_symbols_from_phrp_modsummary(tmp_path):
    """The symbols come from PHRP's ModSummary files when the PHRP folder has them
    (the production ModDefs files lack lines that PHRP fills in)."""
    ds = make_dataset(tmp_path, ptm=True)
    assert main(args_for(ds, "ph")) == 0
    expected = (tmp_path / "out" / "TEST-T-results_ratio.txt").read_bytes()
    _write_modsummary(ds)
    assert main(args_for(ds, "ph", moddefs=False)) == 0
    out = tmp_path / "out"
    assert (out / "TEST-T-results_ratio.txt").read_bytes() == expected
    man = json.loads((out / "TEST-T-run_manifest.json").read_text())
    assert man["ptm"]["modifications"][0]["source"] == "the PHRP ModSummary files of batch 1"
    assert man["ptm"]["modifications"][0]["dynamic_mods"] == {"*STY": "Phosph"}
    assert len(man["inputs"]["ModSummary"]) == 2 and "md5" in man["inputs"]["ModSummary"][0]


def test_modsummary_rules(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    # neither ModSummary files nor --moddefs
    assert main(args_for(ds, "ph", moddefs=False)) == 2
    # ModSummary files and --moddefs: ambiguous
    _write_modsummary(ds)
    assert main(args_for(ds, "ph")) == 2
    # a PHRP file without its ModSummary file
    for f in (ds["root"] / "phrp").glob("*_ModSummary.txt"):
        f.unlink()
    _write_modsummary(ds, skip=("run_f02_syn.txt",))
    assert main(args_for(ds, "ph", moddefs=False)) == 2
    # a symbol that means two modifications in one batch
    _write_modsummary(ds)
    (ds["root"] / "phrp" / "run_f02_syn_ModSummary.txt").write_text(MODSUMMARY.replace("Phosph", "Sulfo"))
    assert main(args_for(ds, "ph", moddefs=False)) == 2
    # ModSummary files without the assay's modification
    _write_modsummary(ds, MODSUMMARY.replace("Phosph", "Plus1Oxy").replace("STY", "M"))
    assert main(args_for(ds, "ph", moddefs=False)) == 2


def test_unknown_modification_mark_stops(tmp_path):
    """A mark in the PHRP peptides that the batch's definitions do not list stops the run
    (an incomplete ModDefs file; PlexedPiper drops such marks silently)."""
    ds = make_dataset(tmp_path, ptm=True)
    f = ds["root"] / "phrp" / "run_f01_syn.txt"
    f.write_text(f.read_text().replace("K.LLLEEEGGGR.S", "K.LLLEEEGGGR#.S"))
    assert main(args_for(ds, "ph")) == 2
    log = list((tmp_path / "out").glob("*run_manifest.json"))
    assert not log  # stopped before writing results


def test_plex_without_results_or_values_stops(tmp_path):
    # a second plex whose only raw file has no results
    ds = make_dataset(tmp_path / "a")
    sd = ds["sd"]
    with open(sd / "fractions.txt", "a") as fh:
        fh.write("run_f03\tS2\n")
    with open(sd / "samples.txt", "a") as fh:
        for c in CHANNELS:
            fh.write(f"S2\t1\t{c}\t" + (f"W{c}\tW{c}" if c != "131" else "Ref_S2\tNA") + "\n")
    with open(sd / "references.txt", "a") as fh:
        fh.write("S2\t1\tRef_S2\n")
    assert main(args_for(ds)) == 2
    # a plex whose reporter intensities are all 0
    ds = make_dataset(tmp_path / "b")
    for f in (ds["root"] / "masic").glob("*_ReporterIons.txt"):
        rows = [ln.split("\t") for ln in f.read_text().splitlines()]
        f.write_text("\n".join("\t".join(r[:2] + (["0"] * 6 if i else r[2:8]) + r[8:]) for i, r in enumerate(rows)) + "\n")
    assert main(args_for(ds)) == 2


def test_raw_file_without_phrp_file_keeps_its_ascore_file(tmp_path):
    """A raw file without a PHRP file may keep its AScore file; it is not read."""
    ds = make_dataset(tmp_path, ptm=True)
    (ds["root"] / "phrp" / "run_f02_syn.txt").unlink()
    a = ds["root"] / "ascore" / "run_f02_syn_ascore.txt"
    a.write_text(a.read_text().replace("STY*", "STY#"))
    assert main(args_for(ds, "ph")) == 0



def test_dead_quantblock_does_not_stop_a_healthy_plex(tmp_path):
    """Channel 130 alone in QuantBlock 2 (Reference 1) with zero intensities: R keeps the
    good block and gives NA for the dead channel."""
    ds = make_dataset(tmp_path)
    sd = ds["sd"]
    rows = [ln.split("\t") for ln in (sd / "samples.txt").read_text().splitlines()]
    rows = [r if r[2] != "130" else [r[0], "2", *r[2:]] for r in rows]
    (sd / "samples.txt").write_text("\n".join("\t".join(r) for r in rows) + "\n")
    with open(sd / "references.txt", "a") as fh:
        fh.write("S1\t2\t1\n")
    for f in (ds["root"] / "masic").glob("*_ReporterIons.txt"):
        lines = [ln.split("\t") for ln in f.read_text().splitlines()]
        i = lines[0].index("Ion_130")
        f.write_text("\n".join("\t".join(r if k == 0 else r[:i] + ["0"] + r[i + 1:]) for k, r in enumerate(lines)) + "\n")
    assert main(args_for(ds)) == 0
    ratio = pl.read_csv(tmp_path / "out" / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    assert ratio.get_column("V130").null_count() == ratio.height and ratio.get_column("V126").null_count() == 0


def test_ascore_file_of_raw_file_without_phrp_file_is_not_read(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    (ds["root"] / "phrp" / "run_f02_syn.txt").unlink()
    a = ds["root"] / "ascore" / "run_f02_syn_ascore.txt"
    a.write_text(a.read_text().replace("K.SS*SPEPTIDER.G\tK.SS*SPEPTIDER.G", "K.SS*SPEPTIDER.G\tK.SS#SPEPTIDER.G"))
    assert main(args_for(ds, "ph")) == 0
    man = json.loads((tmp_path / "out" / "TEST-T-run_manifest.json").read_text())
    assert all("run_f02" not in x["file"] for x in man["inputs"]["AScore"])


# ---- canonical protein choice and --no-annotation (2026-12-05) ------------------------

def _without_bundle(a: list[str]) -> list[str]:
    out, skip = [], False
    for x in a:
        if skip:
            skip = False
            continue
        if x in ("--bundle-manifest", "--bundle-table"):
            skip = True
            continue
        out.append(x)
    return out


def _samples(df: pl.DataFrame) -> pl.DataFrame:
    return df.select([c for c in df.columns if c.startswith(("V", "Ref_"))])


def test_canonical_member_names_the_group(tmp_path):
    """NP_000002.1 and its twin NP_000009.1 share every peptide. PlexedPiper names the group
    after the first in alphabetical order (NP_000002.1); plexquant after the canonical one
    (NP_000009.1, RefSeq Select), with the same numbers."""
    ds = make_dataset(tmp_path, twin=True)
    out = tmp_path / "out"
    assert main(args_for(ds)) == 0
    can = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    can_rii = pl.read_csv(out / "TEST-T-results_RII-peptide.txt", separator="\t", null_values=["NA"])
    man = json.loads((out / "TEST-T-run_manifest.json").read_text())
    assert main(args_for(ds, **{"--protein-choice": "first"})) == 0
    first = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    first_rii = pl.read_csv(out / "TEST-T-results_RII-peptide.txt", separator="\t", null_values=["NA"])
    assert TWIN in can["protein_id"].to_list() and "NP_000002.1" not in can["protein_id"].to_list()
    assert "NP_000002.1" in first["protein_id"].to_list() and TWIN not in first["protein_id"].to_list()
    row = can.filter(pl.col("protein_id") == TWIN).to_dicts()[0]
    assert row["redundant_ids"] == "NP_000002.1,NP_000009.1" and row["gene_symbol"] == "Gene2"
    rename = pl.col("protein_id").replace({"NP_000002.1": TWIN})
    assert first.with_columns(rename).sort("protein_id").equals(can.sort("protein_id"))
    assert first_rii.with_columns(rename).sort("protein_id", "sequence").equals(can_rii.sort("protein_id", "sequence"))
    step = next(s for s in man["steps"] if s["step"] == "canonical")
    assert (step["groups_of_2_or_more"], step["renamed"]) == (1, 1) and man["protein_choice"] == "canonical"


def test_canonical_choice_ptm_sites_on_the_canonical_protein(tmp_path):
    ds = make_dataset(tmp_path, ptm=True, twin=True)
    assert main(args_for(ds, "ph")) == 0
    ratio = pl.read_csv(tmp_path / "out" / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    ids = ratio["ptm_id"].to_list()
    assert any(p.startswith("NP_000009.1_S") for p in ids) and not any(p.startswith("NP_000002.1") for p in ids)


def test_group_with_a_contaminant_is_named_after_it_end_to_end(tmp_path):
    """NP_000002.1 shares every peptide with a contaminant that sorts after it (like the bovine sp|
    entries of the GENCODE v50 FASTA). PlexedPiper names the group NP_000002.1; plexquant names it
    after the contaminant and flags it (the contamination takes priority, even over the canonical
    twin). Only the name, the annotation and is_contaminant change."""
    ds = make_dataset(tmp_path, twin=True, cont_twin=True)
    out = tmp_path / "out"
    assert main(args_for(ds)) == 0
    can = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    assert main(args_for(ds) + ["--protein-choice", "first"]) == 0
    first = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    row = can.filter(pl.col("protein_id") == CONT_TWIN)
    assert row.height == 1 and row["is_contaminant"].to_list() == [True] and row["gene_symbol"].null_count() == 1
    assert "NP_000002.1" in first["protein_id"].to_list() and first["is_contaminant"].sum() == 0
    samples = [c for c in can.columns if c.startswith("V")]
    key = lambda df: df.with_columns(pl.col("protein_id").replace({CONT_TWIN: "NP_000002.1"})).sort("protein_id")
    assert key(can).select(samples).equals(key(first).select(samples))
    man = json.loads((out / "TEST-T-run_manifest.json").read_text())
    assert man["protein_choice"] == "first"


def test_ptm_contaminant_group_keeps_the_global_tables_protein(tmp_path):
    """PTM run with a prior (decision of 2026-12-07): the global table has NP_000002.1 in a group
    without the contaminant, so the sites stay on NP_000002.1 and are not flagged; when the global
    group has the contaminant too, the sites are named after it; without a prior, after it as well."""
    ds = make_dataset(tmp_path, ptm=True, cont_twin=True)
    out = tmp_path / "out"
    ratio = lambda ip: pl.read_csv(out / f"TEST-T{'-ip' if ip else ''}-results_ratio.txt", separator="\t",
                                   null_values=["NA"])  # "-ip": with a prior, as PlexedPiper names it
    alone, shared = tmp_path / "prior_alone.txt", tmp_path / "prior_shared.txt"
    alone.write_text("protein_id\tredundant_ids\nNP_000002.1\tNP_000002.1\n")
    shared.write_text(f"protein_id\tredundant_ids\nNP_000002.1\tNP_000002.1,{CONT_TWIN}\n")
    assert main(args_for(ds, "ph", **{"-g": str(alone)})) == 0
    r = ratio(True)
    assert any(p.startswith("NP_000002.1_S") for p in r["ptm_id"].to_list()) and r["is_contaminant"].sum() == 0
    man = json.loads((out / "TEST-T-ip-run_manifest.json").read_text())
    assert next(s for s in man["steps"] if s["step"] == "canonical")["host_kept_for_the_prior"] == 1
    for prior in (shared, None):
        assert main(args_for(ds, "ph", **({"-g": str(prior)} if prior else {}))) == 0
        r = ratio(prior is not None)
        flagged = r.filter(pl.col("protein_id") == CONT_TWIN)
        assert flagged.height > 0 and flagged["is_contaminant"].all()
        assert not any(p.startswith("NP_000002.1") for p in r["ptm_id"].to_list())


def test_no_annotation_source_stops_unless_no_annotation(tmp_path):
    ds = make_dataset(tmp_path)
    out = tmp_path / "out"
    bare = _without_bundle(args_for(ds))
    assert main(bare) == 2  # no bundle: stop
    assert main(bare + ["--no-annotation", "--protein-choice", "canonical"]) == 2  # canonical needs the bundle
    assert main(args_for(ds) + ["--no-annotation"]) == 2  # a bundle and --no-annotation: ambiguous
    assert main(args_for(ds) + ["--min-annotation", "0"]) == 2  # only --no-annotation gives unannotated tables
    assert main(bare + ["--no-annotation"]) == 0
    ratio = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    assert ratio["gene_symbol"].null_count() == ratio.height and ratio["entrez_id"].null_count() == ratio.height
    assert ratio["is_contaminant"].to_list() == [False] * ratio.height
    man = json.loads((out / "TEST-T-run_manifest.json").read_text())
    assert man["protein_choice"] == "first" and man["bundle"] is None
    assert any("--no-annotation" in w for w in man["warnings"])
    # same numbers as with the bundle
    assert main(args_for(ds)) == 0
    with_bundle = pl.read_csv(out / "TEST-T-results_ratio.txt", separator="\t", null_values=["NA"])
    assert _samples(ratio).equals(_samples(with_bundle))


def test_bundle_without_canonical_column_stops(tmp_path):
    ds = make_dataset(tmp_path)
    man_path = tmp_path / "bundle.manifest.json"
    man = json.loads(man_path.read_text())
    man["bundle_format"] = 1
    man_path.write_text(json.dumps(man))
    assert main(args_for(ds)) == 2


# ---- missing raw files and the pipeline report (2026-12-07, plan R18) -------------------

def _read_out(tmp_path: Path, prefix: str = "TEST-T") -> tuple[dict, str, bytes, bytes]:
    out = tmp_path / "out"
    man = json.loads((out / f"{prefix}-run_manifest.json").read_text())
    report = (out / f"PIPELINE-REPORT-{prefix}.md").read_text()
    return (man, report, (out / f"{prefix}-results_RII-peptide.txt").read_bytes(),
            (out / f"{prefix}-results_ratio.txt").read_bytes())


def test_missing_raw_file_is_left_out_and_reported(tmp_path):
    """A raw file of fractions.txt without results (the PASS1A-06 T55 PH f06 case): the run
    goes on, as in PlexedPiper, with a warning, the manifest entry and a line in the report;
    the tables are those of the run without that row."""
    ds = make_dataset(tmp_path)
    assert main(args_for(ds)) == 0
    man0, report0, rii0, ratio0 = _read_out(tmp_path)
    assert man0["datasets"]["missing"] == [] and "Every raw file of `fractions.txt` has its results." in report0
    with open(ds["sd"] / "fractions.txt", "a") as fh:
        fh.write("run_f03\tS1\n")
    assert main(args_for(ds)) == 0
    man, report, rii, ratio = _read_out(tmp_path)
    assert (rii, ratio) == (rii0, ratio0)
    assert man["datasets"]["missing"] == [{"dataset": "run_f03", "plex": "S1", "no_file": ["PHRP", "MASIC"]}]
    assert man["datasets"]["fractions"] == 3 and man["datasets"]["with_results"] == 2
    assert any("run_f03" in w and "left out" in w for w in man["warnings"])
    assert "| `run_f03` | S1 | PHRP and MASIC | left out (no results) |" in report
    assert "3 raw files are listed in `fractions.txt`; 2 have both PHRP and MASIC results." in report
    assert man["outputs"]["report"]["file"] == "PIPELINE-REPORT-TEST-T.md"


def test_raw_file_without_masic_file_is_not_quantified(tmp_path):
    ds = make_dataset(tmp_path)
    for f in (ds["root"] / "masic").glob("run_f02_*"):
        f.unlink()
    assert main(args_for(ds)) == 0
    man, report, _, _ = _read_out(tmp_path)
    assert man["datasets"]["missing"] == [{"dataset": "run_f02", "plex": "S1", "no_file": ["MASIC"]}]
    assert "PSMs used in the FDR and the inference, not quantified" in report
    assert man["datasets"]["no_psm_after_filters"] == []


def test_report_sections(tmp_path):
    ds = make_dataset(tmp_path, ptm=True)
    prior = tmp_path / "prior_ratio.txt"
    prior.write_text("protein_id\tS1_V126\nNP_000001.1\t0.1\n")
    assert main(args_for(ds, "ph", **{"-g": str(prior)})) == 0
    man, report, _, _ = _read_out(tmp_path, "TEST-T-ip")
    for heading in ("# Pipeline report: TEST-T-ip", "## Run", "## Raw files", "## FDR filters",
                    "## PSMs at each step", "## Tables", "## Warnings"):
        assert heading in report.splitlines(), heading
    assert "| Prior (global ratio table) | `prior_ratio.txt` (1 proteins, 1 in the FASTA) |" in report
    assert "| peptide | precursor mass error (ppm) < " in report
    assert f"`TEST-T-ip-results_ratio.txt` | {man['outputs']['ratio']['rows']} |" in report


def _two_plexes(root: Path) -> dict:
    """run_f01 in plex S1 and run_f02 in plex S2, with the same channels."""
    ds = make_dataset(root)
    sd = ds["sd"]
    (sd / "fractions.txt").write_text("Dataset\tPlexID\nrun_f01\tS1\nrun_f02\tS2\n")
    with open(sd / "samples.txt", "a") as fh:
        for c in CHANNELS:
            fh.write(f"S2\t1\t{c}\t" + (f"W{c}\tW{c}" if c != "131" else "Ref_S2\tNA") + "\n")
    with open(sd / "references.txt", "a") as fh:
        fh.write("S2\t1\tRef_S2\n")
    return ds


def _drop_plex(path: Path, plex: str) -> None:
    lines = path.read_text().splitlines()
    path.write_text("\n".join(ln for ln in lines if not ln.startswith(plex + "\t") and f"\t{plex}" not in ln)
                    + "\n")


def test_plex_removed_after_the_study_design_was_made_stops(tmp_path):
    """The study design is made from the job's raw files; a plex deleted later from one of its
    files, or all raw files of a plex missing from the job, stop the run."""
    ds = _two_plexes(tmp_path / "ok")
    assert main(args_for(ds)) == 0
    for name in ("fractions.txt", "samples.txt", "references.txt"):
        ds = _two_plexes(tmp_path / name)
        _drop_plex(ds["sd"] / name, "S2")
        assert main(args_for(ds)) == 2, name
    ds = _two_plexes(tmp_path / "files")  # every raw file of plex S2 without results
    for f in [*(ds["root"] / "phrp").glob("run_f02_*"), *(ds["root"] / "masic").glob("run_f02_*")]:
        f.unlink()
    assert main(args_for(ds)) == 2
