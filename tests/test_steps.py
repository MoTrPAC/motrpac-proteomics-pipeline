"""Unit tests for the steps of plan R4, with the edge cases of plan R6 ('Unit tests')."""

import math
import random

import numpy as np
import polars as pl
import pytest

from plexquant.bundle import apply_id_rule, parse_gencode_header, parse_uniprot_header
from plexquant.errors import InputError
from plexquant.inference import _greedy, accession_coverage, infer_parsimonious, noninferable_proteins
from plexquant.psm import add_scores, build_psm_table, clean_sequence_expr, correct_peak_selection
from plexquant.ptm import flanking, map_sites
from plexquant.study_design import (eval_constant, make_unique, parse_reference,
                                    suffix_reference_symbols)
from plexquant.tables import _fmt_float, dash_to_underscore


# ---- peptides -------------------------------------------------------------------

@pytest.mark.parametrize("peptide,expected", [
    ("K.SIS*NPPGSNLR.T", "SISNPPGSNLR"),
    ("-.M*SDK#LLR.-", "MSDKLLR"),
    ("R.AB.CD.K", "ABCD"),          # inner dot removed
    ("K.ACDU*K.L", "ACDUK"),        # U kept in the clean sequence
    ("K.A@K#C$N.R", "AKCN"),        # ac symbols
])
def test_clean_sequence(peptide, expected):
    pep, valid = clean_sequence_expr("p")
    out = pl.DataFrame({"p": [peptide]}).select(pep.alias("s"), valid.alias("v"))
    assert out["s"][0] == expected and out["v"][0]


@pytest.mark.parametrize("peptide", ["SISNPPGSNLR", "K.R", "KSIS.R"])
def test_malformed_peptide_stops(peptide):
    raw = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "Charge": [2], "PrecursorMZ": [500.0],
                        "MH": [999.0], "Peptide": [peptide], "Protein": ["P1"], "PepQValue": [0.0],
                        "MSGFDB_SpecEValue": [1e-10]})
    with pytest.raises(InputError):
        build_psm_table(raw)


def test_isotope_correction_and_scores():
    calc = (1000.0 + 1 * 1.007276466812) / 2
    exp = calc + 1.0033548378 / 2 + 2e-6  # one isotope off, plus 4 ppm-ish
    df = pl.DataFrame({"experimentalMassToCharge": [exp], "calculatedMassToCharge": [calc],
                       "Charge": [2], "PepQValue": [0.0]})
    out = add_scores(correct_peak_selection(df))
    assert out["msmsScore"][0] == math.inf
    expected_ppm = abs(1e6 * ((calc + (2 * (exp - calc) - 1.0033548378) / 2) - calc) / calc)
    assert out["absParentMassErrorPPM"][0] == pytest.approx(expected_ppm, rel=1e-12)


def test_round_half_to_even_like_r():
    assert np.round(2.5) == 2 and np.round(-0.5) == 0


# ---- inference ------------------------------------------------------------------

def r_infer_acc(rows):
    """Literal port of MSnID infer_acc(): .N by accession in order of first
    appearance, which.max takes the first maximum."""
    x = list(rows)
    res = []
    while x:
        counts = {}
        for pep, acc in x:
            counts[acc] = counts.get(acc, 0) + 1
        top = max(counts.items(), key=lambda kv: kv[1])[0]  # first max in insertion order
        top_peps = [r for r in x if r[1] == top]
        res.extend(top_peps)
        peps = {p for p, _ in top_peps}
        x = [r for r in x if r[0] not in peps]
    return res


@pytest.mark.parametrize("seed", range(40))
def test_greedy_matches_r(seed):
    rng = random.Random(seed)
    peps = [f"p{i}" for i in range(rng.randint(3, 40))]
    accs = [f"A{i:02d}" for i in range(rng.randint(2, 15))]
    rows = sorted({(rng.choice(peps), rng.choice(accs)) for _ in range(rng.randint(3, 120))},
                  key=lambda r: (r[1], r[0]) if seed % 2 else (rng.random(),))
    assert sorted(_greedy(rows)) == sorted(r_infer_acc(rows))


def test_prior_tie_follows_join_order():
    """Plan R4 step 14: prior A={p0}, B={p1,p2}, C={p0,p1}; with -r TRUE the join
    meets A, C, B, and C wins the tie with B."""
    psms = pl.DataFrame({"pepSeq": ["p0", "p0", "p1", "p1", "p2"],
                         "accession": ["A", "C", "B", "C", "B"]})
    out, _ = infer_parsimonious(psms, False, ["A", "B", "C"], True)
    got = set(out.select("pepSeq", "accession").rows())
    x = sorted(set(psms.rows()), key=lambda r: (r[1], r[0]))
    xp = list(dict.fromkeys(p for p, a in x))
    res_prior = [(p, a) for p in xp for (q, a) in x if q == p]
    assert got == set(r_infer_acc(res_prior))
    assert ("p0", "C") in got and ("p1", "C") in got


def test_unique_only():
    psms = pl.DataFrame({"pepSeq": ["a", "b", "b", "c"], "accession": ["X", "X", "Y", "Y"]})
    out, _ = infer_parsimonious(psms, True, ["Y"], True)
    assert sorted(out.rows()) == [("a", "X"), ("c", "Y")]


def test_noninferable_groups():
    psms = pl.DataFrame({"accession": ["B", "A", "A", "B", "C"],
                         "peptide": ["K.X.R", "K.X.R", "K.Y.R", "K.Y.R", "K.X.R"]})
    out = noninferable_proteins(psms)
    m = dict(out.select("accession", "noninferableProteins").unique().rows())
    assert m == {"A": "A,B", "B": "A,B", "C": "C"}


def test_coverage_union_and_stop_on_unmapped():
    seqs = {"P1": "MAAAKBBBBKCCCCK"}
    psms = pl.DataFrame({"accession": ["P1", "P1", "P1"], "pepSeq": ["AAAK", "AAKB", "CCCCK"]})
    out = accession_coverage(psms, seqs)
    # AAAK at 1..4, AAKB at 2..5 -> union 1..5 (5 residues) + CCCCK (5) = 10 of 15
    assert out["percentAACoverage"][0] == pytest.approx(100 * 10 / 15)
    with pytest.raises(InputError):
        accession_coverage(pl.DataFrame({"accession": ["P1"], "pepSeq": ["ZZZ"]}), seqs)


# ---- sites ------------------------------------------------------------------------

def test_sites_and_flanks():
    prot = "MSTKLLYEEK"
    psms = pl.DataFrame({"accession": ["P1"], "peptide": ["-.MS*T*K.L"], "x": [1]})
    out, info = map_sites(psms, {"P1": prot}, "*")
    assert out["SiteID"][0] == "P1-S2sT3t"
    assert out["sequenceWindow"][0] == "------MsTKLLYEE|-----MStKLLYEEK"
    # site at the C-terminal end
    assert flanking(prot, [10]) == "TKLLYEEk-------"


def test_site_with_selenocysteine_maps():
    prot = "MAUCS*"[:-1] + "KR"  # MAUCSKR
    psms = pl.DataFrame({"accession": ["P1"], "peptide": ["M.AUCS*K.R"]})
    out, _ = map_sites(psms, {"P1": prot}, "*")
    assert out["SiteID"][0] == "P1-S5s"


def test_ac_peptide_with_two_symbols():
    prot = "MKAKLLR"
    psms = pl.DataFrame({"accession": ["P1"], "peptide": ["M.K@AK#LLR.-"]})
    out, _ = map_sites(psms, {"P1": prot}, "#")
    assert out["SiteID"][0] == "P1-K4k"


def test_dash_rule():
    s = pl.Series(["NP_001002823.2-S2624s", "Q9BX66-11-S23s", "P1-S2s_-.MS*K.R"])
    assert dash_to_underscore(s).to_list() == ["NP_001002823.2_S2624s", "Q9BX66-11_S23s",
                                               "P1_S2s__.MS*K.R"]


# ---- study design -----------------------------------------------------------------

def test_reference_parser():
    aliases = ["Ref_S1", "x.1_1A", "90012015806", "Ref"]
    e = parse_reference("(Ref_S1 + x.1_1A)/2", aliases)
    assert e.names == ["Ref_S1", "x.1_1A"] and not e.is_constant
    # as in R, a token that reads as a number is a number, even if a channel has that name
    e_num = parse_reference("90012015806", aliases)
    assert e_num.is_constant
    from plexquant.study_design import check_constant
    with pytest.raises(InputError, match="only 1 is accepted"):
        check_constant(e_num, "S1")
    check_constant(parse_reference("1", aliases), "S1")
    # a channel named '2' does not capture the 2 of '/2'
    assert parse_reference("(Ref_S1+x.1_1A)/2", aliases + ["2"]).names == ["Ref_S1", "x.1_1A"]
    assert parse_reference("1", aliases).is_constant
    assert eval_constant(parse_reference("2*(3-1)", aliases).tree) == 4
    with pytest.raises(InputError):
        parse_reference("Ref_S2", aliases)
    with pytest.raises(InputError):
        parse_reference("Ref_S1; system('x')", aliases)


def test_make_unique_like_r():
    vals = ["a", None, "a", None, "Ref_S1", "Ref_S1", "a.1", "a"]
    assert make_unique(vals) == ["a", "NA", "a.2", "NA.1", "Ref_S1", "Ref_S1.1", "a.1", "a.3"]


def test_reference_suffix_like_getparsedata():
    assert suffix_reference_symbols("Ref_S1", "_1A") == "Ref_S1_1A"
    assert suffix_reference_symbols("(A + b.2)/2", "_1C") == "(A_1C+b.2_1C)/2"
    assert suffix_reference_symbols("90012015806", "_1A") == "90012015806"


# ---- annotation parsers --------------------------------------------------------------

def test_id_rules():
    assert apply_id_rule("UNIPROT", "sp|Q9BX66-11|SORB1_HUMAN") == "Q9BX66-11"
    assert apply_id_rule("UNIPROT", "Contaminant_P00761") == "Contaminant_P00761"
    assert apply_id_rule("GENCODE", "ENSP00000467141.1|ENST00000589042.5|ENSG00000155657.30|x") == \
        "ENSP00000467141.1"
    assert apply_id_rule("GENCODE", "sp|P00760|TRY1_BOVIN") == "sp|P00760|TRY1_BOVIN"
    assert apply_id_rule("REFSEQ", "NP_001002823.2") == "NP_001002823.2"


def test_uniprot_header():
    h = "sp|Q9BX66-11|SORB1_HUMAN Isoform 11 of Sorbin's homology OS=Homo sapiens OX=9606 GN=SORBS1 PE=1 SV=1"
    f = parse_uniprot_header(h)
    assert f["unique_id"] == "Q9BX66-11" and f["isoform"] == "11" and f["gene"] == "SORBS1"
    assert f["description"] == "Isoform 11 of Sorbin's homology" and f["organism_id"] == "9606"
    assert f["protein_existence"] == "1" and f["sequence_version"] == "1"
    assert parse_uniprot_header("Contaminant_P00761 SWISS-PROT:P00761|TRYP_PIG Trypsin") is None
    assert parse_uniprot_header("sp|P1|X_HUMAN Desc OS=Homo sapiens OX=9606 PE=1 SV=1")["gene"] is None


def test_gencode_headers_v39_and_v50():
    v39 = "ENSP00000493376.2|ENST00000641515.2|ENSG00000186092.7|OTTHUMG00000001094.4|OTTHUMT00000003223.4|OR4F5-201|OR4F5|326"
    v50 = ("ENSP00000467141.1|ENST00000589042.5|ENSG00000155657.30|OTTHUMG00000154448.23|"
           "OTTHUMT00000450680.3|TTN-212|TTN|35991|chr2:178527015-178804642:-|PE=1|GN=TTN|titin isoform")
    a, b = parse_gencode_header(v39), parse_gencode_header(v50)
    assert a["gene"] == "OR4F5" and a["protein_length"] == "326"
    assert b["gene"] == "TTN" and b["protein_length"] == "35991" and b["transcript"] == "TTN-212"
    assert parse_gencode_header("ENSP1|ENST1|ENSG1|-|-|X-201|X|10")["havana_gene"] is None


# ---- writer -----------------------------------------------------------------------

@pytest.mark.parametrize("x,text", [(None, "NA"), (1.0, "1"), (0.1, "0.1"), (2.6035e-47, "2.6035e-47"),
                                    (123456.789, "123456.789"), (-0.123456789012345678, "-0.123456789012346"),
                                    (float("inf"), "Inf")])
def test_float_format(x, text):
    assert _fmt_float(x) == text


# ---- PTM symbols from every ModDefs file of the repository -------------------------

def test_moddefs_symbols_of_repository_files():
    from pathlib import Path
    from plexquant.cli import _ptm_symbol
    from plexquant.manifest import RunRecord
    folder = Path(__file__).resolve().parents[1] / "parameters" / "msgfplus"
    expected = {"Phos": ("ph", "*", []), "Acetyl": ("ac", "#", []), "Ubiq": ("ub", "#", None)}
    checked = 0
    for f in sorted(folder.glob("*ModDefs.txt")):
        for key, (assay, symbol, merge) in expected.items():
            if key not in f.name:
                continue
            got_symbol, got_merge, _ = _ptm_symbol(assay, [(f.name, [f])], RunRecord())
            assert got_symbol == symbol, f.name
            if assay == "ub":
                text = f.read_text()
                assert got_merge == (["@"] if "\t@\t" in text or text.startswith("@") or "\n@" in text else []), f.name
            else:
                assert got_merge == merge, f.name
            checked += 1
    assert checked >= 15
    # a phospho parameter file given for an ac run stops it (PASS1A-18 T55 AC case)
    ph = next(folder.glob("*DynSTYPhos*TMT_6Plex*ModDefs.txt"))
    with pytest.raises(InputError):
        _ptm_symbol("ac", [(ph.name, [ph])], RunRecord())


def _write_design(folder, samples, fractions, references):
    folder.mkdir(parents=True, exist_ok=True)
    for name, rows in (("samples", samples), ("fractions", fractions), ("references", references)):
        (folder / f"{name}.txt").write_text("\n".join("\t".join(r) for r in rows) + "\n")


def test_combine_numeric_alias_reference(tmp_path):
    from plexquant.study_design import combine_study_designs
    s = [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
         ("S1", "1", "126", "90012015806", "NA"), ("S1", "1", "127N", "V2", "V2")]
    f = [("Dataset", "PlexID"), ("raw1", "S1")]
    r = [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "90012015806")]
    _write_design(tmp_path / "a", s, f, r)
    _write_design(tmp_path / "c", s, [("Dataset", "PlexID"), ("raw2", "S1")], r)
    # a numeric channel name used as Reference reads as a number: stop (R would divide by it)
    with pytest.raises(InputError, match="only 1 is accepted"):
        combine_study_designs([str(tmp_path / "a"), str(tmp_path / "c")], ["1A", "1C"])


def test_combine_follows_renamed_reference(tmp_path):
    """A shared reference name renamed by make.unique (Pool -> Pool.1_1C): the
    combined Reference follows it (R would write Pool_1C, which matches no channel)."""
    from plexquant.study_design import combine_study_designs
    s = [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
         ("S1", "1", "126", "Pool", "NA"), ("S1", "1", "127N", "V2", "V2")]
    r = [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "Pool")]
    _write_design(tmp_path / "a", s, [("Dataset", "PlexID"), ("raw1", "S1")], r)
    _write_design(tmp_path / "c", s, [("Dataset", "PlexID"), ("raw2", "S1")], r)
    out = combine_study_designs([str(tmp_path / "a"), str(tmp_path / "c")], ["1A", "1C"])
    assert out["references"].get_column("Reference").to_list() == ["Pool_1A", "Pool.1_1C"]
    assert out["samples"].get_column("MeasurementName").to_list() == [None, "V2_1A", None, "V2.1_1C"]


def test_constant_reference_other_than_one_stops():
    from plexquant.quant import crosstab
    from plexquant.study_design import StudyDesign
    psms = pl.DataFrame({"Dataset": ["d1"], "Scan": [1], "accession": ["P1"]})
    ions = list({"126": "Ion_126", "127": "Ion_127", "128": "Ion_128", "129": "Ion_129",
                 "130": "Ion_130", "131": "Ion_131"}.values())
    masic = pl.DataFrame({"Dataset": ["d1"], "Scan": [1], **{c: [100.0] for c in ions}})
    names = ["126", "127", "128", "129", "130", "131"]
    samples = pl.DataFrame({"PlexID": ["S1"] * 6, "QuantBlock": ["1"] * 6, "ReporterName": names,
                            "ReporterAlias": [f"a{n}" for n in names],
                            "MeasurementName": [f"a{n}" for n in names]})
    fr = pl.DataFrame({"Dataset": ["d1"], "PlexID": ["S1"]})
    for ref, ok in (("1", True), ("2", False), ("a126", True)):
        sd = StudyDesign(samples, fr, pl.DataFrame({"PlexID": ["S1"], "QuantBlock": ["1"], "Reference": [ref]}))
        w = []
        if ok:
            ct = crosstab(psms, ["accession"], masic, ions, sd, ["S1"], False, False, w)
            assert ct.table.height == 1
        else:
            with pytest.raises(InputError):
                crosstab(psms, ["accession"], masic, ions, sd, ["S1"], False, False, w)


def test_reference_reads_like_r():
    from plexquant.study_design import UnknownName
    # a channel named 'A-B' does not capture the subtraction A - B (R reads A, -, B)
    e = parse_reference("A-B", ["A", "B", "A-B"])
    assert e.tree == ("-", ("name", "A"), ("name", "B"))
    with pytest.raises(UnknownName):  # not a valid R expression (a name cannot start with a digit)
        parse_reference("90012015806_1A", ["90012015806_1A"])
    with pytest.raises(UnknownName):
        parse_reference("Ref_S2", ["Ref_S1"])


def test_combine_stops_on_a_reference_typo(tmp_path):
    from plexquant.study_design import combine_study_designs
    s = [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
         ("S1", "1", "126", "Pool", "NA"), ("S1", "1", "127N", "V2", "V2")]
    _write_design(tmp_path / "a", s, [("Dataset", "PlexID"), ("raw1", "S1")],
                  [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "Pool")])
    _write_design(tmp_path / "c", s, [("Dataset", "PlexID"), ("raw2", "S1")],
                  [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "Pool.1")])  # typo
    with pytest.raises(InputError):
        combine_study_designs([str(tmp_path / "a"), str(tmp_path / "c")], ["1A", "1C"])


def test_mapping_keeps_whole_records(tmp_path):
    from plexquant.bundle import choose_record, read_mapping_tsv
    p = tmp_path / "m.tsv"
    p.write_text("protein_id\tgene_symbol\tentrez_id\nNP_1\tALPHA\t20\nNP_1\tBETA\t10\nNP_1\tGAMMA\t-\n")
    recs = read_mapping_tsv(p)["NP_1"]
    assert ("GAMMA", None) in recs  # '-' is not a GeneID
    assert choose_record(recs, None)[0] == ("BETA", "10")
    assert choose_record(recs, "ALPHA")[0] == ("ALPHA", "20")  # the protein's own symbol wins
    assert choose_record(recs, "ALPHA")[1] is True  # ambiguous: counted in the manifest


def test_ptm_symbol_on_a_wrong_residue_stops():
    psms = pl.DataFrame({"accession": ["P1"], "peptide": ["K.AP*K.L"]})
    with pytest.raises(InputError, match="residue"):
        map_sites(psms, {"P1": "MKAPKLR"}, "*", "STY")


@pytest.mark.parametrize("cell", ["NA", "", "NaN", "Inf", "-Inf"])
def test_missing_or_nonfinite_required_values_stop(tmp_path, cell):
    from plexquant.readers import check_no_missing, read_tsv
    p = tmp_path / "x_syn.txt"
    p.write_text(f"Scan\tMSGFDB_SpecEValue\n1\t1e-10\n2\t{cell}\n")
    df = read_tsv(p, {"Scan": "i32", "MSGFDB_SpecEValue": "float"})
    with pytest.raises(InputError):
        check_no_missing(df, ["Scan", "MSGFDB_SpecEValue"], str(p))


def test_mapping_partial_record_beats_empty_one(tmp_path):
    from plexquant.bundle import choose_record, read_mapping_tsv
    p = tmp_path / "m.tsv"
    p.write_text("protein_id\tgene_symbol\tentrez_id\nNP_1\tNA\tNA\nNP_1\tGene1\tNA\n")
    assert choose_record(read_mapping_tsv(p)["NP_1"], None)[0] == ("Gene1", None)


def test_reference_reserved_words_and_bad_syntax():
    from plexquant.study_design import UnknownName
    with pytest.raises(UnknownName):
        parse_reference("TRUE", ["TRUE", "Ref"])
    with pytest.raises(InputError):
        parse_reference("Ref/1 0", ["Ref"])


def test_bestsequence_with_other_residues_stops():
    from plexquant.psm import best_ptm_location
    psms = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "peptide": ["K.SS*PEPK.A"]})
    asc = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "OriginalSequence": ["K.SS*PEPK.A"],
                        "BestSequence": ["R.GGS*AMK.T"], "AScore": [30.0], "ModInfo": ["STY*"]})
    with pytest.raises(InputError, match="other residues"):
        best_ptm_location(psms, asc, ["*"])
    asc = asc.with_columns(pl.lit("K.S*SPEPK.A").alias("BestSequence"))
    assert best_ptm_location(psms, asc, ["*"])["peptide"][0] == "K.S*SPEPK.A"



def test_confident_score_uses_only_the_rows_of_the_ptm():
    """AScore writes one row per modification type. An oxidized M with only one possible
    position scores 1000; the acetyl site of the same PSM scores 12. confident_score must be
    the acetyl score (PlexedPiper took the highest of all rows: 1000)."""
    from plexquant.psm import best_ptm_location
    pep = "R.M*ELK#ADQLYK.Q"
    psms = pl.DataFrame({"Dataset": ["d", "d"], "Scan": [1, 2], "peptide": [pep, "R.M*ELKADQLYK.Q"]})
    asc = pl.DataFrame({"Dataset": ["d"] * 3, "Scan": [1, 1, 2],
                        "OriginalSequence": [pep, pep, "R.M*ELKADQLYK.Q"],
                        "BestSequence": [pep, pep, "R.M*ELKADQLYK.Q"],
                        "AScore": [1000.0, 12.0, 1000.0], "ModInfo": ["M*", "K#", "M*"]})
    out = best_ptm_location(psms, asc, ["#"]).sort("Scan")
    assert out.height == 2  # the join keeps every PSM, as before
    assert out["maxAScore"].to_list() == [12.0, None]  # no acetyl row: no score (the PTM filter drops it)
    # ub: both remnant symbols are the PTM
    asc_ub = asc.with_columns(pl.Series("ModInfo", ["M*", "K@", "M*"]))
    assert best_ptm_location(psms, asc_ub, ["#", "@"]).sort("Scan")["maxAScore"][0] == 12.0

def test_moddefs_header_line_and_modsummary_format(tmp_path):
    """Production ModDefs files start with a header line; PHRP's ModSummary files have
    the same first five columns and a sixth (Occurrence_Count)."""
    from plexquant.readers import read_moddefs
    prod = tmp_path / "prod_ModDefs.txt"
    prod.write_text("mod_symbol\tmod_mass\tmod_term_res\tmod_type\tmass_correct_tag\r\n"
                    "-\t57.021465\tC\tS\tIodoAcet\r\n@\t-115.12\tK\tD\tUbNoTMT\r\n")
    assert [(m.symbol, m.name) for m in read_moddefs(prod)] == [("-", "IodoAcet"), ("@", "UbNoTMT")]
    summ = tmp_path / "x_syn_ModSummary.txt"
    summ.write_text("Modification_Symbol\tModification_Mass\tTarget_Residues\tModification_Type\t"
                    "Mass_Correction_Tag\tOccurrence_Count\n#\t114.042924\tK\tD\tUbiq_02\t23948\n")
    assert [(m.symbol, m.residues, m.kind, m.name) for m in read_moddefs(summ)] == [("#", "K", "D", "Ubiq_02")]
    # a header line is only allowed as the first line
    bad = tmp_path / "bad_ModDefs.txt"
    bad.write_text("-\t57.021465\tC\tS\tIodoAcet\nmod_symbol\tmod_mass\tmod_term_res\tmod_type\tx\n")
    with pytest.raises(InputError):
        read_moddefs(bad)


def test_ub_symbols_from_modsummary_when_moddefs_lacks_ubiq_02(tmp_path):
    """The PASS1B-06 T58 UB job (144a671e): its ModDefs file has no Ubiq_02 line, but
    PHRP wrote '#' for Ubiq_02, as its ModSummary files record."""
    from plexquant.cli import _ptm_symbol
    from plexquant.manifest import RunRecord
    moddefs = tmp_path / "ub_ModDefs.txt"
    moddefs.write_text("mod_symbol\tmod_mass\tmod_term_res\tmod_type\tmass_correct_tag\r\n"
                       "*\t15.994915\tM\tD\tPlus1Oxy\r\n@\t-115.12\tK\tD\tUbNoTMT\r\n")
    summ = tmp_path / "a_syn_ModSummary.txt"
    summ.write_text("Modification_Symbol\tModification_Mass\tTarget_Residues\tModification_Type\t"
                    "Mass_Correction_Tag\tOccurrence_Count\n*\t15.994915\tM\tD\tPlus1Oxy\t5659\n"
                    "@\t-115.12\tK\tD\tUbNoTMT\t26730\n#\t114.042924\tK\tD\tUbiq_02\t23948\n")
    rec = RunRecord()
    assert _ptm_symbol("ub", [("ModSummary", [summ])], rec)[:2] == ("#", ["@"])
    # with the ModDefs file alone, '#' would be stripped as an unknown mark: '@' with a warning
    rec2 = RunRecord()
    assert _ptm_symbol("ub", [("ModDefs", [moddefs])], rec2)[:2] == ("@", [])
    assert any("differs from PlexedPiper" in w for w in rec2.data["warnings"])


# ---- round-4 review (Gemini part B) ---------------------------------------------

def test_uniprot_os_only_release_and_bare_isoform(tmp_path):
    """A UniProt FASTA from before OX= (late 2017): the species comes from OS=; a bare
    isoform header of a target canonical is a target, with its header columns."""
    from plexquant.bundle import build_bundle, read_bundle_table
    fasta = tmp_path / "old_uniprot.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens GN=FOO PE=1 SV=1\nMAAAAK\n"
                     ">sp|P12345-2|FOO_HUMAN\nMAAAK\n"
                     ">sp|P99999|BAR_MOUSE Protein Bar OS=Mus musculus GN=Bar PE=1 SV=1\nMKKK\n")
    mapping = tmp_path / "m.tsv"
    mapping.write_text("protein_id\tgene_symbol\tentrez_id\nP12345\tFOO\t100\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"), mapping_tsv=str(mapping))
    t = read_bundle_table(tmp_path / "b.annotation.tsv")
    rows = {r["protein_id"]: r for r in t.to_dicts()}
    assert rows["P12345-2"]["is_contaminant"] is False and rows["P12345-2"]["uniprot_acc"] == "P12345"
    assert rows["P12345-2"]["entrez_id"] == "100"  # through the canonical accession
    assert rows["P99999"]["is_contaminant"] is True  # OS= of another species


def test_refseq_mapping_ambiguity_counted_and_symbolless_record_used(tmp_path):
    import json
    from plexquant.bundle import build_bundle
    fasta = tmp_path / "r.fasta"
    fasta.write_text(">NP_000001.1 protein one [Homo sapiens]\nMAAAK\n>NP_000002.1 protein two [Homo sapiens]\nMKKR\n")
    mapping = tmp_path / "m.tsv"
    mapping.write_text("protein_id\tgene_symbol\tentrez_id\nNP_000001.1\tFOO\t100\nNP_000001.1\tBAR\t200\n"
                       "NP_000002.1\tNA\t300\n")
    gff = tmp_path / "g.gff"
    gff.write_text("##gff-version 3\nchr1\tRefSeq\tmRNA\t1\t9\t.\t+\t.\tID=rna-NM_2;tag=RefSeq Select\n"
                   "chr1\tRefSeq\tCDS\t1\t9\t.\t+\t0\t"
                   "ID=cds-NP_000002.1;Parent=rna-NM_2;protein_id=NP_000002.1;gene=BAZ\n"
                   "chr1\tRefSeq\tCDS\t1\t9\t.\t+\t0\tID=cds-NP_000001.1;protein_id=NP_000001.1\n")
    build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), refseq_gff=str(gff),
                 mapping_tsv=str(mapping))
    man = json.loads((tmp_path / "b.manifest.json").read_text())
    assert sum(man["counts"]["proteins_with_several_gene_ids"].values()) == 1
    t = pl.read_csv(tmp_path / "b.annotation.tsv", separator="\t", infer_schema=False)
    two = t.filter(pl.col("protein_id") == "NP_000002.1").to_dicts()[0]
    assert (two["gene_symbol"], two["entrez_id"]) == ("BAZ", "300")


@pytest.mark.parametrize("g,ok", [("123", True), ("0123", False), ("0", False), ("²", False),
                                  ("١٢", False), ("-", False), ("", False), (None, False)])
def test_valid_gene_id(g, ok):
    from plexquant.bundle import valid_gene_id
    assert valid_gene_id(g) is ok


def test_dash_inside_a_peptide_stops():
    from plexquant.psm import check_peptides
    assert check_peptides(pl.DataFrame({"peptide": ["-.MPEPK.L", "K.PEPK.-"]})).height == 2
    with pytest.raises(InputError):
        check_peptides(pl.DataFrame({"peptide": ["K.Q-PEP.R"]}))


@pytest.mark.parametrize("ref", ["NA_complex_", "...", "..1"])
def test_reference_more_r_reserved_words(ref):
    from plexquant.study_design import UnknownName, tokenize_reference
    with pytest.raises(UnknownName):
        tokenize_reference(ref, [ref, "Ref_S1"])


@pytest.mark.parametrize("name", ['""', " "])
def test_empty_quoted_or_space_header_stops(tmp_path, name):
    from plexquant.study_design import read_text_table
    p = tmp_path / "fractions.txt"
    p.write_text(f"PlexID\t{name}\tDataset\nS1\tX\tD1\n")
    with pytest.raises(InputError, match="empty column name"):
        read_text_table(p)


# ---- round-4 review (astra and Gemini part A) -----------------------------------

def _mods_file(path, rows):
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    return path


def test_ascore_may_move_marks_but_not_change_them():
    from plexquant.psm import best_ptm_location
    psms = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "peptide": ["R.GGGSAMPLEK@.T"]})
    def asc(best):
        return pl.DataFrame({"Dataset": ["d"], "Scan": [1], "OriginalSequence": ["R.GGGSAMPLEK@.T"],
                             "BestSequence": [best], "AScore": [30.0], "ModInfo": ["K@"]})
    assert best_ptm_location(psms, asc("R.GGGSAMPLEK@.T"), ["#", "@"]).height == 1
    for best in ("R.GGGSAMPLEK#.T", "R.GGGS*AMPLEK@.T", "K.GGGSAMPLEK@.T"):  # other mark, extra mark, flank
        with pytest.raises(InputError, match="change the flanks, letters or marks"):
            best_ptm_location(psms, asc(best), ["#", "@"])


def test_marks_must_be_defined_on_their_residue():
    from plexquant.cli import _check_marks
    defs = {"*": frozenset("M"), "#": frozenset("K")}
    _check_marks(pl.Series(["R.GGGSAM*PLEK#.T"]), defs, "test")
    with pytest.raises(InputError, match=r"'\*' on S"):
        _check_marks(pl.Series(["R.GGGS*AMPLEK#.T"]), defs, "test")
    with pytest.raises(InputError, match="not a dynamic modification"):
        _check_marks(pl.Series(["R.GGGSAMPLEK@.T"]), defs, "test")
    # a mark before the first residue only for a terminal modification
    with pytest.raises(InputError, match="before their first residue"):
        _check_marks(pl.Series(["R.#GGGK.T"]), defs, "test")
    _check_marks(pl.Series(["R.]GGGK.T"]), {"]": frozenset("[")}, "test")


def test_dynamic_definitions_are_checked(tmp_path):
    from plexquant.cli import _batch_mods
    ok = ("*", "79.966331", "STY", "D", "Phosph")
    for bad, msg in ((("*", "79.966331", "", "D", "Phosph"), "needs residues"),
                     (("S", "79.966331", "STY", "D", "Phosph"), "cannot be the symbol"),
                     (("-", "79.966331", "STY", "D", "Phosph"), "cannot be the symbol")):
        with pytest.raises(InputError, match=msg):
            _batch_mods("t", [_mods_file(tmp_path / "a.txt", [bad])])
    a = _mods_file(tmp_path / "a.txt", [ok])
    with pytest.raises(InputError, match="masses"):
        _batch_mods("t", [a, _mods_file(tmp_path / "b.txt", [("*", "15.994915", "STY", "D", "Phosph")])])
    with pytest.raises(InputError, match="static and a dynamic"):
        _batch_mods("t", [a, _mods_file(tmp_path / "c.txt", [("*", "79.966331", "STY", "S", "Phosph")])])
    from plexquant.readers import read_moddefs
    with pytest.raises(InputError, match="finite mass"):
        read_moddefs(_mods_file(tmp_path / "d.txt", [("*", "nan", "STY", "D", "Phosph")]))
    # a header line after a comment line
    hdr = tmp_path / "e.txt"
    hdr.write_text("# production file\nmod_symbol\tmod_mass\tmod_term_res\tmod_type\tmass_correct_tag\n"
                   "*\t79.966331\tSTY\tD\tPhosph\n")
    assert [m.name for m in read_moddefs(hdr)] == ["Phosph"]


def test_ptm_symbol_over_batches(tmp_path):
    """The symbol is chosen over all batches (one batch may lack a form of the modification,
    or use another symbol for it)."""
    from plexquant.cli import _ptm_symbol
    from plexquant.manifest import RunRecord
    a = _mods_file(tmp_path / "a.txt", [("@", "-115.12", "K", "D", "UbNoTMT"), ("#", "114.042931", "K", "D", "Ubiq_02")])
    b = _mods_file(tmp_path / "b.txt", [("@", "-115.12", "K", "D", "UbNoTMT")])
    assert _ptm_symbol("ub", [("A", [a]), ("B", [b])], RunRecord())[:2] == ("#", ["@"])
    assert _ptm_symbol("ub", [("B", [b]), ("A", [a])], RunRecord())[:2] == ("#", ["@"])
    p1 = _mods_file(tmp_path / "p1.txt", [("*", "79.966331", "STY", "D", "Phosph")])
    p2 = _mods_file(tmp_path / "p2.txt", [("#", "79.966331", "STY", "D", "Phosph")])
    assert _ptm_symbol("ph", [("1", [p1]), ("2", [p2])], RunRecord())[:2] == ("*", ["#"])
    # but not when the merged symbol means another modification in a batch
    p3 = _mods_file(tmp_path / "p3.txt", [("*", "79.966331", "STY", "D", "Phosph"), ("#", "42.0", "K", "D", "Acetyl")])
    with pytest.raises(InputError, match="Symbol '#'"):
        _ptm_symbol("ph", [("3", [p3]), ("2", [p2])], RunRecord())


def test_mod_sources_mixed_batches(tmp_path):
    from plexquant.cli import _mod_sources
    a, b = tmp_path / "a", tmp_path / "b"
    for folder, ds in ((a, "x"), (b, "y")):
        folder.mkdir()
        (folder / f"{ds}_syn.txt").write_text("Peptide\n")
    (a / "x_syn_ModSummary.txt").write_text("*\t79.966331\tSTY\tD\tPhosph\t3\n")
    md = _mods_file(tmp_path / "old_ModDefs.txt", [("*", "79.966331", "STY", "D", "Phosph")])
    sources, dataset_of = _mod_sources([str(a), str(b)], ["-", str(md)])
    assert [len(f) for _, f in sources] == [1, 1] and [list(o.values()) for o in dataset_of] == [["x"], []]
    for moddefs in ([], [str(md), str(md)]):
        with pytest.raises(InputError):
            _mod_sources([str(a), str(b)], moddefs)


def test_refseq_gff_keeps_symbol_and_geneid_of_one_gene(tmp_path):
    from plexquant.bundle import read_refseq_gff
    g = tmp_path / "g.gff"
    g.write_text("##gff-version 3\n"
                 "c\tRefSeq\tCDS\t1\t9\t.\t+\t0\tprotein_id=NP_1.1;gene=ALPHA;Dbxref=GeneID:20\n"
                 "c\tRefSeq\tCDS\t1\t9\t.\t+\t0\tprotein_id=NP_1.1;gene=BETA;Dbxref=GeneID:10\n"
                 "c\tRefSeq\tCDS\t1\t9\t.\t+\t0\tprotein_id=NP_2.1;gene=GAMMA;Dbxref=GeneID:30\n"
                 "c\tRefSeq\tCDS\t9\t19\t.\t+\t0\tprotein_id=NP_2.1;gene=GAMMA;Dbxref=GeneID:30\n")
    table, several = read_refseq_gff(g)
    assert table["NP_1.1"] == ("BETA", {"10"}) and table["NP_2.1"] == ("GAMMA", {"30"})
    assert set(several) == {"NP_1.1"}


def test_uniprot_mapping_geneids_follow_ncbi_rule(tmp_path):
    """GN=ALPHA, mapping rows (ALPHA, 10) and (ALPHA, 20); NCBI: 10 is BETA, 20 is ALPHA."""
    from plexquant.bundle import build_bundle, read_bundle_table
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|ALPHA_HUMAN Protein A OS=Homo sapiens OX=9606 GN=ALPHA PE=1 SV=1\nMAAAK\n")
    m = tmp_path / "m.tsv"
    m.write_text("protein_id\tgene_symbol\tentrez_id\nP12345\tALPHA\t10\nP12345\tALPHA\t20\n")
    gi = tmp_path / "gene_info"
    gi.write_text("#tax_id\tGeneID\tSymbol\tdbXrefs\ttype_of_gene\n9606\t10\tBETA\t-\tprotein-coding\n"
                  "9606\t20\tALPHA\t-\tprotein-coding\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"), mapping_tsv=str(m), gene_info=str(gi))
    row = read_bundle_table(tmp_path / "b.annotation.tsv").to_dicts()[0]
    assert (row["gene_symbol"], row["entrez_id"]) == ("ALPHA", "20")


def test_pattern_like_sample_names_stop(tmp_path):
    from plexquant.study_design import read_study_design
    for bad in ("^V126$", "*"):
        _write_design(tmp_path / bad.strip("^$*") / "sd",
                      [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
                       ("S1", "1", "126", "V126", bad), ("S1", "1", "127N", "Ref", "NA")],
                      [("Dataset", "PlexID"), ("raw1", "S1")], [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "Ref")])
        with pytest.raises(InputError, match="read as patterns"):
            read_study_design(tmp_path / bad.strip("^$*") / "sd")


def test_reference_t_f_pi_are_channel_names_as_in_r():
    from plexquant.study_design import UnknownName, tokenize_reference
    assert tokenize_reference("T", ["T", "x"]) == [("name", "T")]
    assert tokenize_reference("pi/2", ["pi"])[0] == ("name", "pi")
    with pytest.raises(UnknownName, match="not a channel"):
        tokenize_reference("F", ["x"])


def test_combiner_writes_repeated_reference_rows_once(tmp_path):
    from plexquant.study_design import combine_study_designs
    s = [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
         ("S1", "1", "126", "Ref_S1", "NA"), ("S1", "1", "127N", "V2", "V2")]
    r = [("PlexID", "QuantBlock", "Reference"), ("S1", "1", "Ref_S1"), ("S1", "1", "Ref_S1")]
    _write_design(tmp_path / "a", s, [("Dataset", "PlexID"), ("raw1", "S1")], r)
    _write_design(tmp_path / "c", s, [("Dataset", "PlexID"), ("raw2", "S1")], r[:2])
    out = combine_study_designs([str(tmp_path / "a"), str(tmp_path / "c")], ["A", "C"])
    assert out["references"].get_column("Reference").to_list() == ["Ref_S1_A", "Ref_S1_C"]  # R keeps "ref" names


def test_fixed_filters_empty_cell(tmp_path):
    from plexquant.cli import _parse_fixed_filters
    f = tmp_path / "f.tsv"
    f.write_text("level\tstage\tfilter_string\npeptide\tfinal\t\n")
    with pytest.raises(InputError, match="without level or filter_string"):
        _parse_fixed_filters(str(f))



# ---- round-5 review (astra and Gemini) ------------------------------------------

def test_marks_positions_and_counts():
    from plexquant.cli import _check_marks
    defs = {"*": frozenset("STY"), "!": frozenset("<")}
    for bad, msg in (("K.S**SSPEPTIDER.G", "two marks on one residue"),     # two phosphates on one S
                     ("K.SS*SP!EPTIDER.G", "defined on <"),                  # N-terminal mark inside
                     ("K.SSPEPK!.G", "defined on <"),                        # N-terminal mark at the end
                     ("K.SJSPEPK.G", "not a dynamic modification")):         # J is not a residue
        with pytest.raises(InputError, match=msg):
            _check_marks(pl.Series([bad]), defs, "t")
    _check_marks(pl.Series(["K.S!S*PEPK.G", "K.!SSPEPK.G"]), defs, "t")


def test_ascore_cannot_add_a_letter():
    from plexquant.psm import best_ptm_location
    psms = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "peptide": ["K.SS*SPEPTIDER.G"]})
    asc = pl.DataFrame({"Dataset": ["d"], "Scan": [1], "OriginalSequence": ["K.SS*SPEPTIDER.G"],
                        "BestSequence": ["K.SS*JSPEPTIDER.G"], "AScore": [30.0], "ModInfo": ["STY*"]})
    with pytest.raises(InputError, match="letters"):
        best_ptm_location(psms, asc, ["*"])


def test_dot_inside_a_peptide_stops():
    from plexquant.psm import check_peptides
    with pytest.raises(InputError):
        check_peptides(pl.DataFrame({"peptide": ["K.SS*SP.EPTIDER.G"]}))


def test_symbols_over_batches_keep_one_meaning(tmp_path):
    from plexquant.cli import _ptm_symbol
    from plexquant.manifest import RunRecord
    a = _mods_file(tmp_path / "a.txt", [("*", "79.966331", "STY", "D", "Phosph"), ("@", "15.994915", "M", "D", "Plus1Oxy")])
    b = _mods_file(tmp_path / "b.txt", [("#", "79.966331", "STY", "D", "Phosph"), ("@", "31.989829", "M", "D", "Plus2Oxy")])
    with pytest.raises(InputError, match="means"):
        _ptm_symbol("ph", [("A", [a]), ("B", [b])], RunRecord())
    c = _mods_file(tmp_path / "c.txt", [("#", "79.966331", "STY", "D", "Phosph"), ("@", "15.994915", "M", "S", "Plus1Oxy")])
    with pytest.raises(InputError, match="static one"):
        _ptm_symbol("ph", [("A", [a]), ("C", [c])], RunRecord())
    d = _mods_file(tmp_path / "d.txt", [("*", "15.994915", "STY", "D", "Phosph")])
    with pytest.raises(InputError, match="masses"):
        _ptm_symbol("ph", [("A", [a]), ("D", [d])], RunRecord())


def test_more_definition_checks(tmp_path):
    from plexquant.cli import _batch_mods
    from plexquant.readers import read_moddefs
    for row, msg in ((("*", "79.966331", "STY", "D", ""), "needs residues and a name"),
                     ((">", "79.966331", "STY", "D", "Phosph"), "cannot be the symbol")):
        f = tmp_path / "x.txt"
        f.write_text("\t".join(row) + "\n")
        with pytest.raises(InputError, match=msg):
            _batch_mods("t", [f])
    two = _mods_file(tmp_path / "two.txt", [("*", "79.966331", "STY", "D", "Phosph")])
    near = _mods_file(tmp_path / "near.txt", [("*", "79.956815", "STY", "D", "Phosph")])
    with pytest.raises(InputError, match="masses"):
        _batch_mods("t", [two, near])
    nan_hash = _mods_file(tmp_path / "nan.txt", [("@", "-115.12", "K", "D", "UbNoTMT"), ("#", "nan", "K", "D", "Ubiq_02")])
    with pytest.raises(InputError, match="finite mass"):
        read_moddefs(nan_hash)


def test_combiner_dedups_on_the_reference_key(tmp_path):
    from plexquant.study_design import combine_study_designs
    s = [("PlexID", "QuantBlock", "ReporterName", "ReporterAlias", "MeasurementName"),
         ("S1", "1", "126", "Ref_S1", "NA"), ("S1", "1", "127N", "V2", "V2")]
    r = [("PlexID", "QuantBlock", "Reference", "Note"), ("S1", "1", "Ref_S1", "first"), ("S1", "1", "Ref_S1", "second")]
    _write_design(tmp_path / "a", s, [("Dataset", "PlexID"), ("raw1", "S1")], r)
    _write_design(tmp_path / "c", s, [("Dataset", "PlexID"), ("raw2", "S1")], r[:2])
    out = combine_study_designs([str(tmp_path / "a"), str(tmp_path / "c")], ["A", "C"])
    assert out["references"].height == 2 and out["references"].get_column("Note").to_list() == ["first", "first"]


def _refseq_build(tmp_path, gff_rows, mapping_rows=None, gene_info_rows=None):
    from plexquant.bundle import build_bundle, read_bundle_table
    tmp_path.mkdir(parents=True, exist_ok=True)
    fasta = tmp_path / "r.fasta"
    fasta.write_text(">NP_000001.1 protein one [Homo sapiens]\nMAAAK\n")
    gff = tmp_path / "g.gff"
    gff.write_text("##gff-version 3\nc\tRefSeq\tmRNA\t1\t9\t.\t+\t.\tID=rna-X;tag=RefSeq Select\n"
                   + "".join(f"c\tRefSeq\tCDS\t1\t9\t.\t+\t0\tParent=rna-X;{a}\n" for a in gff_rows))
    kw = {"refseq_gff": str(gff)}
    if mapping_rows:
        m = tmp_path / "m.tsv"
        m.write_text("protein_id\tgene_symbol\tentrez_id\n" + "".join("\t".join(r) + "\n" for r in mapping_rows))
        kw["mapping_tsv"] = str(m)
    if gene_info_rows:
        gi = tmp_path / "gi"
        gi.write_text("#tax_id\tGeneID\tSymbol\tdbXrefs\ttype_of_gene\n" + "".join("\t".join(r) + "\n" for r in gene_info_rows))
        kw["gene_info"] = str(gi)
    build_bundle(str(fasta), "REFSEQ", "Homo sapiens", str(tmp_path / "b"), **kw)
    row = read_bundle_table(tmp_path / "b.annotation.tsv").to_dicts()[0]
    return row["gene_symbol"], row["entrez_id"]


def test_refseq_geneid_choice(tmp_path):
    gi = [("9606", "10", "BETA", "-", "ncRNA"), ("9606", "20", "ALPHA", "-", "protein-coding")]
    # GFF symbol without GeneID; mapping GeneIDs of that symbol go through the NCBI rule
    assert _refseq_build(tmp_path / "a", ["protein_id=NP_000001.1;gene=ALPHA"],
                         [("NP_000001.1", "ALPHA", "10"), ("NP_000001.1", "ALPHA", "20")], gi) == ("ALPHA", "20")
    # a symbol-less mapping record is used when the other record names another gene
    assert _refseq_build(tmp_path / "b", ["protein_id=NP_000001.1;gene=ALPHA"],
                         [("NP_000001.1", "BETA", "10"), ("NP_000001.1", "NA", "20")]) == ("ALPHA", "20")
    # two GFF genes: the NCBI rule (protein-coding) picks the gene, with its own GeneID
    gi2 = [("9606", "10", "ALPHA", "-", "ncRNA"), ("9606", "20", "BETA", "-", "protein-coding")]
    assert _refseq_build(tmp_path / "c", ["protein_id=NP_000001.1;gene=ALPHA;Dbxref=GeneID:10",
                                          "protein_id=NP_000001.1;gene=BETA;Dbxref=GeneID:20"], None, gi2) == ("BETA", "20")
    # CDS rows of one gene, one without gene=: their attributes are combined
    assert _refseq_build(tmp_path / "d", ["protein_id=NP_000001.1;gene=ALPHA",
                                          "protein_id=NP_000001.1;Dbxref=GeneID:20"]) == ("ALPHA", "20")


def test_uniprot_species_tags_apply_with_a_contaminant_list(tmp_path):
    from plexquant.bundle import build_bundle, read_bundle_table
    fasta = tmp_path / "u.fasta"
    fasta.write_text(">sp|P12345|FOO_HUMAN Protein Foo OS=Homo sapiens OX=9606 GN=FOO PE=1 SV=1\nMAAAK\n"
                     ">sp|P00761|TRYP_PIG Trypsin OS=Sus scrofa OX=9823 GN=PRSS1 PE=1 SV=1\nMKKKR\n"
                     ">CONT_X something\nMRRR\n")
    cont = tmp_path / "cont.fasta"
    cont.write_text(">CONT_X something\nMRRR\n")
    build_bundle(str(fasta), "UNIPROT", "Homo sapiens", str(tmp_path / "b"), contaminants=str(cont))
    rows = {r["protein_id"]: r for r in read_bundle_table(tmp_path / "b.annotation.tsv").to_dicts()}
    assert rows["P00761"]["is_contaminant"] is True and rows["P12345"]["is_contaminant"] is False


def test_tmt11_and_tmt16_batches_share_label_free_marks(tmp_path):
    """PASS1A (TMT-11) + PASS1C (TMT-16) ac: '@' is CbNoTMT in one batch and CbNoTMT16 in
    the other: carbamylation of K without TMT in both (+43.0058 Da net)."""
    from plexquant.cli import _ptm_symbol
    from plexquant.manifest import RunRecord
    a = _mods_file(tmp_path / "a.txt", [("-", "229.162933", "K", "S", "TMT6Tag"), ("*", "15.994915", "M", "D", "Plus1Oxy"),
                                        ("@", "-186.157086", "K", "D", "CbNoTMT"), ("#", "-187.15234", "K", "D", "AcNoTMT")])
    c = _mods_file(tmp_path / "c.txt", [("-", "304.207146", "K", "S", "TMT16Tag"), ("*", "15.994915", "M", "D", "Plus1Oxy"),
                                        ("@", "-261.201332", "K", "D", "CbNoTMT16"), ("#", "-262.196586", "K", "D", "AcNoTMT16")])
    assert _ptm_symbol("ac", [("A", [a]), ("C", [c])], RunRecord())[:2] == ("#", [])
