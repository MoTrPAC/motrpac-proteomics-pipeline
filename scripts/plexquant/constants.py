"""Fixed settings shared by the plexquant modules.

Values marked "PlexedPiper 0.4.1" are copied from PlexedPiper 0.4.1 or MSnID
(branch pnnl-master, commit 7b8dccf) so that the results stay comparable.
"""

from __future__ import annotations

from dataclasses import dataclass

# Mass of a proton, as in MSnID (AllClasses.R).
PROTON_MASS = 1.007276466812
# Mass difference between 13C and 12C, as in MSnID correct_peak_selection().
C13_C12_DELTA = 1.0033548378

# Filters fixed inside PlexedPiper 0.4.1 that MoTrPAC has never changed.
INTERFERENCE_SCORE_MIN = 0.5  # MASIC scans kept when InterferenceScore >= 0.5
FDR_MAX = 0.01  # peptide and protein level
CONFIDENT_ASCORE = 17  # confident_site = confident_score >= 17
FLANK_RADIUS = 7  # residues on each side of a site

# Letters kept in the clean peptide sequence (MSnID .strip_modifications_from_peptide).
PEPTIDE_LETTERS = "ARNDCEQGHILKMFPSTWYVBUZXO"
# The 20 standard amino acids (Biostrings::AA_STANDARD).
AA_STANDARD = "ARNDCEQGHILKMFPSTWYV"

DECOY_PREFIX = "XXX"

# PHRP result files, in the order PlexedPiper tries them.
PHRP_SUFFIXES = ("_msgfplus_syn.txt", "_msgfdb_syn.txt", "_syn.txt")
MASIC_REPORTER_SUFFIX = "_ReporterIons.txt"
MASIC_SICSTATS_SUFFIX = "_SICstats.txt"
ASCORE_SUFFIX = "_syn_ascore.txt"
# PHRP writes <name>_syn_ModSummary.txt next to <name>_syn.txt: the modification
# symbols it used in that file.
MODSUMMARY_SUFFIX = "_ModSummary.txt"

PHRP_COLUMNS = {
    "Scan": "i32",
    "Charge": "i32",
    "PrecursorMZ": "float",
    "MH": "float",
    "Peptide": "cat",
    "Protein": "cat",
    "PepQValue": "float",
    "MSGFDB_SpecEValue": "float",
}
ASCORE_COLUMNS = {
    "Scan": "i32",
    "OriginalSequence": "cat",
    "BestSequence": "cat",
    "AScore": "float",
    "ModInfo": "str",
}

# Reporter-ion tables of PlexedPiper 0.4.1 (data/reporter_converter.RData):
# channel name -> MASIC column.
_TMT11 = {
    "126": "Ion_126.128", "127N": "Ion_127.125", "127C": "Ion_127.131",
    "128N": "Ion_128.128", "128C": "Ion_128.134", "129N": "Ion_129.131",
    "129C": "Ion_129.138", "130N": "Ion_130.135", "130C": "Ion_130.141",
    "131N": "Ion_131.138", "131C": "Ion_131.144",
}
_TMT16 = {
    **_TMT11,
    "132N": "Ion_132.142", "132C": "Ion_132.148", "133N": "Ion_133.145",
    "133C": "Ion_133.151", "134N": "Ion_134.148",
}
_TMT18 = {**_TMT16, "134C": "Ion_134.155", "135N": "Ion_135.152"}
TMT_TABLES: dict[str, dict[str, str]] = {
    "tmt6": {"126": "Ion_126", "127": "Ion_127", "128": "Ion_128",
             "129": "Ion_129", "130": "Ion_130", "131": "Ion_131"},
    "tmt10": {
        "126": "Ion_126.128", "127N": "Ion_127.125", "127C": "Ion_127.131",
        "128N": "Ion_128.128", "128C": "Ion_128.134", "129N": "Ion_129.131",
        "129C": "Ion_129.138", "130N": "Ion_130.135", "130C": "Ion_130.141",
        "131": "Ion_131.138",
    },
    "tmt11": _TMT11,
    "tmt16": _TMT16,
    "tmt18": _TMT18,
}


@dataclass(frozen=True)
class AssaySettings:
    """What defines a PTM assay. ox is not supported yet (never run at the BIC)."""

    name: str
    # PHRP ModDefs modification names that carry the PTM. The symbol of the first
    # name found is the PTM symbol; the symbols of the others are replaced by it
    # (ub: '@' becomes '#', as in PlexedPiper).
    mod_names: tuple[str, ...]
    residues: str
    # Symbol PlexedPiper 0.4.1 hard-codes for the assay (checked against ModDefs).
    plexedpiper_symbol: str


PTM_ASSAYS: dict[str, AssaySettings] = {
    "ph": AssaySettings("ph", ("Phosph",), "STY", "*"),
    "ac": AssaySettings("ac", ("AcNoTMT", "AcNoTMT16", "Acetyl"), "K", "#"),
    "ub": AssaySettings("ub", ("Ubiq_02", "UbNoTMT", "TMT6Gly2", "TMT16Gly2"), "K", "#"),
}
ASSAYS = ("pr", "ph", "ac", "ub")
DATABASES = ("REFSEQ", "UNIPROT", "GENCODE")
