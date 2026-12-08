"""plexquant: TMT reporter-ion and ratio tables from MS-GF+/PHRP, MASIC and AScore
results, for the MoTrPAC proteomics pipeline. A Python replacement for the
PlexedPiper step (wrapper_pp); see plan/refactor-plexedpiper.md.

Version 0.2 (2026-12-08); its image is plexquant:v0.2. Changes from 0.1 (2026-12-07, the first
version): confident_score uses only the AScore rows of the assay's modification (README,
intended difference 11), and the report names the peptide filter score correctly (-log10 PepQValue).
"""

__version__ = "0.2"
