"""lfquant: MoTrPAC tables and report from label-free (FragPipe/IonQuant) results.

Part of wdl/proteomics_fragpipe.wdl. It reads FragPipe's combined protein and peptide tables, the site's
MoTrPAC metadata_sample.txt and the MoTrPAC database bundle, and writes protein and peptide tables (one column
per sample, log2 intensities), a sample table, a run manifest and a pipeline report.
"""

__version__ = "0.1.0"
