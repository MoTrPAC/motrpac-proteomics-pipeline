# plexquant

plexquant makes the two TMT result tables of the MS-GF+ pipeline: the **RII table** (summed reporter-ion
intensities per peptide or PTM peptide) and the **ratio table** (log2 ratio of each sample to the reference
channel of its plex, per protein or PTM site). It replaces the R package PlexedPiper 0.4.1 in the last pipeline
step (`wrapper_pp`). It reads the same inputs (PHRP `*_syn.txt`, MASIC `*_ReporterIons.txt` and
`*_SICstats.txt`, AScore `*_syn_ascore.txt`, the FASTA, the study design and, for PTMs, the matching global
proteome ratio table), takes the same command-line options as `scripts/pp.R`, and writes the same columns.

Version 0.2 (2026-12-08); its image is `plexquant:v0.2` (`dockerfiles/Dockerfile.plexquant`). Changes from 0.1
(2026-12-07, the first version): `confident_score` uses only the AScore rows of the assay's modification
(intended difference 11), and the report names the peptide filter score correctly (-log10 PepQValue).
The design, the step-by-step behaviour it reproduces and the reasons for each change are in
`plan/refactor-plexedpiper.md` (sections R1-R11).

## What is different from PlexedPiper

These differences are on purpose (plan R6, "Intended differences"):

1. **Deterministic FDR thresholds.** PlexedPiper searches its thresholds with random steps (Nelder-Mead and
   simulated annealing, no seed). plexquant finds the exact optimum of the same objective (the most unique
   peptides, or proteins, with decoys / targets at or below 1%), so the same input always gives the same output.
2. **Annotation from a database bundle**, built once per FASTA (see below), instead of a download from
   AnnotationHub at run time. One annotation row per protein, so no duplicated output rows.
3. **No column is dropped** for being empty, and vial labels are never renamed.
4. **The prior is read correctly** (PlexedPiper loses about half of a UniProt ratio file).
5. The `-ip` file-name tag is written only when a prior is actually used.
6. **Stops with a clear message** (exit code 2) on bad input instead of warning or writing wrong tables: a
   plex of `fractions.txt` none of whose raw files has results, a prior without `protein_id`, unnamed channels, a Reference
   that is not a channel of its plex, modification definitions of the wrong assay, a modification mark in the
   peptides that the definitions do not list, a bundle made for another FASTA or database, and more (plan R6,
   "Checks that stop the run").
7. `redundant_ids` of the PTM RII table lists its proteins sorted.
8. Peptides with U (selenocysteine) are mapped to their sites; PlexedPiper cannot place them.
9. A `Reference` (`references.txt`) is read as R reads it: channel names, numbers, `+ - * /` and parentheses.
   A channel used in a `Reference` must have a valid R name (for example `Ref_S1`, not `90012015806`), and the
   only constant accepted is 1 (the no-reference fallback: the ratio table then holds log2 intensities).
10. **Canonical protein names.** Proteins that share exactly the same peptides form a group (listed in
   `redundant_ids`) and the table shows one of them as `protein_id`. PlexedPiper shows the first in alphabetical
   order; plexquant shows the group's canonical protein (marked in the bundle, see below), and the first in
   alphabetical order only when the group has no canonical member. A group that contains a contaminant is named
   after the contaminant (the first in alphabetical order if there are several), so `is_contaminant` is TRUE:
   the contamination takes priority over the canonical member. One exception, in PTM runs with a prior (`-g`): a
   protein chosen because the global table reports it keeps its name when none of the group's contaminants is
   in the global table, because the global peptides separated it from the contaminant (for example rat
   gelsolin with 74 global peptides, against bovine gelsolin in the acetyl run). The peptides cannot tell a
   contaminant from the host protein (human keratin or albumin of the contaminant list against the host's own;
   bovine proteins against conserved rat or human proteins such as Tpm2, gelsolin or SF3A2). PlexedPiper's flag
   in these groups depends on spelling: `Contaminant_...` sorts before `NP_`, `XP_` and `ENSP`, and
   `sp|..._BOVIN` after them. In PTM runs with a prior (`-g`),
   a protein chosen because the global run reported it keeps its name unless another protein of the group in
   the prior is canonical, so the PTM table keeps matching the global table; a group with two or more chosen
   proteins (possible with `-r false`) keeps its names. The peptides of each protein do not change. For `pr`,
   intensities and ratios stay the same and `percent_coverage` follows the new protein's sequence. For PTMs, the
   sites are placed on the new protein's sequence (`ptm_id`, flanking sequence); when two isoforms differ in
   repeated stretches, the peptides could be grouped into sites differently (not seen in the 9 PTM datasets
   tested, where every value stayed the same). `--protein-choice first` gives PlexedPiper's names.
11. **`confident_score` is the AScore of the assay's own modification.** AScore scores each modification type
   of a peptide in its own row (`ModInfo`: `STY*` for ph, `K#` for ac, `K@` and `K#` for ub, but also `M*`
   oxidation, `N$` deamidation, `K@` carbamylation). PlexedPiper takes the highest score of all of these
   rows, so an oxidized M with only one possible position (AScore 1000: nothing to localize) gave an uncertain
   acetyl site a score of 1000 and `confident_site` TRUE. plexquant uses only the rows of the assay's
   modification. `confident_site` is still `confident_score >= 17`. Phospho tables do not change (AScore
   scores only `STY*` in those searches). In the acetyl and ubiquityl datasets tested, 4% to 16% of the RII
   rows get a lower score, and 0.2% to 2% go from TRUE to FALSE. No other column changes. A PTM peptide without
   an AScore row for its modification stops the run.

With the FDR thresholds fixed to the ones PlexedPiper chose and `--protein-choice first`, plexquant gives the
same tables as PlexedPiper 0.4.1 on every dataset checked, apart from the differences above (plan R11, R15).

## Running it

```
python -m plexquant -p ac -i phrp/ -j masic/ -a ascore/ -f db.fasta -d RefSeq -s study_design/ \
    -c "Rattus norvegicus" -g PR-results_ratio.txt -u false -r true -n PREFIX -o out/ \
    --bundle-manifest bundle.manifest.json --bundle-table bundle.annotation.tsv
```

For ph, ac and ub, the PHRP folder must also hold PHRP's `<dataset>_syn_ModSummary.txt` files, next to the
`<dataset>_syn.txt` files. They record the modification symbols PHRP wrote into the peptides, and plexquant takes
the PTM symbol from them. The ModDefs file given to PHRP is not enough: PHRP also gives a symbol to the
modifications of the MS-GF+ parameter file that the ModDefs file does not list. (The production ac and ub
ModDefs files have no AcNoTMT or Ubiq_02 line, and PHRP wrote `#` for both.) For older results without
ModSummary files, give `--moddefs` instead (one per batch; `-` for a batch that has ModSummary files). Every mark
in the peptides must be a dynamic modification of its dataset, on a residue it is defined for.

| Option | Meaning |
| --- | --- |
| `-p` | assay: `pr`, `ph`, `ac` or `ub` |
| `-i`, `-b` | PHRP folders of batch 1 and batch 2 (merge) |
| `-j`, `-e` | MASIC folders of batch 1 and batch 2 |
| `-a`, `-k` | AScore folders of batch 1 and batch 2 (PTMs) |
| `-f` | search FASTA |
| `-d` | database: `RefSeq`, `UniProt` or `GENCODE` (must match the bundle) |
| `-c` | species, for example `"Homo sapiens"` (must match the bundle) |
| `-s` | study design folder (`samples.txt`, `fractions.txt`, `references.txt`) |
| `-g` | ratio table of the matching global proteome run, or `no-prior` |
| `-u` | `true`: keep only peptides of one protein (default `false`) |
| `-r` | `true`: also apply parsimony inside the prior (default `true`) |
| `-n`, `-o` | output prefix (default `MSGFPLUS_<ASSAY>`) and folder |
| `--bundle-manifest`, `--bundle-table` | the database bundle of the FASTA (required: without it the run stops) |
| `--protein-choice` | `canonical` (default): name each group of indistinguishable proteins after its canonical member; `first`: the first in alphabetical order, as PlexedPiper |
| `--no-annotation` | debugging only: run without a bundle. The annotation columns stay empty, no canonical choice is made, and `is_contaminant` follows PlexedPiper's rule (the ID contains `Contaminant`). The run manifest records it as a warning |
| `--moddefs` | only for PTM results without `*_syn_ModSummary.txt` files: the PHRP `*_ModDefs.txt` of each batch, in batch order (`-` for a batch with ModSummary files) |
| `--min-annotation 0.9` | stop if fewer non-contaminant proteins have a gene symbol or an Entrez ID (above 0; to run without annotation use `--no-annotation`) |
| `--no-md5-inputs` | do not record the MD5 of the PHRP, MASIC and AScore files in the run manifest |

Outputs in `-o`: `<prefix>-<YYYYMMDD_HHMMSS>[-ip]-results_RII-peptide.txt`, `...-results_ratio.txt`,
`...-run_manifest.json` and `PIPELINE-REPORT-<prefix>-<YYYYMMDD_HHMMSS>[-ip].md`. The manifest records the
parameters, every input with its MD5, the bundle, the FDR cutoffs with their target and decoy counts, the row
counts after each step, the raw files left out, the warnings, the run time and the peak memory. The report gives
the same facts for people, in Markdown: the run (job name, database, bundle, prior, flags, image), the raw files
left out and why, the FDR filters, the PSMs after each step, the two tables (rows, samples, annotation coverage)
and every warning.

**Raw files without results.** A raw file listed in `fractions.txt` that has no PHRP or MASIC file in the job
(for example `..._f06` of PASS1A-06 T55 PH, which has 53 MS/MS spectra and was left out of the job) is left out
with a warning, as PlexedPiper does, and the report and the manifest list it. A raw file with a PHRP file but no
MASIC file keeps its PSMs in the FDR and the protein inference but is not quantified (also as PlexedPiper). The
run stops when a whole plex has no raw file with results, because all its samples would be missing from the
tables, and when the study design files disagree (a plex deleted from one of them) or result files are not in
`fractions.txt`. plexquant sees only the files given to it: the reason a raw file has no results is in the earlier
steps of the job.

Format of the tables: tab separated, one header line, no quotes, `NA` for missing values, `TRUE`/`FALSE`,
numbers with up to 15 significant digits. Rows are sorted by protein, peptide and site; sample columns by name.
The same inputs give byte-identical tables in the same image (checked over repeated runs and thread counts). On a
different platform (for example macOS instead of the Linux image), about 1 cell in 10,000 of the ratio table can
differ in the 15th significant digit, because the system math libraries compute log2 differently.

### Merging two batches

Combine the study designs first, then give both sets of folders:

```
python -m plexquant.combine --design pass1a/study_design --label 1A \
    --design pass1c/study_design --label 1C -o combined_study_design
python -m plexquant -p ac -i A/phrp -b C/phrp -j A/masic -e C/masic -a A/ascore -k C/ascore \
    -s combined_study_design ...
```

`plexquant.combine` does exactly what `scripts/combine_study_design.R` does, without needing PlexedPiper.

## Database bundles

A bundle is two files built once for a search FASTA: `<name>.annotation.tsv` (one row per protein ID:
`gene_symbol`, `entrez_id`, `gene_id`, `organism_name`, `is_contaminant`, `canonical`, and the FASTA header
columns that PlexedPiper writes for UniProt and GENCODE) and `<name>.manifest.json` (the FASTA's MD5, the sources
and their MD5s, the rules, the counts). plexquant stops if the bundle was made for another FASTA, database or
species, or before the canonical column existed (`bundle_format` 1: rebuild it).

`canonical` marks the canonical protein of each gene. Where it comes from:

| Database | Source (required) | Rule |
| --- | --- | --- |
| UniProt | the FASTA headers | an accession without an isoform suffix (`P12345`, not `P12345-2`); Swiss-Prot entries only, when the FASTA has any |
| RefSeq | `--refseq-gff`: NCBI `genomic.gff` of the FASTA's annotation release | the protein of an mRNA tagged `RefSeq Select` or `MANE Select`, same accession and version |
| GENCODE | `--gencode-gtf`: `gencode.vNN.annotation.gtf.gz` of the FASTA's release | the protein of the coding transcript tagged `Ensembl_canonical` (or `--gencode-canonical-tag MANE_Select`), matched by the transcript ID of the FASTA header |

A GENCODE FASTA that dropped duplicate sequences (basicPCnr) may lack a canonical protein; then the FASTA protein
of the same gene with the identical sequence is canonical, found with `--gencode-translations`
(`gencode.vNN.pc_translations.fa.gz`), which the builder asks for when it is needed. The builder stops when the
source is missing or has no such tag (NCBI annotation releases before 2019, such as Rnor_6.0 release 106, have
none), when fewer than 90% of the FASTA's protein IDs (RefSeq) or transcript IDs (GENCODE) are in the annotation
file (another release: a matching release has 100%), when the translations file lacks more than 10% of the
transcripts it is needed for, when fewer than half of the FASTA's genes get a canonical protein, or when no
protein does. A failed build leaves an existing bundle of the same name unchanged.
For a FASTA without a canonical source, plexquant runs only with `--no-annotation` (debugging).

```
# RefSeq: the GFF3 of the annotation release the FASTA came from (NCBI genomic.gff)
python -m plexquant.bundle --fasta rat-rn8-rr-cont.fasta --database RefSeq --organism "Rattus norvegicus" \
    --refseq-gff GCF_036323735.1/genomic.gff --gene-info Rattus_norvegicus.gene_info.gz --out refseq_rat_rn8

# UniProt: GN= gives the symbol; NCBI gene_info gives the Entrez ID from the symbol
python -m plexquant.bundle --fasta uniprot-human-...fasta --database UniProt --organism "Homo sapiens" \
    --gene-info Homo_sapiens.gene_info.gz --out uniprot_human_2022

# GENCODE (standard 8-field headers or the 12-field basicPCnr headers): field 7 gives the symbol;
# metadata.EntrezGene gives the Entrez ID by transcript, then gene_info by Ensembl gene, then by symbol
python -m plexquant.bundle --fasta gencode-human-proteome-v50.basicPCnr.642contams.fasta --database GENCODE \
    --organism "Homo sapiens" --gencode-entrez gencode.v50.metadata.EntrezGene.gz \
    --gencode-gtf gencode.v50.annotation.gtf.gz --gencode-translations gencode.v50.pc_translations.fa.gz \
    --gene-info Homo_sapiens.gene_info.gz --out gencode_human_v50
```

`--mapping-tsv` (columns `protein_id`, `gene_symbol`, `entrez_id`) can be used for any release for which a
mapping table is at hand (for example exported from an OrgDb); for RefSeq it is used after the GFF3.
`--contaminants` takes the FASTA of the contaminants that were added to the database, and `--taxon-id` the NCBI
taxon of a species other than human, rat or mouse. Contaminants are entries whose ID contains `contaminant` in
any case (PlexedPiper's rule) or starts with `CON__`, entries of the `--contaminants` FASTA, GENCODE entries
without an ENSP ID, UniProt entries with an `OX=` (or, without `OX=`, an `OS=`) of another species or with
neither, and RefSeq entries with an `[organism]` of another species. The builder stops if fewer than half of the
FASTA entries have the format of `--database`. When a protein has several gene IDs, the one
whose NCBI symbol equals the protein's symbol is kept, then a protein-coding one, then the smallest number; the
manifest counts these cases.

## In the WDL

`scripts/create_config_msgfplus.py` writes configs that run plexquant in `wrapper_pp` for TMT experiments: give
`--plexquant_bundle gs://.../name` (the bundle of the FASTA, without its endings) and `--plexquant_image
plexquant:v0.2`, or `--use_plexedpiper` to write a PlexedPiper config exactly as before. A plexquant config
has four more lines than a PlexedPiper one: `use_plexquant = true`, `db_bundle_manifest`, `db_bundle_table`, and
`wrapper_docker` set to the plexquant image.

`wdl/proteomics_msgfplus.wdl` runs PlexedPiper when a config has no `use_plexquant` (every config written before
plexquant), so older configs give the same results as before. With `use_plexquant = true`, `wrapper_pp` also
copies PHRP's ModSummary files into `final_output_phrp` (and so into its archive), and stops at the first failed
command. The run manifest and the report are the task outputs `run_manifest` and `pipeline_report` (empty lists
for PlexedPiper runs), which `copy_pipeline_results.py` copies. `min_annotation` can lower the 0.9 threshold
for a database with less annotation.
With call caching, an older job can be submitted again with these four lines added to rerun only this step.

Image: `dockerfiles/Dockerfile.plexquant` (Python 3.12 slim, numpy and polars pinned in `requirements.txt`).

## Tests

```
pip install -r scripts/plexquant/requirements.txt pytest
python -m pytest tests/
```

`tests/test_fdr.py` checks both threshold searches against brute-force enumeration; `tests/test_steps.py` covers
the other steps with the edge cases of plan R6. `tests/baseline/` holds the tools used to compare with PlexedPiper
0.4.1: `pp041_harness.R` (runs PlexedPiper's steps in the production image and records the thresholds it chose),
`compare_tables.py` (compares two tables by key and value) and `verify_search.py` (checks the threshold search
against a full sweep on real data).
