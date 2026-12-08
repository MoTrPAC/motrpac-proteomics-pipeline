#!/usr/bin/env Rscript
# Baseline harness for PlexedPiper 0.4.1 (plan R8).
#
# It runs the steps of run_plexedpiper() 0.4.1 one by one, with the same
# functions, inside the production image plexedpiper:v0.4.1, and records what
# PlexedPiper does not write: the FDR filters it chose (with T and D) and the
# PSM table after each step. plexquant can then be run with the same filters
# (--fixed-filters) to check every step except the random threshold search.
#
# Differences from run_plexedpiper() 0.4.1, all on purpose:
#   - set.seed(--seed) before the run, so that a run can be repeated;
#   - fetch_conversion_table() is replaced by a stub that returns no rows, so
#     nothing is downloaded and gene_symbol/entrez_id stay empty (annotation is
#     compared separately);
#   - extra files are written (filters, PSM tables, session info).
#
# Usage (inside the image; same option letters as pp.R):
#   Rscript pp041_harness.R -p ac -i phrp -a ascore -j masic -f db.fasta \
#     -d RefSeq -s study_design -c "Rattus norvegicus" -g prior.txt \
#     -u false -r true -o out --seed 1

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(data.table)
  library(purrr)
  library(PlexedPiper)
  library(MSnID)
})

option_list <- list(
  make_option(c("-p", "--assay"), type = "character"),
  make_option(c("-i", "--phrp"), type = "character"),
  make_option(c("-b", "--phrp2"), type = "character"),
  make_option(c("-j", "--masic"), type = "character"),
  make_option(c("-e", "--masic2"), type = "character"),
  make_option(c("-a", "--ascore"), type = "character"),
  make_option(c("-k", "--ascore2"), type = "character"),
  make_option(c("-f", "--fasta"), type = "character"),
  make_option(c("-s", "--study"), type = "character"),
  make_option(c("-c", "--species"), type = "character"),
  make_option(c("-d", "--db"), type = "character"),
  make_option(c("-g", "--prior"), type = "character", default = "no-prior"),
  make_option(c("-u", "--unique"), type = "character", default = "false"),
  make_option(c("-r", "--refine"), type = "character", default = "true"),
  make_option(c("-o", "--out"), type = "character"),
  make_option("--seed", type = "integer", default = 1L),
  make_option("--write-psms", type = "character", default = "true")
)
opt <- parse_args(OptionParser(option_list = option_list))
as_flag <- function(x) toupper(x) %in% c("TRUE", "T")

proteomics <- tolower(opt$assay)
annotation <- toupper(opt$db)
species <- opt$species
fasta_file <- opt$fasta
unique_only <- as_flag(opt$unique)
refine_prior <- as_flag(opt$refine)
out_dir <- opt$out
write_psms <- as_flag(opt$`write-psms`)
msgf_folders <- c(opt$phrp, opt$phrp2)
masic_folders <- c(opt$masic, opt$masic2)
ascore_folders <- c(opt$ascore, opt$ascore2)
global_results <- if (is.null(opt$prior) || opt$prior == "no-prior") NULL else opt$prior
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(opt$seed)
t_start <- Sys.time()

# ---- Stub for the run-time annotation download --------------------------------
stub_conversion <- function(organism_name, from, to, ...) {
  cols <- unique(c(from, to))
  out <- as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols),
                       stringsAsFactors = FALSE)
  out
}
for (ns_env in list(asNamespace("MSnID"), parent.env(asNamespace("PlexedPiper")))) {
  if (exists("fetch_conversion_table", envir = ns_env, inherits = FALSE)) {
    unlockBinding("fetch_conversion_table", ns_env)
    assign("fetch_conversion_table", stub_conversion, envir = ns_env)
    lockBinding("fetch_conversion_table", ns_env)
  }
}

# ---- Recording helpers ----------------------------------------------------------
filters_log <- list()
steps_log <- list()
# msnid@psms is the data.table itself: no copy (psms(msnid) copies it to a data.frame).
record_step <- function(step, msnid) {
  p <- msnid@psms
  steps_log[[length(steps_log) + 1]] <<- data.frame(
    step = step, rows = nrow(p),
    psms = uniqueN(p, by = c("Dataset", "Scan", "peptide")),
    peptides = uniqueN(p$peptide),
    accessions = uniqueN(p$accession),
    decoy_rows = sum(p$isDecoy), stringsAsFactors = FALSE)
  message(sprintf("[harness] %-22s rows=%d", step, nrow(p)))
  invisible(gc(verbose = FALSE))
}
write_psms_table <- function(step, msnid, cols) {
  if (!write_psms) return(invisible(NULL))
  p <- msnid@psms
  cols <- intersect(cols, names(p))
  fwrite(unique(p[, ..cols]), file.path(out_dir, paste0("psms_", step, ".tsv.gz")),
         sep = "\t", na = "NA", quote = FALSE)
}
fmt17 <- function(x) sprintf("%.17g", x)

# Same as PlexedPiper::filter_msgf_data(), but also returns the filters.
filter_msgf_data_rec <- function(msnid, level, fdr.max = 0.01,
                                 n.iter.grid = 500, n.iter.nm = 100) {
  keep_cols <- c(level, "isDecoy")
  if (level == "accession") {
    suppressMessages(msnid_small <- MSnID())
    keep_cols <- c(keep_cols, "peptides_per_1000aa")
    msnid_small@psms <- unique(msnid@psms[, keep_cols, with = FALSE])
    filtObj <- MSnIDFilter(msnid_small)
    filtObj$peptides_per_1000aa <- list(comparison = ">", threshold = 1)
    method <- "SANN"
  } else {
    msnid$msmsScore <- -log10(msnid$PepQValue)
    msnid$absParentMassErrorPPM <- abs(mass_measurement_error(msnid))
    suppressMessages(msnid_small <- MSnID())
    keep_cols <- c(keep_cols, "msmsScore", "absParentMassErrorPPM")
    msnid_small@psms <- unique(msnid@psms[, keep_cols, with = FALSE])
    filtObj <- MSnIDFilter(msnid_small)
    filtObj$absParentMassErrorPPM <- list(comparison = "<", threshold = 10)
    filtObj$msmsScore <- list(comparison = ">", threshold = 2)
    method <- "Nelder-Mead"
  }
  filtObj.grid <- optimize_filter(filtObj, msnid_small, fdr.max = fdr.max,
                                  method = "Grid", level = level, n.iter = n.iter.grid)
  filtObj.nm <- optimize_filter(filtObj.grid, msnid_small, fdr.max = fdr.max,
                                method = method, level = level, n.iter = n.iter.nm)
  for (stage in c("start", "grid", "final")) {
    f <- switch(stage, start = filtObj, grid = filtObj.grid, final = filtObj.nm)
    q <- evaluate_filter(msnid_small, f, level = level)
    thr <- sapply(f@filterList, `[[`, "threshold")
    filters_log[[length(filters_log) + 1]] <<- data.frame(
      level = level, stage = stage, filter_string = as(f, "character"),
      thresholds = paste(paste0(names(thr), "=", fmt17(thr)), collapse = ";"),
      n = q[1, "n"], fdr = fmt17(q[1, "fdr"]), stringsAsFactors = FALSE)
  }
  apply_filter(msnid, filtObj.nm)
}

# ---- run_plexedpiper() 0.4.1, step by step --------------------------------------
study_design <- read_study_design(opt$study)
suppressMessages(msnid <- MSnID())
psms(msnid) <- map(msgf_folders, function(f) psms(read_msgf_data(f))) %>%
  rbindlist(fill = TRUE)
record_step("read", msnid)

if (proteomics != "pr") {
  ascore <- map(ascore_folders, read_AScore_results) %>% rbindlist(fill = TRUE)
}
masic_data <- map(masic_folders, function(masic_folder) {
  read_masic_data(masic_folder, interference_score = TRUE) %>%
    filter_masic_data(0.5, 0)
})
for (i in seq_along(masic_data)) {
  fwrite(data.frame(batch = i, rows = nrow(masic_data[[i]])),
         file.path(out_dir, "masic_rows.tsv"), sep = "\t", append = i > 1)
}

fst <- Biostrings::readAAStringSet(fasta_file)
names(fst) <- sub(" .*", "", names(fst))

if (proteomics == "pr") {
  msnid <- correct_peak_selection(msnid)
} else {
  msnid <- best_PTM_location_by_ascore(msnid, ascore)
  record_step("ascore_join", msnid)
  if (proteomics == "ph") {
    reg.expr <- "grepl('\\\\*', peptide)"
  } else if (proteomics == "ac") {
    reg.expr <- "grepl('#', peptide)"
  } else if (proteomics == "ub") {
    msnid$peptide <- gsub("@", "#", msnid$peptide)
    reg.expr <- "grepl('#', peptide)"
  }
  msnid <- apply_filter(msnid, reg.expr)
  record_step("ptm_filter", msnid)
}

msnid <- filter_msgf_data_rec(msnid, level = "peptide", fdr.max = 0.01)
record_step("peptide_fdr", msnid)
write_psms_table("peptide_fdr", msnid, c("Dataset", "Scan", "peptide", "accession", "isDecoy"))

if (proteomics == "pr") {
  msnid <- compute_num_peptides_per_1000aa(msnid, path_to_FASTA = fasta_file)
  msnid <- filter_msgf_data_rec(msnid, level = "accession", fdr.max = 0.01)
  record_step("protein_fdr", msnid)
}

msnid <- apply_filter(msnid, "!isDecoy")
record_step("remove_decoys", msnid)

if (annotation == "GENCODE") {
  pttrn <- "(ENSP[^\\|]+).*"
  unique_ids <- data.frame(id_orig = names(fst)) %>%
    mutate(id_new = sub(pttrn, "\\1", id_orig), duped = duplicated(id_new)) %>%
    filter(!duped) %>% pull(id_orig)
  msnid <- apply_filter(msnid, "accession %in% unique_ids")
  msnid$accession <- sub(pttrn, "\\1", msnid$accession)
  fst <- fst[names(fst) %in% unique_ids]
  names(fst) <- sub(pttrn, "\\1", names(fst))
  if (anyDuplicated(names(fst)) != 0) stop("Duplicate FASTA entry names!")
} else if (annotation == "UNIPROT") {
  pttrn <- "((sp|tr)\\|)?([^\\|]*)(.*)?"
  msnid$accession <- sub(pttrn, "\\3", msnid$accession)
  names(fst) <- sub(pttrn, "\\3", names(fst))
}
record_step("id_rule", msnid)

msnid <- PlexedPiper:::assess_redundant_protein_matches(msnid, collapse = ",")
msnid <- PlexedPiper:::assess_noninferable_proteins(msnid, collapse = ",")

if (proteomics == "pr" || is.null(global_results)) {
  prior <- character(0)
} else {
  global_ratios <- read.table(global_results, header = TRUE, sep = "\t")
  prior <- unique(global_ratios$protein_id)
}
writeLines(as.character(prior), file.path(out_dir, "prior_as_read_by_R.txt"))

msnid <- infer_parsimonious_accessions(msnid, unique_only = unique_only,
                                       prior = prior, refine_prior = refine_prior)
record_step("inference", msnid)

if (proteomics == "pr") {
  msnid <- compute_accession_coverage(msnid, fst)
  record_step("coverage", msnid)
} else {
  mod_char <- if (proteomics == "ph") "*" else "#"
  msnid <- map_mod_sites(object = msnid, fasta = fst, accession_col = "accession",
                         peptide_mod_col = "peptide", mod_char = mod_char,
                         site_delimiter = "lower")
  msnid <- extract_sequence_window(msnid, fasta = fst)
  record_step("sites", msnid)
}
write_psms_table("final", msnid,
                 c("Dataset", "Scan", "peptide", "accession", "pepSeq", "OriginalPeptide",
                   "maxAScore", "MSGFDB_SpecEValue", "SiteID", "sequenceWindow",
                   "redundantAccessions", "noninferableProteins", "percentAACoverage"))

args <- list(msnid = msnid, fractions = study_design$fractions,
             samples = study_design$samples, references = study_design$references,
             annotation = annotation, org_name = species, fasta_file = fasta_file)
rii_fun <- if (proteomics == "pr") PlexedPiper:::make_rii_peptide_gl else PlexedPiper:::make_rii_peptide_ph
ratio_fun <- if (proteomics == "pr") PlexedPiper:::make_results_ratio_gl else PlexedPiper:::make_results_ratio_ph
results_ratio <- rii_peptide <- list()
for (i in seq_along(masic_data)) {
  args[["masic_data"]] <- masic_data[[i]]
  suppressMessages(rii_peptide[[i]] <- do.call(rii_fun, args))
  suppressMessages(results_ratio[[i]] <- do.call(ratio_fun, args))
}
rii_peptide <- purrr::reduce(rii_peptide, .f = full_join) %>%
  dplyr::select(where(~ !all(is.na(.x))))
results_ratio <- purrr::reduce(results_ratio, .f = full_join) %>%
  dplyr::select(where(~ !all(is.na(.x))))

write.table(rii_peptide, file.path(out_dir, "harness-results_RII-peptide.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(results_ratio, file.path(out_dir, "harness-results_ratio.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

fwrite(rbindlist(filters_log), file.path(out_dir, "filters.tsv"), sep = "\t", quote = FALSE)
fwrite(rbindlist(steps_log), file.path(out_dir, "steps.tsv"), sep = "\t", quote = FALSE)
writeLines(c(sprintf("seed\t%d", opt$seed),
             sprintf("elapsed_seconds\t%.1f", as.numeric(difftime(Sys.time(), t_start, units = "secs")))),
           file.path(out_dir, "run_info.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
message("[harness] done")
