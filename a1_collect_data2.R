#!/usr/bin/env Rscript
################################################################################
### CapPhaser a1: Collect remapping output into a CapPhaser-data directory   ###
###               as subfolder 01_data/                                      ###
### Run this once after the remapping bash script has finished.              ###
### Creates:                                                                 ###
###  <output_folder>/01_data/<sample>/remapped_consensus/ <- per-locus FASTA ###
###  <output_folder>/01_data/<sample>/captus_sequences/   <- per-locus FASTA ###
###                                                                          ###
### Files are named <sample>-<locus>.fasta and headers rewritten to match.   ###
### Collects ONE gene region per run (set via gene_region in the config).    ###
################################################################################

if (!exists("config_file")) config_file <- "CapPhaser_config.txt"
source(config_file)

subfolder <- switch(captus_sequence_type,
                    "1" = "01_coding_NUC", "01_coding_NUC" = "01_coding_NUC",
                    "2" = "02_coding_PTD", "02_coding_PTD" = "02_coding_PTD",
                    "3" = "03_coding_MIT", "03_coding_MIT" = "03_coding_MIT",
                    "4" = "04_misc_DNA",   "04_misc_DNA"   = "04_misc_DNA",
                    "5" = "05_clusters",   "05_clusters"   = "05_clusters",
                    stop("Unknown captus_sequence_type: '", captus_sequence_type,
                         "'. Use 1-5 or the full folder name e.g. '01_coding_NUC'.")
)

# ── Resolve gene region (must match the -g option used in the remapping script) ──
# Coding uses bare filenames; genes/genes_flanked carry a region tag in the name.
if (!exists("gene_region")) gene_region <- "c"
region_tag <- switch(as.character(gene_region),
                     "c" = "",  "coding" = "",
                     "g" = "genes", "genes" = "genes",
                     "gf" = "genes_flanked", "genes_flanked" = "genes_flanked",
                     stop("Unknown gene_region: '", gene_region,
                          "'. Use c/coding, g/genes, or gf/genes_flanked.")
)
region_label <- if (nchar(region_tag)) region_tag else "coding"

# Deterministic filenames written by remap_captus_reads.sh:
#   coding        -> <sample>_bwa_consensus.fasta   / <sample>_capseq.fasta
#   genes         -> <sample>_genes_bwa_consensus.fasta / <sample>_genes_capseq.fasta
#   genes_flanked -> <sample>_genes_flanked_bwa_consensus.fasta / ..._genes_flanked_capseq.fasta

sample_base <- function(sample) {
  if (nchar(region_tag)) paste0(sample, "_", region_tag) else sample
}

find_consensus <- function(sample_remap_dir, subfolder, sample) {
  f <- file.path(sample_remap_dir, subfolder,
                 paste0(sample_base(sample), "_bwa_consensus.fasta"))
  if (file.exists(f)) f else NULL
}

find_capseq <- function(sample_remap_dir, subfolder, sample) {
  f <- file.path(sample_remap_dir, subfolder,
                 paste0(sample_base(sample), "_capseq.fasta"))
  if (file.exists(f)) f else NULL
}

# Extract just the locus name.
extract_locus <- function(header_line, sample) {
  raw <- sub("^>", "", header_line)
  # If it contains space/annotations, strip them
  raw <- trimws(sub(" .*", "", raw))
  # Try stripping sample name prefix if present
  if (grepl(paste0("^", sample, "-"), raw)) {
    return(sub(paste0("^", sample, "-"), "", raw))
  }
  if (grepl(paste0("^", sample, "__"), raw)) {
    return(sub(paste0("^", sample, "__"), "", raw))
  }
  # If it's just the plain locus name (like your data), return it directly
  return(raw)
}


# Remove all N/n characters from the sequence body (keeps header untouched)
strip_Ns <- function(seq_lines) {
  header <- seq_lines[1]
  seq    <- paste(seq_lines[-1], collapse = "")
  seq    <- gsub("[Nn]", "", seq)
  c(header, seq)
}

samples  <- readLines(path_to_namelist)
samples  <- samples[nchar(trimws(samples)) > 0]
data_dir <- file.path(path_to_output_folder, "01_data")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

message("CapPhaser a1: collecting remapping output into 01_data/")
message("  Remapping folder : ", path_to_captus_remapping)
message("  Sequence type    : ", subfolder)
message("  Gene region      : ", region_label)
message("  Samples          : ", length(samples))
message("")

ok <- 0; skipped <- 0
n_total <- length(samples)
n_current <- 0

for (sample in samples) {
  n_current <- n_current + 1
  
  sample_remap_dir <- file.path(path_to_captus_remapping, sample)
  
  if (!dir.exists(sample_remap_dir)) {
    message("  [SKIP] ", sample, " — folder not found: ", sample_remap_dir)
    skipped <- skipped + 1
    next
  }
  
  cons_src   <- find_consensus(sample_remap_dir, subfolder, sample)
  capseq_src <- find_capseq(sample_remap_dir, subfolder, sample)
  
  if (is.null(cons_src)) {
    message("  [SKIP] ", sample, " — no consensus for region '", region_label,
            "' (expected ", sample_base(sample), "_bwa_consensus.fasta) in ",
            file.path(sample_remap_dir, subfolder))
    skipped <- skipped + 1
    next
  }
  if (is.null(capseq_src)) {
    message("  [SKIP] ", sample, " — no capseq for region '", region_label,
            "' (expected ", sample_base(sample), "_capseq.fasta) in ",
            file.path(sample_remap_dir, subfolder))
    skipped <- skipped + 1
    next
  }
  
  cons_dst_dir   <- file.path(data_dir, sample, "remapped_consensus")
  capseq_dst_dir <- file.path(data_dir, sample, "captus_sequences")
  dir.create(cons_dst_dir,   recursive = TRUE, showWarnings = FALSE)
  dir.create(capseq_dst_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ── Split consensus multi-FASTA into per-locus files ────────────────────────
  cons_lines <- readLines(cons_src)
  header_idx <- grep("^>", cons_lines)
  n_loci <- 0
  
  for (i in seq_along(header_idx)) {
    start     <- header_idx[i]
    end       <- if (i < length(header_idx)) header_idx[i + 1] - 1 else length(cons_lines)
    seq_lines <- cons_lines[start:end]
    
    # Skip entries that are only a header with no sequence
    if (length(seq_lines) < 2 || all(nchar(trimws(seq_lines[-1])) == 0)) next
    
    locus     <- extract_locus(seq_lines[1], sample)
    # Standardise header to ">sample-locus"
    seq_lines[1] <- paste0(">", sample, "-", locus)
    seq_lines    <- strip_Ns(seq_lines)
    writeLines(seq_lines, file.path(cons_dst_dir, paste0(sample, "-", locus, ".fasta")))
    n_loci <- n_loci + 1
  }
  
  # ── Split capseq multi-FASTA into per-locus files ───────────────────────────
  capseq_lines <- readLines(capseq_src)
  header_idx   <- grep("^>", capseq_lines)
  
  for (i in seq_along(header_idx)) {
    start     <- header_idx[i]
    end       <- if (i < length(header_idx)) header_idx[i + 1] - 1 else length(capseq_lines)
    seq_lines <- capseq_lines[start:end]
    
    if (length(seq_lines) < 2 || all(nchar(trimws(seq_lines[-1])) == 0)) next
    
    locus     <- extract_locus(seq_lines[1], sample)
    seq_lines[1] <- paste0(">", sample, "-", locus)
    seq_lines    <- strip_Ns(seq_lines)
    writeLines(seq_lines, file.path(capseq_dst_dir, paste0(sample, "-", locus, ".fasta")))
  }
  
  message("  \u2713 [", n_current, "/", n_total, "] ", sample, "  [", n_loci, " loci]")
  ok <- ok + 1
}

message("")
message("Done: ", ok, " samples collected, ", skipped, " skipped.")
message("Region: ", region_label)
message("Output: ", data_dir)
message("Next step: run a2_count_snps.R")