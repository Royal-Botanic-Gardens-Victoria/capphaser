#!/usr/bin/env Rscript
#####################################################################################
### CapPhaser a2: Count polymorphic sites in consensus sequences                  ###
### Reads config from CapPhaser_config.txt                                        ###
### Produces (in 02_assessment/ and 00_R_objects/):                               ###
###   Table_SNPs_<namelist>.csv/.Rds                                              ###
###   Table_consensus_length_<namelist>.csv/.Rds                                  ###
#####################################################################################

library(seqinr)
library(stringr)

if (!exists("config_file")) config_file <- "CapPhaser_config.txt"
source(config_file)

# ── Derive namelist ID from the namelist filename ─────────────────────────────
namelist_id <- tools::file_path_sans_ext(basename(path_to_namelist))

data_dir        <- file.path(path_to_output_folder, "01_data")
output_assess   <- file.path(path_to_output_folder, "02_assessment")
output_Robjects <- file.path(path_to_output_folder, "00_R_objects")

dir.create(output_assess,   showWarnings = FALSE, recursive = TRUE)
dir.create(output_Robjects, showWarnings = FALSE, recursive = TRUE)

message("CapPhaser a2: counting SNPs in consensus sequences")
message("  Namelist      : ", path_to_namelist, "  [id: ", namelist_id, "]")
message("  Output tables : ", output_assess)

# ── Locus names from targets file ─────────────────────────────────────────────
if (targets_file_format == "AA") {
  targets <- read.fasta(fasta_file_with_targets, seqtype = "AA",
                        as.string = TRUE, set.attributes = FALSE)
} else {
  targets <- read.fasta(fasta_file_with_targets, seqtype = "DNA",
                        as.string = TRUE, set.attributes = FALSE)
}
raw_labels <- labels(targets)

# Clean up trailing spaces/descriptions before checking structural symbols
raw_labels <- trimws(sub(" .*", "", raw_labels))

if (any(grepl("-", raw_labels))) {
  # For your file: matches everything up to the final hyphen and removes it. 
  # ">..._vittata_1-1" becomes "1"
  targets_name <- unique(gsub(".*-", "", raw_labels))
} else if (any(grepl("__", raw_labels))) {
  # Standard Captus double-underscore fallback
  targets_name <- unique(sub(".*__", "", raw_labels))
} else {
  # Absolute bare fallback if lines are already pure numbers
  targets_name <- unique(raw_labels)
}


samples <- readLines(path_to_namelist)
samples <- samples[nchar(trimws(samples)) > 0]

message("  Samples       : ", length(samples))
message("  Loci (target) : ", length(targets_name))
message("")

# ── Ambiguity counting ────────────────────────────────────────────────────────
seq_stats <- function(sequence_string) {
  seq   <- gsub("N|[?]|-", "", sequence_string)
  len   <- str_length(seq)
  ambis <- str_count(seq, "Y|K|R|S|M|y|k|r|s|m|w") +
    str_count(seq, "W|D|H|B|V|w|d|h|b|v") * 2
  c(len, ambis)
}

# ── Initialise tables ─────────────────────────────────────────────────────────
tab_snps   <- matrix(NA_real_, nrow = length(targets_name), ncol = length(samples),
                     dimnames = list(targets_name, samples))
tab_length <- matrix(NA_real_, nrow = length(targets_name), ncol = length(samples),
                     dimnames = list(targets_name, samples))

start_time <- Sys.time()
n_total    <- length(samples)
n_current  <- 0

for (sample in samples) {
  n_current <- n_current + 1
  elapsed   <- round(difftime(Sys.time(), start_time, units = "secs"), 0)
  
  sample_length <- setNames(rep(NA_real_, length(targets_name)), targets_name)
  sample_ambis  <- setNames(rep(NA_real_, length(targets_name)), targets_name)
  
  cons_dir    <- file.path(data_dir, sample, "remapped_consensus")
  locus_files <- list.files(cons_dir, pattern = "\\.fasta$", full.names = TRUE)
  
  if (length(locus_files) == 0) {
    message("  [skip] no locus files found in: ", cons_dir)
  } else {
    for (lf in locus_files) {
      if (file.info(lf)$size == 0) next
      fasta <- read.fasta(lf, as.string = TRUE, set.attributes = FALSE)
      # Files are named "<sample>-<locus>.fasta" by a1.
      # Strip sample prefix and extension: "Sample1-TT001.fasta" → "TT001"
      locus <- sub("\\.fasta$", "", sub(paste0("^", sample, "-"), "", basename(lf)))
      if (!(locus %in% targets_name)) next
      stats <- seq_stats(fasta[[1]])
      sample_length[locus] <- stats[1]
      sample_ambis[locus]  <- stats[2]
    }
  }
  
  tab_snps[, sample]   <- (sample_ambis / sample_length)[targets_name]
  tab_length[, sample] <- sample_length[targets_name]
  
  total_bp  <- sum(sample_length, na.rm = TRUE)
  mean_snps <- round(mean(sample_ambis / sample_length, na.rm = TRUE) * 100, 2)
  message("  \u2713 [", n_current, "/", n_total, "] ", sample,
          "  ", elapsed, "s",
          "  | ", total_bp, "bp",
          " | ", mean_snps, "% SNPs")
}

# ── Write output ──────────────────────────────────────────────────────────────
tab_snps_df   <- data.frame(loci = targets_name, tab_snps,   check.names = FALSE)
tab_length_df <- data.frame(loci = targets_name, tab_length, check.names = FALSE)

snps_csv   <- file.path(output_assess,   paste0("Table_SNPs_",             namelist_id, ".csv"))
length_csv <- file.path(output_assess,   paste0("Table_consensus_length_", namelist_id, ".csv"))
snps_rds   <- file.path(output_Robjects, paste0("Table_SNPs_",             namelist_id, ".Rds"))
length_rds <- file.path(output_Robjects, paste0("Table_consensus_length_", namelist_id, ".Rds"))

write.csv(tab_snps_df,   file = snps_csv,   row.names = targets_name)
write.csv(tab_length_df, file = length_csv, row.names = targets_name)
saveRDS(tab_snps_df,     file = snps_rds)
saveRDS(tab_length_df,   file = length_rds)

# Save namelist_id as metadata so downstream scripts can verify they match
saveRDS(namelist_id, file = file.path(output_Robjects, "last_a2_namelist_id.Rds"))

message("\nDone.")
message("  Tables : ", snps_csv)
message("           ", length_csv)
message("  RDS    : ", snps_rds)
message("           ", length_rds)
message("Next step: run a3_assess_dataset.R")