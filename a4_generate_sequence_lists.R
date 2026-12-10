#!/usr/bin/env Rscript
#####################################################################################
### CapPhaser:  Generate per-locus and per-sample sequence lists                  ###
### Reads config and cleaned R objects from previous steps                        ###
### Produces:                                                                     ###
###   03_sequence_lists/loci_remapped-consensus/    <- one fasta per locus        ###
###   03_sequence_lists/samples_remapped-consensus/ <- one fasta per sample       ###
###   03_sequence_lists/loci_captus-contigs/        <- one fasta per locus        ###
###   03_sequence_lists/samples_captus-contigs/     <- one fasta per sample       ###
###                                                                               ###
#####################################################################################

if (!exists("config_file")) config_file <- "CapPhaser_config.txt"
source(config_file)

library(stringr)

data_dir         <- file.path(path_to_output_folder, "01_data")
output_Robjects  <- file.path(path_to_output_folder, "00_R_objects", name_for_dataset_optimization_subset)
output_sequences <- file.path(path_to_output_folder, paste("03_sequence_lists", name_for_dataset_optimization_subset, sep = "_"))

# ── Load cleaned objects from 1b ─────────────────────────────────────────────
outsamples_missing <- readRDS(file.path(output_Robjects, "outsamples_missing.Rds"))
outloci_missing    <- readRDS(file.path(output_Robjects, "outloci_missing.Rds"))
outloci_para_all   <- readRDS(file.path(output_Robjects, "outloci_para_all.Rds"))
outloci_para_each  <- readRDS(file.path(output_Robjects, "outloci_para_each.Rds"))
tab_snps_cl2b      <- readRDS(file.path(output_Robjects, "Table_SNPs_cleaned.Rds"))

samples <- readLines(path_to_namelist)
samples <- samples[nchar(trimws(samples)) > 0]

# loci that survived cleaning
loci_clean <- rownames(tab_snps_cl2b)

# samples that survived cleaning
samples_in <- samples[!(samples %in% outsamples_missing)]

# ── Output folders ────────────────────────────────────────────────────────────
folder4seq_consensus_loci    <- file.path(output_sequences, "loci_remapped-consensus")
folder4seq_consensus_samples <- file.path(output_sequences, "samples_remapped-consensus")
folder4seq_contig_loci       <- file.path(output_sequences, "loci_captus-contigs")
folder4seq_contig_samples    <- file.path(output_sequences, "samples_captus-contigs")

unlink(output_sequences, recursive = TRUE)
dir.create(folder4seq_consensus_loci,    recursive = TRUE, showWarnings = FALSE)
dir.create(folder4seq_consensus_samples, recursive = TRUE, showWarnings = FALSE)
dir.create(folder4seq_contig_loci,       recursive = TRUE, showWarnings = FALSE)
dir.create(folder4seq_contig_samples,    recursive = TRUE, showWarnings = FALSE)

message("Building sequence lists...")
message("  Samples included : ", length(samples_in))
message("  Loci included    : ", length(loci_clean))

# ── Helper: strip "-locus" suffix from fasta headers only ────────────────────
# never touches sequence lines, which may legitimately contain "-" as a gap character.
# uses fixed=TRUE so locus names with regex metacharacters (., (, [, etc.) are treated
# as literal text, not regex syntax.
strip_locus_suffix <- function(lines, locus) {
  is_header <- startsWith(lines, ">")
  lines[is_header] <- sub(paste0("-", locus), "", lines[is_header], fixed = TRUE)
  lines
}

# ── Precompute: for each sample, which loci should be excluded ───────────────
# (inverts outloci_para_each, which is keyed locus -> excluded samples)
excl_loci_by_sample <- setNames(vector("list", length(samples_in)), samples_in)
for (s in samples_in) excl_loci_by_sample[[s]] <- character(0)

if (length(outloci_para_each) > 0) {
  for (locus in names(outloci_para_each)) {
    excl_samples_for_locus <- names(outloci_para_each[[locus]])
    for (s in excl_samples_for_locus) {
      if (!is.null(excl_loci_by_sample[[s]])) {
        excl_loci_by_sample[[s]] <- c(excl_loci_by_sample[[s]], locus)
      }
    }
  }
}



# ── Accumulators for per-locus output (filled while looping over samples) ────
loci_out_consensus <- setNames(vector("list", length(loci_clean)), loci_clean)
loci_out_contig    <- setNames(vector("list", length(loci_clean)), loci_clean)

message("\nScanning sample directories (single pass, builds loci_* and samples_* together)...")

sample_index <- 0
for (sample in samples_in) {
  sample_index <- sample_index + 1
  
  excl_loci <- excl_loci_by_sample[[sample]]
  if (is.null(excl_loci)) excl_loci <- character(0)
  
  # ---- consensus files for this sample: one directory listing, one read per file ----
  dir_c <- file.path(data_dir, sample, "remapped_consensus")
  files_c <- list.files(dir_c, pattern = "\\.fasta$", full.names = TRUE)
  
  sample_consensus_parts <- vector("list", length(files_c))
  n_sc <- 0
  
  for (f in files_c) {
    fname <- basename(f)
    locus <- sub(paste0("^", sample, "-"), "", sub("\\.fasta$", "", fname))
    
    if (!(locus %in% loci_clean)) next          # locus not in cleaned set
    if (locus %in% excl_loci) next               # excluded for this sample (paralog)
    
    lines <- tryCatch(readLines(f), error = function(e) character(0))
    if (length(lines) == 0) next
    
    # accumulate for per-locus output (raw, will strip header suffix once per locus at write time)
    loci_out_consensus[[locus]] <- c(loci_out_consensus[[locus]], lines)
    
    # accumulate for per-sample output (headers keep "-locus" so loci stay distinguishable)
    n_sc <- n_sc + 1
    sample_consensus_parts[[n_sc]] <- lines
  }
  
  if (n_sc > 0) {
    writeLines(unlist(sample_consensus_parts[seq_len(n_sc)], use.names = FALSE),
               file.path(folder4seq_consensus_samples, paste0(sample, "_remapped-consensus.fasta")))
  }
  
  # ---- captus contig files for this sample ----
  dir_g <- file.path(data_dir, sample, "captus_sequences")
  files_g <- list.files(dir_g, pattern = "\\.fasta$", full.names = TRUE)
  
  sample_contig_parts <- vector("list", length(files_g))
  n_sg <- 0
  
  for (f in files_g) {
    fname <- basename(f)
    locus <- sub(paste0("^", sample, "-"), "", sub("\\.fasta$", "", fname))
    
    if (!(locus %in% loci_clean)) next
    if (locus %in% excl_loci) next
    
    lines <- tryCatch(readLines(f), error = function(e) character(0))
    if (length(lines) == 0) next
    
    loci_out_contig[[locus]] <- c(loci_out_contig[[locus]], lines)
    
    n_sg <- n_sg + 1
    sample_contig_parts[[n_sg]] <- lines
  }
  
  if (n_sg > 0) {
    writeLines(unlist(sample_contig_parts[seq_len(n_sg)], use.names = FALSE),
               file.path(folder4seq_contig_samples, paste0(sample, "_captus-contig.fasta")))
  }
  
  if (sample_index %% 20 == 0) {
    message("  ", sample_index, " / ", length(samples_in), " samples scanned")
  }
}

message("\nWriting loci_remapped-consensus/ and loci_captus-contigs/ ...")

for (locus in loci_clean) {
  
  out_c <- loci_out_consensus[[locus]]
  if (length(out_c) > 0) {
    out_c <- strip_locus_suffix(out_c, locus)
    writeLines(out_c, file.path(folder4seq_consensus_loci, paste0(locus, "_remapped-consensus.fasta")))
  }
  
  out_g <- loci_out_contig[[locus]]
  if (length(out_g) > 0) {
    out_g <- strip_locus_suffix(out_g, locus)
    writeLines(out_g, file.path(folder4seq_contig_loci, paste0(locus, "_captus-contig.fasta")))
  }
}

message("\nDone. Sequence lists written to: ", output_sequences)