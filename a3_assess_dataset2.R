#!/usr/bin/env Rscript
#####################################################################################
### CapPhaser a3: Dataset assessment and optimization                             ###
### Reads config from CapPhaser_config.txt (or config_file variable)              ###
### Input : Table_SNPs_<namelist>.Rds and Table_consensus_length_<namelist>.Rds   ###
###         in 00_R_objects/ (produced by a2_count_snps.R)                        ###
### Produces: assessment plots and tables in 02_assessment<_subset>/              ###
###           cleaned R objects in 00_R_objects/<subset>/                         ###
#####################################################################################

if (!exists("config_file")) config_file <- "CapPhaser_config.txt"
source(config_file)

library(ape)

# ── Folder setup ──────────────────────────────────────────────────────────────
if (name_for_dataset_optimization_subset != "") {
  folder_subset_add <- paste0("_", name_for_dataset_optimization_subset)
} else {
  folder_subset_add <- ""
}

output_Robjects        <- file.path(path_to_output_folder, "00_R_objects")
output_Robjects_subset <- file.path(path_to_output_folder, "00_R_objects", name_for_dataset_optimization_subset)
output_assess          <- file.path(path_to_output_folder, paste0("02_assessment", folder_subset_add))

dir.create(output_assess,          showWarnings = FALSE, recursive = TRUE)
dir.create(output_Robjects_subset, showWarnings = FALSE, recursive = TRUE)

# ── Namelist check: verify a2 was run with the same namelist ──────────────────
namelist_id    <- tools::file_path_sans_ext(basename(path_to_namelist))
last_id_file   <- file.path(output_Robjects, "last_a2_namelist_id.Rds")

if (!file.exists(last_id_file)) {
  stop(
    "No a2 metadata found in: ", output_Robjects, "\n",
    "Please run a2_count_snps.R first."
  )
}
last_namelist_id <- readRDS(last_id_file)
if (last_namelist_id != namelist_id) {
  stop(
    "Namelist mismatch!\n",
    "  a3 is configured to use namelist : '", namelist_id, "'\n",
    "  a2 was last run with namelist    : '", last_namelist_id, "'\n",
    "Please rerun a2_count_snps.R with the current namelist before running a3."
  )
}

# ── Load SNP and length tables from a2 ───────────────────────────────────────
snps_rds   <- file.path(output_Robjects, paste0("Table_SNPs_",             namelist_id, ".Rds"))
length_rds <- file.path(output_Robjects, paste0("Table_consensus_length_", namelist_id, ".Rds"))

if (!file.exists(snps_rds) || !file.exists(length_rds)) {
  stop(
    "Input tables for namelist '", namelist_id, "' not found.\n",
    "Please run a2_count_snps.R first.\n",
    "Expected:\n  ", snps_rds, "\n  ", length_rds
  )
}

tab_snps_df   <- readRDS(snps_rds)
tab_length_df <- readRDS(length_rds)

# Strip loci column → pure numeric matrices with row names = loci
rownames(tab_snps_df)   <- tab_snps_df[, 1]
rownames(tab_length_df) <- tab_length_df[, 1]
tab_snps   <- as.matrix(tab_snps_df[,   -1])
tab_length <- as.matrix(tab_length_df[, -1])
loci       <- t(tab_snps)

message("CapPhaser a3: dataset assessment and optimization")
message("  Namelist        : ", path_to_namelist, "  [id: ", namelist_id, "]")
message("  Subset          : '", name_for_dataset_optimization_subset, "'")
message("  Output          : ", output_assess)
message("")

# Copy config into the assessment folder for reference
file.copy(from = config_file, to = file.path(output_assess, "0_used_config_file.txt"),
          overwrite = TRUE)

##########################################################
### Step 1: Reducing missing data                       ###
##########################################################

nloci   <- ncol(loci)
nsamples <- nrow(loci)

failed_loci    <- which(colSums(is.na(loci))    == nrow(loci))
failed_samples <- which(colSums(is.na(tab_snps)) == nrow(tab_snps))

# per locus: proportion of samples recovered
seq_per_locus      <- colSums(!is.na(loci))
seq_per_locus_prop <- seq_per_locus / nsamples

# per sample: proportion of loci recovered
seq_per_sample      <- rowSums(!is.na(loci))
seq_per_sample_prop <- seq_per_sample / nloci

# target sequence length proportions
if (targets_file_format == "AA") {
  targets_length_all <- lengths(read.FASTA(fasta_file_with_targets, type = "AA")) * 3
} else {
  targets_length_all <- lengths(read.FASTA(fasta_file_with_targets))
}

#########new block##################################
# Clean up extra descriptions first
clean_names <- gsub(" .*", "", names(targets_length_all))

if (any(grepl("-", clean_names))) {
  gene_names <- unique(gsub(".*-", "", clean_names))
} else if (any(grepl("__", clean_names))) {
  gene_names <- unique(sub(".*__", "", clean_names))
} else {
  gene_names <- unique(clean_names)
}

# Fix: Dynamically match lengths using explicit character array indexes
max_target_length <- sapply(gene_names, function(g) {
  # Standardize all reference variant names to bare locus numbers
  variant_loci <- gsub(".*-", "", gsub(".*__", "", clean_names))
  idx <- which(variant_loci == as.character(g))
  if (length(idx) == 0) {
    idx <- grep(paste0("\\b", g, "\\b"), names(targets_length_all))
  }
  max(targets_length_all[idx])
})
names(max_target_length) <- as.character(gene_names)

# Ensure every lookup coordinate exactly aligns with the SNP table matrix index rows
missing_loci <- setdiff(rownames(tab_snps), names(max_target_length))
if (length(missing_loci) > 0) {
  # Safe fallback: if a locus isn't mapped, assign it the overall median length
  fallback_val <- median(max_target_length, na.rm = TRUE)
  extra_lengths <- setNames(rep(fallback_val, length(missing_loci)), missing_loci)
  max_target_length <- c(max_target_length, extra_lengths)
}

################################################

comb_target_length <- sum(max_target_length)
 
comb_seq_length_samples      <- colSums(tab_length, na.rm = TRUE)

prop_target_length_per_sample <- comb_seq_length_samples / comb_target_length

mean_seq_length_loci          <- rowMeans(tab_length, na.rm = TRUE)
prop_target_length_per_locus  <- mean_seq_length_loci / max_target_length[rownames(tab_snps)]

# Apply thresholds from config
outsamples_missing_loci   <- seq_per_sample_prop[seq_per_sample_prop   < remove_samples_with_less_than_this_propotion_of_loci_recovered]
outsamples_missing_target <- prop_target_length_per_sample[prop_target_length_per_sample < remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered]
outsamples_missing        <- unique(names(c(outsamples_missing_loci, outsamples_missing_target)))

outloci_missing_samples <- seq_per_locus_prop[!is.na(seq_per_locus_prop) & (seq_per_locus_prop < remove_loci_with_less_than_this_propotion_of_samples_recovered)]

valid_target_idx <- !is.na(prop_target_length_per_locus) & (prop_target_length_per_locus < remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered)
outloci_missing_target  <- prop_target_length_per_locus[valid_target_idx]

outloci_missing <- unique(names(c(outloci_missing_samples, outloci_missing_target)))
outloci_missing <- outloci_missing[!is.na(outloci_missing) & outloci_missing != ""]

# Clean table
tab_snps_cl1 <- tab_snps
if (length(outsamples_missing) > 0)
  tab_snps_cl1 <- tab_snps_cl1[, !(colnames(tab_snps_cl1) %in% outsamples_missing), drop = FALSE]
if (length(outloci_missing) > 0)
  tab_snps_cl1 <- tab_snps_cl1[!(rownames(tab_snps_cl1) %in% outloci_missing), , drop = FALSE]
loci_cl1 <- t(tab_snps_cl1)

# ── Graphics ──────────────────────────────────────────────────────────────────
for (i in 1:2) {
  if (i == 1) {
    pdf(file.path(output_assess, paste0("1_Data_recovered_overview", folder_subset_add, ".pdf")),
        width = 11, height = 7)
  } else {
    png(file.path(output_assess, paste0("1_Data_recovered_overview", folder_subset_add, ".png")),
        width = 1400, height = 1000)
    par(cex.axis = 2, cex.lab = 2, cex.main = 2)
  }
  par(mfrow = c(2, 3))
  
  boxplot(seq_per_sample_prop,
          main = paste("Samples: prop. of", nloci, "loci recovered"),
          xlab = paste0("mean:", round(mean(seq_per_sample_prop, na.rm = TRUE), 2),
                        " | median:", round(median(seq_per_sample_prop, na.rm = TRUE), 2),
                        " | threshold:", remove_samples_with_less_than_this_propotion_of_loci_recovered,
                        " (", length(outsamples_missing_loci), " out)"))
  abline(h = remove_samples_with_less_than_this_propotion_of_loci_recovered, lty = 2, col = "red")
  
  boxplot(prop_target_length_per_sample,
          main = "Samples: prop. of target sequence length recovered",
          xlab = paste0("mean:", round(mean(prop_target_length_per_sample, na.rm = TRUE), 2),
                        " | median:", round(median(prop_target_length_per_sample, na.rm = TRUE), 2),
                        " | threshold:", remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered,
                        " (", length(outsamples_missing_target), " out)"))
  abline(h = remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered, lty = 2, col = "red")
  
  plot(prop_target_length_per_sample, seq_per_sample_prop,
       main = "Prop. of loci vs\n prop. of target length",
       xlab = "Prop. of target length", ylab = "Prop. of loci")
  abline(h = remove_samples_with_less_than_this_propotion_of_loci_recovered,          lty = 2, col = "red")
  abline(v = remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered, lty = 2, col = "red")
  
  boxplot(seq_per_locus_prop,
          main = paste("Loci: prop. of", nsamples, "samples recovered"),
          xlab = paste0("mean:", round(mean(seq_per_locus_prop, na.rm = TRUE), 2),
                        " | median:", round(median(seq_per_locus_prop, na.rm = TRUE), 2),
                        " | threshold:", remove_loci_with_less_than_this_propotion_of_samples_recovered,
                        " (", length(outloci_missing_samples), " out)"))
  abline(h = remove_loci_with_less_than_this_propotion_of_samples_recovered, lty = 2, col = "red")
  
  boxplot(prop_target_length_per_locus,
          main = "Loci: prop. of target sequence length recovered",
          xlab = paste0("mean:", round(mean(prop_target_length_per_locus, na.rm = TRUE), 2),
                        " | median:", round(median(prop_target_length_per_locus, na.rm = TRUE), 2),
                        " | threshold:", remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered,
                        " (", length(outloci_missing_target), " out)"))
  abline(h = remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered, lty = 2, col = "red")
  
  plot(prop_target_length_per_locus, seq_per_locus_prop,
       main = "Prop. of samples vs\n prop. of target length",
       xlab = "Prop. of target length", ylab = "Prop. of samples")
  abline(h = remove_loci_with_less_than_this_propotion_of_samples_recovered,           lty = 2, col = "red")
  abline(v = remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered, lty = 2, col = "red")
  
  dev.off()
}

# ── Tables ────────────────────────────────────────────────────────────────────
tab_seq_per_sample <- cbind(seq_per_sample, round(seq_per_sample_prop, 3),
                            round(prop_target_length_per_sample, 3))
colnames(tab_seq_per_sample) <- c("No. loci", "Prop. of loci", "Prop. of target length")
write.csv(tab_seq_per_sample,
          file.path(output_assess, paste0("1_Data_recovered_per_sample", folder_subset_add, ".csv")))

tab_seq_per_locus <- cbind(seq_per_locus, round(seq_per_locus_prop, 3),
                           round(prop_target_length_per_locus, 3))
colnames(tab_seq_per_locus) <- c("No. samples", "Prop. of samples", "Prop. of target length")
write.csv(tab_seq_per_locus,
          file.path(output_assess, paste0("1_Data_recovered_per_locus", folder_subset_add, ".csv")))

# ── Summary text ──────────────────────────────────────────────────────────────
summary_file <- file.path(output_assess, paste0("1_Summary_missing_data", folder_subset_add, ".txt"))
cat(file = summary_file, "Dataset optimisation: Samples and loci removed to reduce missing data\n")
cat(file = summary_file, append = TRUE,
    "\n", length(failed_samples), " samples failed completely:\n", paste(names(failed_samples)), "\n")
cat(file = summary_file, append = TRUE,
    "\n", length(outsamples_missing_loci), " samples below loci threshold (",
    remove_samples_with_less_than_this_propotion_of_loci_recovered, "):\n",
    paste(names(outsamples_missing_loci), "\t", round(outsamples_missing_loci, 3), "\n"))
cat(file = summary_file, append = TRUE,
    "\n", length(outsamples_missing_target), " samples below target length threshold (",
    remove_samples_with_less_than_this_propotion_of_target_sequence_length_recovered, "):\n",
    paste(names(outsamples_missing_target), "\t", round(outsamples_missing_target, 3), "\n"))
cat(file = summary_file, append = TRUE,
    "\nIn total ", length(outsamples_missing), " samples removed:\n", paste(outsamples_missing, "\n"))
cat(file = summary_file, append = TRUE,
    "\n", length(failed_loci), " loci failed completely:\n", paste(names(failed_loci)), "\n")
cat(file = summary_file, append = TRUE,
    "\n", length(outloci_missing_samples), " loci below samples threshold (",
    remove_loci_with_less_than_this_propotion_of_samples_recovered, "):\n",
    paste(names(outloci_missing_samples), "\t", round(outloci_missing_samples, 3), "\n"))
clean_target_out_names <- names(outloci_missing_target)[!is.na(names(outloci_missing_target)) & names(outloci_missing_target) != ""]
clean_target_out_vals  <- outloci_missing_target[!is.na(names(outloci_missing_target)) & names(outloci_missing_target) != ""]

cat(file = summary_file, append = TRUE,
    "\n", length(clean_target_out_names), " loci below target length threshold (",
    remove_loci_with_less_than_this_propotion_of_target_sequence_length_recovered, "):\n",
    if(length(clean_target_out_names) > 0) paste(clean_target_out_names, "\t", round(clean_target_out_vals, 3), "\n") else "None\n")

cat(file = summary_file, append = TRUE,
    "\nIn total ", length(outloci_missing), " loci removed:\n", paste(outloci_missing, "\n"))

message("Step 1: ", length(outsamples_missing), " samples and ", length(outloci_missing), " loci removed for missing data.")

##########################################################
### Step 2: Removing paralogs                           ###
##########################################################

### 2a) Loci with unusually high mean SNP proportion across all samples ────────
loci_cl1_colmeans      <- colMeans(loci_cl1, na.rm = TRUE)
nloci_cl1              <- ncol(loci_cl1)
nsamples_cl1           <- nrow(loci_cl1)

if (length(remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs) != 1 ||
    remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs == "none") {
  outloci_para_all       <- vector()
  outloci_para_all_values <- vector()
  threshold_value        <- 1
  
} else if (remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs == "outliers") {
  threshold_value        <- 1.5 * IQR(loci_cl1_colmeans, na.rm = TRUE) +
    quantile(loci_cl1_colmeans, na.rm = TRUE)[4]
  outloci_para_all_values <- loci_cl1_colmeans[loci_cl1_colmeans > threshold_value]
  outloci_para_all       <- names(outloci_para_all_values)
  
} else if (remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs == "file") {
  if (!file.exists(file_with_putative_paralogs_to_remove_for_all_samples)) {
    warning("File with putative paralogs not found: ", file_with_putative_paralogs_to_remove_for_all_samples)
    outloci_para_all       <- vector()
    outloci_para_all_values <- vector()
    threshold_value        <- 1
  } else {
    outloci_para_all        <- readLines(file_with_putative_paralogs_to_remove_for_all_samples)
    outloci_para_all_values <- loci_cl1_colmeans[names(loci_cl1_colmeans) %in% outloci_para_all]
    threshold_value         <- NULL
  }
  
} else {
  threshold_value        <- as.numeric(remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs)
  outloci_para_all_values <- loci_cl1_colmeans[loci_cl1_colmeans > threshold_value]
  outloci_para_all       <- names(outloci_para_all_values)
}

# Graphics
colour_outparaall <- rep("black", nloci_cl1)
colour_outparaall[colnames(loci_cl1[, order(loci_cl1_colmeans)]) %in% outloci_para_all] <- "red"

for (i in 1:2) {
  if (i == 1) {
    pdf(file.path(output_assess, paste0("2a_Paralogs_for_all_samples", folder_subset_add, ".pdf")),
        width = 11, height = 7)
  } else {
    png(file.path(output_assess, paste0("2a_Paralogs_for_all_samples", folder_subset_add, ".png")),
        width = 1400, height = 1000)
    par(cex.axis = 2, cex.lab = 2, cex.main = 2)
  }
  layout(matrix(c(1, 2), 2, 2, byrow = TRUE), widths = c(5, 1))
  barplot(sort(loci_cl1_colmeans), col = colour_outparaall, border = NA, las = 2,
          main = paste0("Mean % SNPs across samples (n=", nsamples_cl1,
                        ") for each locus (n=", nloci_cl1, ")"))
  if (!is.null(threshold_value) && length(threshold_value) > 0 &&
      remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs != "file")
    abline(h = threshold_value, col = "red", lty = 2)
  boxplot(loci_cl1_colmeans, las = 2)
  if (!is.null(threshold_value) && length(threshold_value) > 0 &&
      remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs != "file")
    abline(h = threshold_value, col = "red", lty = 2)
  dev.off()
}

# Remove marked loci
if (length(outloci_para_all) == 0) {
  tab_snps_cl2a <- tab_snps_cl1
} else {
  tab_snps_cl2a <- tab_snps_cl1[!(rownames(tab_snps_cl1) %in% outloci_para_all), , drop = FALSE]
}

message("Step 2a: ", length(outloci_para_all), " loci removed as paralogs across all samples.")

### 2b) Per-sample paralog removal ───────────────────────────────────────────
tab_snps_cl2b       <- tab_snps_cl2a
tab_snps_cl2a_nozero <- tab_snps_cl2a
tab_snps_cl2a_nozero[tab_snps_cl2a_nozero == 0] <- NA
tab_snps_cl2b_nozero <- tab_snps_cl2a_nozero

outloci_para_each  <- setNames(vector("list", ncol(tab_snps_cl2a)), colnames(tab_snps_cl2a))
threshold_para_each <- outloci_para_each

if (remove_outlier_loci_for_each_sample == "yes") {
  for (i in seq_len(ncol(tab_snps_cl2a))) {
    col_vals    <- tab_snps_cl2a_nozero[, i]
    threshold_i <- 1.5 * IQR(col_vals, na.rm = TRUE) + quantile(col_vals, na.rm = TRUE)[4]
    outlier_loci_i <- col_vals[!is.na(col_vals) & col_vals > threshold_i]
    outloci_para_each[[i]]  <- outlier_loci_i
    threshold_para_each[[i]] <- threshold_i
    tab_snps_cl2b[names(outlier_loci_i), i]      <- NA
    tab_snps_cl2b_nozero[names(outlier_loci_i), i] <- NA
  }
  outliers_color <- "red"
  message("Step 2b: per-sample paralog removal done.")
} else {
  outliers_color <- "black"
  message("Step 2b: per-sample paralog removal skipped.")
}

tab_length_cl2b <- tab_length[
  rownames(tab_length) %in% rownames(tab_snps_cl2b),
  colnames(tab_length) %in% colnames(tab_snps_cl2b),
  drop = FALSE
]

# Graphics 2b
for (i in 1:2) {
  if (i == 1) {
    pdf(file.path(output_assess, paste0("2b_Paralogs_for_each_sample", folder_subset_add, ".pdf")),
        width = 10, height = 14)
  } else {
    png(file.path(output_assess, paste0("2b_Paralogs_for_each_sample", folder_subset_add, ".png")),
        width = 1000, height = 1400)
  }
  par(mfrow = c(1, 1))
  boxplot(as.data.frame(tab_snps_cl2a_nozero[, order(colMeans(tab_snps_cl2a_nozero, na.rm = TRUE))]),
          horizontal = TRUE, las = 1, yaxt = "n",
          main = "Proportions of SNPs for all loci per sample\n(only loci with any SNPs)",
          ylab = "Samples", xlab = "Proportion of SNPs",
          col = "grey", pars = list(outcol = outliers_color), outpch = 20)
  dev.off()
}

# Summary text 2
cl2b_file <- file.path(output_assess, paste0("2_Summary_Paralogs", folder_subset_add, ".txt"))
cat(file = cl2b_file, "Removal of putative paralog loci.\n")
cat(file = cl2b_file, append = TRUE, "Paralogs removed for all samples:\n")
cat(file = cl2b_file, append = TRUE,
    paste0("Setting: remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs = '",
           remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs, "'\n"))
if (remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs == "file") {
  cat(file = cl2b_file, append = TRUE,
      paste0("Loci listed in: '", file_with_putative_paralogs_to_remove_for_all_samples, "'\n"))
} else if (remove_loci_for_all_samples_with_more_than_this_mean_proportion_of_SNPs == "none") {
  cat(file = cl2b_file, append = TRUE, "None removed.\n")
} else if (length(outloci_para_all) > 0) {
  cat(file = cl2b_file, append = TRUE,
      paste0("Threshold (mean prop. SNPs): ", round(threshold_value, 5), "\n"))
}
if (length(outloci_para_all) > 0) {
  cat(file = cl2b_file, append = TRUE,
      paste0(length(outloci_para_all), " loci removed:\nlocus\tmean_prop_SNPs\n"))
  cat(file = cl2b_file, append = TRUE,
      paste(outloci_para_all, round(outloci_para_all_values, 4), sep = "\t", collapse = "\n"), "\n\n")
}

write(c(outloci_para_all, ""),
      file = file.path(output_assess, paste0("2a_List_of_paralogs_removed_for_all_samples",
                                             folder_subset_add, ".txt")))

if (remove_outlier_loci_for_each_sample == "yes") {
  cat(file = cl2b_file, append = TRUE, "Paralogs removed for each sample:\nSample\tthreshold\t#removed\tnames\n")
  for (i in seq_along(names(outloci_para_each))) {
    cat(file = cl2b_file, append = TRUE, names(outloci_para_each)[i], "\t")
    cat(file = cl2b_file, append = TRUE,
        round(threshold_para_each[[i]], 5), length(outloci_para_each[[i]]),
        paste(names(outloci_para_each[[i]]), collapse = ", "), sep = "\t")
    cat(file = cl2b_file, append = TRUE, "\n")
  }
} else {
  cat(file = cl2b_file, append = TRUE, "Per-sample paralog removal was skipped.\n")
}

# Tables
write.csv(tab_snps_cl2b,   file = file.path(output_assess, "0_Table_SNPs.csv"))
write.csv(tab_length_cl2b, file = file.path(output_assess, "0_Table_consensus_length.csv"))

# Namelist of included samples
samples_all <- readLines(path_to_namelist)
samples_all <- samples_all[nchar(trimws(samples_all)) > 0]
write(samples_all[!(samples_all %in% outsamples_missing)],
      file = file.path(output_assess, paste0("0_namelist_included_samples", folder_subset_add, ".txt")))

##########################################################
### Summary table: heterozygosity and allele divergence ###
##########################################################

targets_length_cl2b <- sum(max_target_length[names(max_target_length) %in% rownames(tab_snps_cl2b)])
nloci_cl2           <- nrow(tab_snps_cl2b)
tab_het_ad          <- data.frame(sample = colnames(tab_snps_cl2b))

for (i in seq_len(ncol(tab_snps_cl2b))) {
  si   <- tab_snps_cl2b[, i]
  li_c <- tab_length_cl2b[, i]
  n_seq <- nloci_cl2 - sum(is.na(si))
  
  tab_het_ad$bp[i]                 <- sum(li_c, na.rm = TRUE)
  tab_het_ad$bpoftarget[i]         <- round(sum(li_c, na.rm = TRUE) / targets_length_cl2b, 3) * 100
  tab_het_ad$paralogs_all[i]       <- length(outloci_para_all)
  tab_het_ad$paralogs_each[i]      <- length(outloci_para_each[[i]])
  tab_het_ad$nloci[i]              <- n_seq
  tab_het_ad$allele_divergence[i]  <- 100 * round(sum(li_c * si, na.rm = TRUE) /
                                                    sum(li_c, na.rm = TRUE), 5)
  tab_het_ad$locus_heterozygosity[i] <- 100 * round(1 - sum(si == 0, na.rm = TRUE) / n_seq, 4)
}

write.csv(tab_het_ad,
          file = file.path(output_assess, paste0("4_Summary_table", folder_subset_add, ".csv")))

# Plot: locus heterozygosity vs allele divergence
for (i in 1:2) {
  if (i == 1) {
    pdf(file.path(output_assess, paste0("3_LH_vs_AD", folder_subset_add, ".pdf")), h = 10, w = 10)
  } else {
    png(file.path(output_assess, paste0("3_LH_vs_AD", folder_subset_add, ".png")), h = 1000, w = 1000)
  }
  plot(tab_het_ad$allele_divergence, tab_het_ad$locus_heterozygosity,
       xlab = "Allele divergence [%]", ylab = "Locus heterozygosity [%]",
       main = "Locus heterozygosity vs allele divergence", las = 1)
  dev.off()
}

##########################################################
### Save R objects for a4                              ###
##########################################################

saveRDS(tab_snps_cl2b,      file.path(output_Robjects_subset, "Table_SNPs_cleaned.Rds"))
saveRDS(tab_length_cl2b,    file.path(output_Robjects_subset, "Table_consensus_length_cleaned.Rds"))
saveRDS(tab_het_ad,         file.path(output_Robjects_subset, "Summary_table.Rds"))
saveRDS(outloci_missing,    file.path(output_Robjects_subset, "outloci_missing.Rds"))
saveRDS(outsamples_missing, file.path(output_Robjects_subset, "outsamples_missing.Rds"))
saveRDS(outloci_para_all,   file.path(output_Robjects_subset, "outloci_para_all.Rds"))
saveRDS(outloci_para_each,  file.path(output_Robjects_subset, "outloci_para_each.Rds"))

message("\nDone.")
message("  Assessment output : ", output_assess)
message("  R objects         : ", output_Robjects_subset)
message("Next step: assess the output and either change settings and re-assess (run a3_assess_dataset.R) or")
message("generate sequence lists for phylogenetic analyses (run a4_generate_sequence_lists.R .")