#!/usr/bin/env Rscript

# ==============================================================================
# Step 2: Filter protein-coding isoform pairs with altered amino acid sequences
# and export FASTA sequences for functional/localization profiling
# ==============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
})

# --- 1. Command-line Arguments Definition ---
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = "results/02_AA_sequences/ASall_AAseq.csv",
              help = "Input master CSV (ASall_AAseq.csv) or directory containing *_AAseq.csv files [default: %default]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "results/03_selected_pairs",
              help = "Directory to save filtered isoform pairs, summary stats, and FASTA [default: %default]"),
  make_option(c("--min_len_ratio"), type = "double", default = 0.5,
              help = "Minimum AA length ratio (len_int / len_ext) to exclude NMD/truncated isoforms [default: %default]"),
  make_option(c("--max_len_ratio"), type = "double", default = 2.0,
              help = "Maximum AA length ratio (len_int / len_ext) to exclude NMD/truncated isoforms [default: %default]"),
  make_option(c("--export_fasta"), type = "logical", default = TRUE,
              help = "Whether to export paired AA sequences in FASTA format for DeepLoc/InterProScan [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- 2. Load Translated Isoform Table(s) ---

if (dir.exists(opt$input)) {
  # Load and merge all available *_AAseq.csv files in the directory (excluding ASall_AAseq.csv)
  files <- list.files(opt$input, pattern = "_AAseq\\.csv$", full.names = TRUE)
  files <- files[!grepl("ASall_AAseq\\.csv$", files)]
  if (length(files) == 0) {
    stop(paste("No *_AAseq.csv files found in directory:", opt$input))
  }
  message(paste0("[INFO] Merging ", length(files), " event tables from ", opt$input, "..."))
  Adata <- bind_rows(lapply(files, read.csv, stringsAsFactors = FALSE))
} else if (file.exists(opt$input)) {
  message(paste0("[INFO] Loading translated isoform table from ", opt$input, "..."))
  Adata <- read.csv(opt$input, stringsAsFactors = FALSE)
} else {
  stop(paste("Input path not found:", opt$input))
}

# Remove accidental row-index column ('X') if present from legacy CSV exports
Adata <- Adata %>% select(-any_of("X"))

# --- 3. Validate Start Codon (Methionine) & Classify Isoform Pairs ---

# Require valid N-terminal Methionine ('M') for canonical protein-coding sequences
Adata <- Adata %>%
  mutate(
    prot_ext = ifelse(!is.na(prot_ext) & grepl("^M", prot_ext), prot_ext, NA_character_),
    prot_int = ifelse(!is.na(prot_int) & grepl("^M", prot_int), prot_int, NA_character_)
  )

# Resolve delta PSI column across rMATS ('IncLevelDifference') and custom ('diff') formats
dpsi_col <- intersect(c("diff", "IncLevelDifference"), colnames(Adata))[1]
if (!is.na(dpsi_col)) {
  Adata$abs_dPSI <- abs(as.numeric(Adata[[dpsi_col]]))
} else {
  Adata$abs_dPSI <- NA_real_
}

# Resolve a clean event/gene identifier for downstream FASTA headers
id_col <- intersect(c("ID", "event_id"), colnames(Adata))[1]
sym_col <- intersect(c("name", "geneSymbol", "GeneName", "symbol"), colnames(Adata))[1]

if (is.na(id_col)) {
  Adata$Pair_ID <- paste0(Adata$Type, "_", seq_len(nrow(Adata)))
} else {
  Adata$Pair_ID <- as.character(Adata[[id_col]])
}

Adata$Gene_Label <- if (!is.na(sym_col)) {
  gsub('^"|"$', '', as.character(Adata[[sym_col]]))
} else {
  as.character(Adata$gene_id)
}

# Categorize events (matching Step 3 classification criteria)
AS_analysis <- Adata %>%
  mutate(
    len_int = ifelse(is.na(prot_int), 0L, nchar(prot_int)),
    len_ext = ifelse(is.na(prot_ext), 0L, nchar(prot_ext)),
    Category = case_when(
      is.na(gene_id) | (is.na(tx_id_int) & is.na(tx_id_ext)) ~ "Unknown",
      is.na(prot_int) | is.na(prot_ext) ~ "Non-coding Isoform",
      (len_int / len_ext) < opt$min_len_ratio | (len_int / len_ext) > opt$max_len_ratio ~ "Truncated / PTC (<50%AA)",
      TRUE ~ "Both Protein-coding"
    )
  )

# Generate combined summary statistics (Count, Percentage, Avg_dPSI, Max_dPSI)
category_summary <- AS_analysis %>%
  group_by(Category) %>%
  summarise(
    Count = n(),
    Percentage = round((n() / nrow(AS_analysis)) * 100, 2),
    Avg_dPSI = round(mean(abs_dPSI, na.rm = TRUE), 4),
    Max_dPSI = round(max(abs_dPSI, na.rm = TRUE), 4),
    .groups = "drop"
  )

print(category_summary)
write.csv(category_summary, file.path(opt$output_dir, "category_summary.csv"), row.names = FALSE)

# --- 4. Filter Both Protein-Coding Pairs with Altered AA Sequences ---

AS_metrics <- AS_analysis %>%
  filter(Category == "Both Protein-coding") %>%
  mutate(dAA = len_int - len_ext)

AS_metrics_diffAA <- AS_metrics %>%
  filter(prot_ext != prot_int)

out_csv <- file.path(opt$output_dir, "AS_AA_select.csv")
write.csv(AS_metrics_diffAA, out_csv, row.names = FALSE)
message(paste0("[INFO] Retained ", nrow(AS_metrics_diffAA), " coding pairs with distinct AA sequences -> ", out_csv))

# --- 5. Export Paired FASTA for DeepLoc 2.1 / InterProScan ---

if (opt$export_fasta && nrow(AS_metrics_diffAA) > 0) {
  fasta_lines <- character(nrow(AS_metrics_diffAA) * 4)
  for (i in seq_len(nrow(AS_metrics_diffAA))) {
    row <- AS_metrics_diffAA[i, ]
    # Clean header format: >PairID|GeneSymbol|IsoformType (ext = exclusion/short, int = inclusion/long)
    header_ext <- paste0(">", row$Pair_ID, "|", row$Gene_Label, "|ext")
    header_int <- paste0(">", row$Pair_ID, "|", row$Gene_Label, "|int")
    
    idx <- (i - 1) * 4
    fasta_lines[idx + 1] <- header_ext
    fasta_lines[idx + 2] <- row$prot_ext
    fasta_lines[idx + 3] <- header_int
    fasta_lines[idx + 4] <- row$prot_int
  }
  
  out_fasta <- file.path(opt$output_dir, "selected_isoforms.fasta")
  writeLines(fasta_lines, out_fasta)
  message(paste0("[INFO] Exported ", nrow(AS_metrics_diffAA) * 2, " FASTA sequences to ", out_fasta))
}