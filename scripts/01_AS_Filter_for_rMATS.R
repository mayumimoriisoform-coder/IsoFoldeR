#!/usr/bin/env Rscript

# ==============================================================================
# Step 1a: Filter significant alternative splicing (AS) events from rMATS output
# ==============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(ggplot2)
})

# --- 1. Command-line Arguments Definition ---
option_list <- list(
  make_option(c("-i", "--input_dir"), type = "character", default = "example_data/rmats_out",
              help = "Directory containing rMATS output files (*.MATS.JC.txt) [default: %default]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "results/01_filtered_AS",
              help = "Directory to save filtered CSVs and summary plots [default: %default]"),
  make_option(c("--suffix"), type = "character", default = ".MATS.JC.txt",
              help = "File suffix of rMATS tables (e.g., .MATS.JC.txt or .MATS.JCEC.txt) [default: %default]"),
  make_option(c("--fdr"), type = "double", default = 0.05,
              help = "FDR cutoff threshold [default: %default]"),
  make_option(c("--dpsi"), type = "double", default = 0.10,
              help = "Absolute IncLevelDifference (dPSI) cutoff [default: %default]"),
  make_option(c("--dlogit"), type = "double", default = 0.80,
              help = "Absolute delta logit(PSI) cutoff [default: %default]"),
  make_option(c("--min_reads"), type = "integer", default = 20,
              help = "Minimum total junction reads (IJC + SJC) per group [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Create output directory if it doesn't exist
if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- 2. Helper Functions ---

# Clamped logit transformation
logit <- function(p, eps = 0.01) {
  p_clamped <- pmin(pmax(p, eps), 1 - eps)
  log(p_clamped / (1 - p_clamped))
}

# Core filtering function applied to each rMATS event table
filter_rmats_table <- function(df, event_type, fdr_cut, dpsi_cut, dlogit_cut, min_reads_cut) {
  # Ensure string columns are character (important if read.table converts factors)
  char_cols <- c("IncLevel1", "IncLevel2", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2")
  df[char_cols] <- lapply(df[char_cols], as.character)

  df_filtered <- df %>%
    mutate(
      # Parse average PSI values for Ctrl (IncLevel1) and Test (IncLevel2)
      psi_ctrl = sapply(strsplit(IncLevel1, ","), function(x) mean(as.numeric(x), na.rm = TRUE)),
      psi_test = sapply(strsplit(IncLevel2, ","), function(x) mean(as.numeric(x), na.rm = TRUE)),
      # Calculate logit-transformed values and Delta Logit
      logit_ctrl = logit(psi_ctrl),
      logit_test = logit(psi_test),
      delta_logit = logit_test - logit_ctrl,
      # Estimate total junction reads (Inclusion + Exclusion) across replicates
      total_reads_ctrl = sapply(strsplit(IJC_SAMPLE_1, ","), function(x) sum(as.numeric(x), na.rm = TRUE)) +
        sapply(strsplit(SJC_SAMPLE_1, ","), function(x) sum(as.numeric(x), na.rm = TRUE)),
      total_reads_test = sapply(strsplit(IJC_SAMPLE_2, ","), function(x) sum(as.numeric(x), na.rm = TRUE)) +
        sapply(strsplit(SJC_SAMPLE_2, ","), function(x) sum(as.numeric(x), na.rm = TRUE))
    ) %>%
    # Apply rigorous biological and statistical filters
    filter(
      !is.na(FDR),
      FDR < fdr_cut,
      abs(IncLevelDifference) >= dpsi_cut,
      abs(delta_logit) >= dlogit_cut,
      total_reads_ctrl >= min_reads_cut,
      total_reads_test >= min_reads_cut
    )

  # Add prefixed ID and Type label (handle empty dataframe safely)
  if (nrow(df_filtered) > 0) {
    df_filtered$ID <- paste0(event_type, "_", df_filtered$ID)
    df_filtered$Type <- event_type
  } else {
    df_filtered$Type <- character(0)
  }

  return(df_filtered)
}

# --- 3. Load Data and Apply Filter Across All 4 AS Types ---

# Map output prefix (SES, MXE, A3SS, A5SS) to rMATS file prefix (SE, MXE, A3SS, A5SS)
event_files <- c(
  "SES"  = "SE",
  "MXE"  = "MXE",
  "A3SS" = "A3SS",
  "A5SS" = "A5SS"
)

filtered_list <- list()

for (ev_label in names(event_files)) {
  file_prefix <- event_files[[ev_label]]
  filepath <- file.path(opt$input_dir, paste0(file_prefix, opt$suffix))
  
  if (!file.exists(filepath)) {
    warning(paste("File not found, skipping:", filepath))
    next
  }
  
  message(paste0("[INFO] Processing ", ev_label, " from ", filepath, "..."))
  raw_df <- read.table(filepath, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  
  filt_df <- filter_rmats_table(
    df = raw_df,
    event_type = ev_label,
    fdr_cut = opt$fdr,
    dpsi_cut = opt$dpsi,
    dlogit_cut = opt$dlogit,
    min_reads_cut = opt$min_reads
  )
  
  message(paste0("       -> Retained ", nrow(filt_df), " / ", nrow(raw_df), " events."))
  filtered_list[[ev_label]] <- filt_df
  
  # Save individual event table (excluding duplicate ID.1 column if present in rMATS)
  out_single <- filt_df %>% select(-any_of("ID.1"))
  write.csv(out_single, file.path(opt$output_dir, paste0(ev_label, "_filtered.csv")), row.names = FALSE)
}

# --- 4. Merge All Events (Retaining Genomic Coordinates) into AS_All ---

# Define all possible genomic coordinate columns across SE, MXE, A3SS, and A5SS
coord_cols <- c(
  # SE (Skipped Exon)
  "exonStart_0base", "exonEnd", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE",
  # MXE (Mutually Exclusive Exons)
  "X1stExonStart_0base", "X1stExonEnd", "X2ndExonStart_0base", "X2ndExonEnd",
  # A3SS / A5SS (Alternative 3'/5' Splice Sites)
  "longExonStart_0base", "longExonEnd", "shortES", "shortEE", "flankingES", "flankingEE"
)

# Core metadata & statistical columns
meta_stat_cols <- c(
  "ID", "Type", "GeneID", "geneSymbol", "chr", "strand",
  "PValue", "FDR", "IncLevelDifference",
  "psi_ctrl", "psi_test", "logit_ctrl", "logit_test", "delta_logit",
  "total_reads_ctrl", "total_reads_test"
)

# Combine retaining all metadata, coordinates (filled with NA where not applicable), and stats
AS_All <- bind_rows(
  lapply(filtered_list, function(df) {
    df %>% select(any_of(c(meta_stat_cols, coord_cols)))
  })
)

# Add unified bounding coordinates (event_start, event_end) across all event types
# Useful for quick UCSC Genome Browser lookup or downstream GTF overlap queries
if (nrow(AS_All) > 0) {
  present_coords <- intersect(coord_cols, colnames(AS_All))
  AS_All <- AS_All %>%
    rowwise() %>%
    mutate(
      event_start = min(c_across(all_of(present_coords)), na.rm = TRUE),
      event_end   = max(c_across(all_of(present_coords)), na.rm = TRUE)
    ) %>%
    ungroup() %>%
    # Place unified coordinates right after strand for readability
    relocate(event_start, event_end, .after = strand)
}

write.csv(AS_All, file.path(opt$output_dir, "ASall_filtered.csv"), row.names = FALSE)
message(paste0("[INFO] Saved combined table with genomic coordinates (", nrow(AS_All), " total events) to ",
               file.path(opt$output_dir, "ASall_filtered.csv")))

# --- 5. Visualization ---

if (nrow(AS_All) > 0) {
  # Fix factor levels and color mapping so colors remain consistent even if an event type has 0 hits
  AS_All$Type <- factor(AS_All$Type, levels = c("A3SS", "A5SS", "MXE", "SES"))
  type_colors <- c("A3SS" = "tomato", "A5SS" = "goldenrod", "MXE" = "pink2", "SES" = "blue")

  p <- ggplot(AS_All, aes(x = 1, fill = Type)) +
    geom_bar(stat = "count", position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = type_colors, drop = FALSE) +
    geom_text(
      stat = "count",
      position = position_stack(reverse = TRUE, vjust = 0.5),
      aes(y = after_stat(count), label = after_stat(count))
    ) +
    coord_polar(theta = "y") +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank()
    ) +
    ggtitle("Filtered AS Event Types")

  ggsave(file.path(opt$output_dir, "AS_types_summary.pdf"), plot = p, width = 6, height = 5)
  ggsave(file.path(opt$output_dir, "AS_types_summary.png"), plot = p, width = 6, height = 5, dpi = 300)
  message("[INFO] Saved summary plots to ", opt$output_dir)
} else {
  warning("[WARN] No significant AS events passed the filters. Skipping plot generation.")
}