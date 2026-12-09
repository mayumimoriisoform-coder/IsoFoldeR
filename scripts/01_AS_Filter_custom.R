#!/usr/bin/env Rscript

# ==============================================================================
# Step 1a (Alternative): Filter significant AS events (AFE, ALE, SES, MXE, A3SS, A5SS)
# and compute empirical Bayes moderated statistics (limma on logit-PSI)
# ==============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(limma)
  library(ggplot2)
  library(ggrepel)
})

# --- 1. Command-line Arguments Definition ---
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = "example_data/AS_noFilter.csv",
              help = "Input CSV file containing unfiltered AS events [default: %default]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "results/01_filtered_AS_custom",
              help = "Directory to save filtered CSVs and summary plots [default: %default]"),
  make_option(c("--chain"), type = "character", default = NULL,
              help = "Optional UCSC liftOver .over.chain file (e.g., mm10ToMm39.over.chain). Skipped if omitted."),
  make_option(c("--pre_fdr"), type = "double", default = 0.10,
              help = "Initial loose FDR cutoff prior to liftOver/limma [default: %default]"),
  make_option(c("--dpsi"), type = "double", default = 0.05,
              help = "Absolute delta PSI (|diff|) cutoff [default: %default]"),
  make_option(c("--dlogit"), type = "double", default = 0.693,
              help = "Absolute delta logit(PSI) cutoff (e.g., 0.693 = ln2, 0.80 = ln2.2) [default: %default]"),
  make_option(c("--min_reads"), type = "integer", default = 20,
              help = "Minimum total junction reads per group [default: %default]"),
  make_option(c("--fdr_limma"), type = "double", default = 0.05,
              help = "Final BH-adjusted limma FDR cutoff (set to 1.0 to keep all pre-filtered events) [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- 2. Helper Functions ---

# Clamped logit transformation
logit <- function(p, eps = 0.01) {
  p_clamped <- pmin(pmax(p, eps), 1 - eps)
  log(p_clamped / (1 - p_clamped))
}

# LiftOver helper for genomic position columns
lift_column <- function(chr, pos, chain) {
  valid_idx <- !is.na(pos)
  if (!any(valid_idx)) return(pos)
  gr <- GenomicRanges::GRanges(
    seqnames = chr[valid_idx],
    ranges = IRanges::IRanges(start = pos[valid_idx], end = pos[valid_idx])
  )
  res <- rtracklayer::liftOver(gr, chain)
  new_pos <- rep(NA_real_, length(pos))
  converted <- sapply(res, function(x) if (length(x) > 0) GenomicRanges::start(x)[1] else NA_real_)
  new_pos[valid_idx] <- converted
  return(new_pos)
}

# Parse pipe-delimited replicate strings ("val1|val2|val3")
parse_pipe <- function(x) {
  if (is.na(x) || x == "" || x == "NA") return(numeric(0))
  vals <- as.numeric(unlist(strsplit(as.character(x), "\\|")))
  return(vals[!is.na(vals)])
}

# Parse PSI values and apply custom epsilon-clamped logit transformation
parse_logit_psi_custom <- function(total_str, ratio_str, eps = 0.01) {
  t <- parse_pipe(total_str)
  r <- parse_pipe(ratio_str)
  if (length(t) == 0 || length(r) == 0 || length(t) != length(r)) {
    return(numeric(0))
  }
  return(logit(r, eps = eps))
}

# Fit linear model with empirical Bayes moderation (limma) on logit-PSI matrix
run_limma_logit_psi <- function(df, eps = 0.01) {
  logit_g1_list <- lapply(seq_len(nrow(df)), function(i) parse_logit_psi_custom(df$TOTAL_1[i], df$ratio_1[i], eps = eps))
  logit_g2_list <- lapply(seq_len(nrow(df)), function(i) parse_logit_psi_custom(df$TOTAL_2[i], df$ratio_2[i], eps = eps))

  n1 <- max(sapply(logit_g1_list, length))
  n2 <- max(sapply(logit_g2_list, length))

  pad_vec <- function(v, target_len) {
    if (length(v) == 0) return(rep(NA_real_, target_len))
    if (length(v) < target_len) c(v, rep(NA_real_, target_len - length(v))) else v[seq_len(target_len)]
  }

  mat_g1 <- t(sapply(logit_g1_list, pad_vec, target_len = n1))
  mat_g2 <- t(sapply(logit_g2_list, pad_vec, target_len = n2))

  logit_mat <- cbind(mat_g1, mat_g2)
  colnames(logit_mat) <- c(paste0("G1_R", seq_len(n1)), paste0("G2_R", seq_len(n2)))

  groups <- factor(c(rep("Group1", n1), rep("Group2", n2)))
  design <- model.matrix(~ groups)

  fit <- lmFit(logit_mat, design)
  fit <- eBayes(fit)
  res <- topTable(fit, coef = "groupsGroup2", number = Inf, sort.by = "none")

  return(data.frame(
    pval_limma = res$P.Value,
    fdr_limma  = res$adj.P.Val
  ))
}

# --- 3. Load Data and Optional Coordinate LiftOver ---

if (!file.exists(opt$input)) {
  stop(paste("Input file not found:", opt$input))
}

message(paste0("[INFO] Loading AS table from ", opt$input, "..."))
ASdata <- read.csv(opt$input, stringsAsFactors = FALSE)

if ("fdr" %in% colnames(ASdata)) {
  ASdata <- ASdata %>% filter(!is.na(fdr), fdr < opt$pre_fdr)
  message(paste0("[INFO] Retained ", nrow(ASdata), " events after initial FDR < ", opt$pre_fdr, " filter."))
}

# Optional liftOver (e.g., mm10 -> mm39)
if (!is.null(opt$chain)) {
  if (!file.exists(opt$chain)) {
    stop(paste("Chain file not found:", opt$chain))
  }
  suppressPackageStartupMessages({
    library(rtracklayer)
    library(GenomicRanges)
  })
  message(paste0("[INFO] Lifting over genomic coordinates using ", opt$chain, "..."))
  chain <- import.chain(opt$chain)
  pos_cols <- intersect(paste0("Pos", 1:6), colnames(ASdata))
  for (col in pos_cols) {
    ASdata[[col]] <- lift_column(ASdata$chr, ASdata[[col]], chain)
  }
  write.csv(ASdata, file.path(opt$output_dir, "AS_lifted_coordinates.csv"), row.names = FALSE)
}

# --- 4. Statistical Testing (limma) & Biological Filtering ---

message("[INFO] Running empirical Bayes moderation (limma) on logit-PSI...")
limma_res <- run_limma_logit_psi(ASdata)
ASdata$pval_limma <- limma_res$pval_limma

# Note: Group 2 corresponds to Ctrl and Group 1 corresponds to Test in input format
filtered_AS <- ASdata %>%
  mutate(
    psi_ctrl = sapply(strsplit(as.character(ratio_2), "\\|"), function(x) mean(as.numeric(x), na.rm = TRUE)),
    psi_test = sapply(strsplit(as.character(ratio_1), "\\|"), function(x) mean(as.numeric(x), na.rm = TRUE)),
    logit_ctrl = logit(psi_ctrl),
    logit_test = logit(psi_test),
    delta_logit = logit_test - logit_ctrl,
    # Sum total junction reads across replicates for Ctrl (TOTAL_2) and Test (TOTAL_1)
    total_reads_ctrl = sapply(strsplit(as.character(TOTAL_2), "\\|"), function(x) sum(as.numeric(x), na.rm = TRUE)),
    total_reads_test = sapply(strsplit(as.character(TOTAL_1), "\\|"), function(x) sum(as.numeric(x), na.rm = TRUE))
  ) %>%
  filter(
    abs(diff) >= opt$dpsi,
    abs(delta_logit) >= opt$dlogit,
    total_reads_ctrl >= opt$min_reads,
    total_reads_test >= opt$min_reads
  ) %>%
  mutate(
    fdr_limma = p.adjust(pval_limma, method = "BH")
  ) %>%
  filter(fdr_limma <= opt$fdr_limma)

# Add unified bounding coordinates (event_start, event_end) across Pos1..Pos6
pos_cols <- intersect(paste0("Pos", 1:6), colnames(filtered_AS))
if (nrow(filtered_AS) > 0 && length(pos_cols) > 0) {
  filtered_AS <- filtered_AS %>%
    rowwise() %>%
    mutate(
      event_start = min(c_across(all_of(pos_cols)), na.rm = TRUE),
      event_end   = max(c_across(all_of(pos_cols)), na.rm = TRUE)
    ) %>%
    ungroup()
}

out_csv <- file.path(opt$output_dir, "ASall_filtered.csv")
write.csv(filtered_AS, out_csv, row.names = FALSE)
message(paste0("[INFO] Saved ", nrow(filtered_AS), " filtered events to ", out_csv))

# --- 5. Visualization ---

if (nrow(filtered_AS) > 0) {
  all_types <- c("A3SS", "A5SS", "AFE", "ALE", "MXE", "SES")
  filtered_AS$Type <- factor(filtered_AS$Type, levels = all_types)
  
  color_map <- c(
    "A3SS" = "tomato",
    "A5SS" = "goldenrod",
    "AFE"  = "seagreen",
    "ALE"  = "cyan3",
    "MXE"  = "pink2",
    "SES"  = "blue"
  )
  shape_map <- c(
    "A3SS" = 6,
    "A5SS" = 2,
    "AFE"  = 17,
    "ALE"  = 19,
    "MXE"  = 9,
    "SES"  = 4
  )

  # Plot 1: AS event type distribution (Pie chart)
  p1 <- ggplot(filtered_AS, aes(x = 1, fill = Type)) +
    geom_bar(stat = "count", position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = color_map, drop = FALSE) +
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

  ggsave(file.path(opt$output_dir, "AS_types_summary.pdf"), plot = p1, width = 6, height = 5)
  ggsave(file.path(opt$output_dir, "AS_types_summary.png"), plot = p1, width = 6, height = 5, dpi = 300)

  # Plot 2: Read depth vs. |Delta logit(PSI)|
  label_df <- filtered_AS %>% filter(total_reads_ctrl >= 100, abs(diff) >= opt$dpsi)
  p2 <- ggplot(filtered_AS, aes(x = total_reads_ctrl, y = abs(delta_logit))) +
    geom_point(aes(color = fdr_limma, shape = Type), size = 2.5) +
    scale_shape_manual(values = shape_map, drop = FALSE) +
    theme_classic() +
    xlab("Control junction read depth") +
    ylab(expression("|" * Delta * "logit(" * psi * ")|")) +
    ggtitle("Filtered AS Events: Depth vs. Effect Size")

  if (nrow(label_df) > 0 && "name" %in% colnames(label_df)) {
    p2 <- p2 + geom_text_repel(
      data = label_df,
      aes(label = name),
      size = 3,
      box.padding = unit(0.3, "lines"),
      point.padding = unit(0.3, "lines"),
      max.overlaps = 30,
      segment.size = 0.25
    )
  }

  ggsave(file.path(opt$output_dir, "AS_depth_vs_dlogit.pdf"), plot = p2, width = 7, height = 5)
  ggsave(file.path(opt$output_dir, "AS_depth_vs_dlogit.png"), plot = p2, width = 7, height = 5, dpi = 300)

  # Plot 3: Baseline PSI vs. |Delta PSI| with logistic curve fit
  p3 <- ggplot(filtered_AS, aes(x = psi_ctrl * 100, y = abs(diff) * 100)) +
    geom_point(aes(color = delta_logit, shape = Type), size = 2.5, alpha = 0.75) +
    scale_color_gradient(low = "#03045e", high = "#90e0ef", name = expression(Delta * "logit")) +
    scale_shape_manual(values = shape_map, name = "Type", drop = FALSE) +
    scale_x_continuous(limits = c(0, 100), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, 40), expand = c(0.01, 0.01)) +
    labs(
      x = expression("Ctrl mean " * psi * " (%)"),
      y = expression("|" * Delta * psi * "| (%)")
    ) +
    theme_classic()

  # Safely attempt non-linear least squares curve fit
  tryCatch({
    p3 <- p3 + geom_smooth(
      method = "nls",
      formula = y ~ 100 * (x / (x + (100 - x) * exp(-delta))) - x,
      method.args = list(start = list(delta = 0.5)),
      color = "#1a53ff", linetype = "dashed", linewidth = 1, se = FALSE
    )
  }, error = function(e) {
    message("[WARN] Skipping nls curve fit on Plot 3 due to insufficient convergence.")
  })

  ggsave(file.path(opt$output_dir, "AS_psi_vs_dpsi.pdf"), plot = p3, width = 7, height = 5)
  ggsave(file.path(opt$output_dir, "AS_psi_vs_dpsi.png"), plot = p3, width = 7, height = 5, dpi = 300)

  message("[INFO] Saved all 3 summary plots to ", opt$output_dir)
} else {
  warning("[WARN] No significant AS events passed the filters. Skipping plot generation.")
}