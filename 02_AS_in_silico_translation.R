#!/usr/bin/env Rscript

# ==============================================================================
# Step 1b: Transcript matching & in silico translation for filtered AS events
# Supports both custom AS tables (SES, MXE, A3SS, A5SS, AFE, ALE with Pos1..Pos6)
# and rMATS filtered tables (SES, MXE, A3SS, A5SS; auto-mapped to Pos1..Pos6)
# ==============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(Biostrings)
  library(GenomicFeatures)
  library(GenomicRanges)
  library(IRanges)
})

# --- 1. Command-line Arguments Definition ---
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = "results/01_filtered_AS/ASall_filtered.csv",
              help = "Input filtered AS CSV from Step 1a [default: %default]"),
  make_option(c("-o", "--output_dir"), type = "character", default = "results/02_AA_sequences",
              help = "Directory to save translated AA sequence tables [default: %default]"),
  make_option(c("--species"), type = "character", default = "mm39",
              help = "Reference genome build: 'mm39' or 'hg38' [default: %default]"),
  make_option(c("--tol"), type = "integer", default = 2,
              help = "Coordinate matching tolerance in bp [default: %default]"),
  make_option(c("--pval_cut"), type = "double", default = NULL,
              help = "Optional p-value cutoff if input is unfiltered (e.g., 0.05) [default: %default]"),
  make_option(c("--dlogit_cut"), type = "double", default = NULL,
              help = "Optional |delta_logit| cutoff if input is unfiltered [default: %default]"),
  make_option(c("--min_reads"), type = "integer", default = NULL,
              help = "Optional minimum read depth cutoff if input is unfiltered [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (!dir.exists(opt$output_dir)) {
  dir.create(opt$output_dir, recursive = TRUE)
}

# --- 2. Load Reference Genome & Annotation Packages ---
message(paste0("[INFO] Loading reference genome and TxDb for ", opt$species, "..."))

if (opt$species == "mm39") {
  suppressPackageStartupMessages({
    library(TxDb.Mmusculus.UCSC.mm39.knownGene)
    library(BSgenome.Mmusculus.UCSC.mm39)
    library(org.Mm.eg.db)
  })
  txdb <- TxDb.Mmusculus.UCSC.mm39.knownGene
  genome <- BSgenome.Mmusculus.UCSC.mm39
  orgdb <- org.Mm.eg.db
} else if (opt$species == "hg38") {
  suppressPackageStartupMessages({
    library(TxDb.Hsapiens.UCSC.hg38.knownGene)
    library(BSgenome.Hsapiens.UCSC.hg38)
    library(org.Hs.eg.db)
  })
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
  genome <- BSgenome.Hsapiens.UCSC.hg38
  orgdb <- org.Hs.eg.db
} else {
  stop("Unsupported species. Please choose 'mm39' or 'hg38'.")
}

cds_by_tx <- cdsBy(txdb, by = "tx")
exons_by_tx <- exonsBy(txdb, by = "tx")

# --- 3. Helper Functions ---

# Translate GRanges / GRangesList CDS into amino acid sequence (truncated at first stop codon)
get_aa_from_grl <- function(grl, genome, tx_name = "tx") {
  if (!inherits(grl, "GRangesList")) {
    grl <- GRangesList(grl)
  }
  names(grl) <- tx_name
  seq_cds <- extractTranscriptSeqs(genome, grl)
  prot <- as.character(translate(seq_cds, if.fuzzy.codon = "solve"))
  return(sub("\\*.*", "", prot))
}

# Standardize input columns so both rMATS and custom AS tables share Pos1..Pos6, str, and gene_id
standardize_as_columns <- function(df, orgdb) {
  # 1. Standardize strand column to 'str'
  if (!"str" %in% colnames(df) && "strand" %in% colnames(df)) {
    df$str <- as.character(df$strand)
  }

  # 2. Standardize gene symbol & map Entrez gene_id
  if (!"gene_id" %in% colnames(df)) {
    sym_col <- intersect(c("name", "geneSymbol", "GeneName", "symbol"), colnames(df))[1]
    if (!is.na(sym_col)) {
      syms <- gsub('^"|"$', '', as.character(df[[sym_col]]))
      df$gene_id <- suppressMessages(
        mapIds(orgdb, keys = syms, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")
      )
    } else if ("GeneID" %in% colnames(df)) {
      ens_ids <- sub("\\..*$", "", gsub('^"|"$', '', as.character(df$GeneID)))
      df$gene_id <- suppressMessages(
        mapIds(orgdb, keys = ens_ids, column = "ENTREZID", keytype = "ENSEMBL", multiVals = "first")
      )
    } else {
      stop("Could not find gene symbol or GeneID column to map Entrez IDs.")
    }
  }

  # 3. Map rMATS coordinates to Pos1..Pos6 if Pos1..Pos6 are not already present
  if (!all(c("Pos1", "Pos2", "Pos3") %in% colnames(df))) {
    message("[INFO] Mapping rMATS genomic coordinates to standardized Pos1..Pos6 format...")
    for (p in paste0("Pos", 1:6)) {
      if (!p %in% colnames(df)) df[[p]] <- NA_real_
    }

    for (i in seq_len(nrow(df))) {
      ev <- as.character(df$Type[i])
      st <- as.character(df$str[i])

      if (ev %in% c("SES", "SE")) {
        df$Type[i] <- "SES"
        if (st == "+") {
          df$Pos1[i] <- df$upstreamEE[i]
          df$Pos2[i] <- df$exonStart_0base[i] + 1
          df$Pos3[i] <- df$exonEnd[i]
          df$Pos4[i] <- df$downstreamES[i] + 1
        } else {
          df$Pos1[i] <- df$downstreamES[i] + 1
          df$Pos2[i] <- df$exonEnd[i]
          df$Pos3[i] <- df$exonStart_0base[i] + 1
          df$Pos4[i] <- df$upstreamEE[i]
        }
      } else if (ev == "MXE") {
        if (st == "+") {
          df$Pos1[i] <- df$upstreamEE[i]
          df$Pos2[i] <- df$X1stExonStart_0base[i] + 1
          df$Pos3[i] <- df$X1stExonEnd[i]
          df$Pos4[i] <- df$X2ndExonStart_0base[i] + 1
          df$Pos5[i] <- df$X2ndExonEnd[i]
          df$Pos6[i] <- df$downstreamES[i] + 1
        } else {
          df$Pos1[i] <- df$downstreamES[i] + 1
          df$Pos2[i] <- df$X2ndExonEnd[i]
          df$Pos3[i] <- df$X2ndExonStart_0base[i] + 1
          df$Pos4[i] <- df$X1stExonEnd[i]
          df$Pos5[i] <- df$X1stExonStart_0base[i] + 1
          df$Pos6[i] <- df$upstreamEE[i]
        }
      } else if (ev == "A5SS") {
        if (st == "+") {
          df$Pos1[i] <- df$shortEE[i]
          df$Pos2[i] <- df$longExonEnd[i]
          df$Pos3[i] <- df$flankingES[i] + 1
        } else {
          df$Pos1[i] <- df$shortES[i] + 1
          df$Pos2[i] <- df$longExonStart_0base[i] + 1
          df$Pos3[i] <- df$flankingEE[i]
        }
      } else if (ev == "A3SS") {
        if (st == "+") {
          df$Pos1[i] <- df$flankingEE[i]
          df$Pos2[i] <- df$longExonStart_0base[i] + 1
          df$Pos3[i] <- df$shortES[i] + 1
        } else {
          df$Pos1[i] <- df$flankingES[i] + 1
          df$Pos2[i] <- df$longExonEnd[i]
          df$Pos3[i] <- df$shortEE[i]
        }
      }
    }
  }

  return(df)
}

# --- 4. Event-Specific Transcript Matching & Translation Functions ---

translate_SES <- function(df, txdb, cds_by_tx, exons_by_tx, genome, tol = 2) {
  if (nrow(df) == 0) return(df)
  for (i in seq_len(nrow(df))) {
    row <- df[i, ]
    if (is.na(row$gene_id)) next
    tx_of_gene <- transcripts(txdb, filter = list(gene_id = row$gene_id))
    tx_ids_of_gene <- as.character(tx_of_gene$tx_id)
    exons_of_gene <- exons_by_tx[names(exons_by_tx) %in% tx_ids_of_gene]

    cands_ext <- character()
    cands_int <- character()
    missing_exon_gr <- NULL

    for (tx_id in names(exons_of_gene)) {
      tx_exons <- exons_of_gene[[tx_id]]
      n_exons <- length(tx_exons)
      if (n_exons < 2) next
      if (row$str == "+") {
        ends <- end(tx_exons)[1:(n_exons - 1)]
        starts <- start(tx_exons)[2:n_exons]
        if (any(abs(ends - row$Pos1) <= tol & abs(starts - row$Pos4) <= tol)) {
          cands_ext <- c(cands_ext, tx_id)
        }
        idx <- which(abs(start(tx_exons) - row$Pos2) <= tol & abs(end(tx_exons) - row$Pos3) <= tol)
        if (length(idx) == 1 && idx > 1 && idx < n_exons) {
          if (abs(end(tx_exons)[idx - 1] - row$Pos1) <= tol && abs(start(tx_exons)[idx + 1] - row$Pos4) <= tol) {
            cands_int <- c(cands_int, tx_id)
            missing_exon_gr <- tx_exons[idx]
          }
        }
      } else {
        ends <- start(tx_exons)[1:(n_exons - 1)]
        starts <- end(tx_exons)[2:n_exons]
        if (any(abs(starts - row$Pos4) <= tol & abs(ends - row$Pos1) <= tol)) {
          cands_ext <- c(cands_ext, tx_id)
        }
        idx <- which(abs(end(tx_exons) - row$Pos2) <= tol & abs(start(tx_exons) - row$Pos3) <= tol)
        if (length(idx) == 1 && idx > 1 && idx < n_exons) {
          if (abs(start(tx_exons)[idx - 1] - row$Pos1) <= tol && abs(end(tx_exons)[idx + 1] - row$Pos4) <= tol) {
            cands_int <- c(cands_int, tx_id)
            missing_exon_gr <- tx_exons[idx]
          }
        }
      }
    }

    valid_ext <- cands_ext[cands_ext %in% names(cds_by_tx)]
    valid_int <- cands_int[cands_int %in% names(cds_by_tx)]
    tx_id_ext <- if (length(valid_ext) > 0) valid_ext[1] else if (length(cands_ext) > 0) cands_ext[1] else NA
    tx_id_int <- if (length(valid_int) > 0) valid_int[1] else if (length(cands_int) > 0) cands_int[1] else NA

    df$tx_id_int[i] <- tx_id_int
    df$tx_id_ext[i] <- tx_id_ext

    if (!is.na(tx_id_ext) && tx_id_ext %in% names(cds_by_tx)) {
      df$prot_ext[i] <- get_aa_from_grl(cds_by_tx[[tx_id_ext]], genome)
    }
    if (!is.na(tx_id_int) && tx_id_int %in% names(cds_by_tx)) {
      df$prot_int[i] <- get_aa_from_grl(cds_by_tx[[tx_id_int]], genome)
    }

    # In silico exon insertion fallback when inclusion isoform lacks annotated CDS
    if (!is.na(tx_id_ext) && is.na(df$prot_int[i]) && tx_id_ext %in% names(cds_by_tx)) {
      cds_ext <- cds_by_tx[[tx_id_ext]]
      chrom <- as.character(seqnames(cds_ext)[1])
      if (!is.null(missing_exon_gr)) {
        m_exon <- missing_exon_gr
        mcols(m_exon) <- NULL
      } else {
        pos_A <- as.numeric(row$Pos2)
        pos_B <- as.numeric(row$Pos3)
        m_exon <- GRanges(
          seqnames = chrom,
          ranges = IRanges(start = min(pos_A, pos_B), end = max(pos_A, pos_B)),
          strand = row$str
        )
      }
      cds_min <- min(start(cds_ext))
      cds_max <- max(end(cds_ext))

      if (min(start(m_exon)) >= cds_min && max(end(m_exon)) <= cds_max) {
        cds_int_custom <- sort(c(cds_ext, m_exon), decreasing = (row$str == "-"))
        mcols(cds_int_custom) <- NULL
        df$prot_int[i] <- get_aa_from_grl(cds_int_custom, genome)
      } else {
        df$prot_int[i] <- df$prot_ext[i]
      }
    }
  }
  return(df)
}

translate_MXE <- function(df, txdb, cds_by_tx, exons_by_tx, genome, tol = 2) {
  if (nrow(df) == 0) return(df)
  for (i in seq_len(nrow(df))) {
    row <- df[i, ]
    if (is.na(row$gene_id)) next
    tx_of_gene <- transcripts(txdb, filter = list(gene_id = row$gene_id))
    tx_ids_of_gene <- as.character(tx_of_gene$tx_id)
    exons_of_gene <- exons_by_tx[names(exons_by_tx) %in% tx_ids_of_gene]

    cands_ext <- character()
    cands_int <- character()

    for (tx_id in names(exons_of_gene)) {
      tx_exons <- exons_of_gene[[tx_id]]
      n_exons <- length(tx_exons)
      if (n_exons < 3) next
      if (row$str == "+") {
        idx1 <- which(abs(start(tx_exons) - row$Pos2) <= tol & abs(end(tx_exons) - row$Pos3) <= tol)
        if (length(idx1) == 1 && idx1 > 1 && idx1 < n_exons) {
          if (abs(end(tx_exons)[idx1 - 1] - row$Pos1) <= tol && abs(start(tx_exons)[idx1 + 1] - row$Pos6) <= tol) {
            cands_ext <- c(cands_ext, tx_id)
          }
        }
        idx2 <- which(abs(start(tx_exons) - row$Pos4) <= tol & abs(end(tx_exons) - row$Pos5) <= tol)
        if (length(idx2) == 1 && idx2 > 1 && idx2 < n_exons) {
          if (abs(end(tx_exons)[idx2 - 1] - row$Pos1) <= tol && abs(start(tx_exons)[idx2 + 1] - row$Pos6) <= tol) {
            cands_int <- c(cands_int, tx_id)
          }
        }
      } else {
        idx1 <- which(abs(end(tx_exons) - row$Pos2) <= tol & abs(start(tx_exons) - row$Pos3) <= tol)
        if (length(idx1) == 1 && idx1 > 1 && idx1 < n_exons) {
          if (abs(start(tx_exons)[idx1 - 1] - row$Pos1) <= tol && abs(end(tx_exons)[idx1 + 1] - row$Pos6) <= tol) {
            cands_ext <- c(cands_ext, tx_id)
          }
        }
        idx2 <- which(abs(end(tx_exons) - row$Pos4) <= tol & abs(start(tx_exons) - row$Pos5) <= tol)
        if (length(idx2) == 1 && idx2 > 1 && idx2 < n_exons) {
          if (abs(start(tx_exons)[idx2 - 1] - row$Pos1) <= tol && abs(end(tx_exons)[idx2 + 1] - row$Pos6) <= tol) {
            cands_int <- c(cands_int, tx_id)
          }
        }
      }
    }

    valid_ext <- cands_ext[cands_ext %in% names(cds_by_tx)]
    valid_int <- cands_int[cands_int %in% names(cds_by_tx)]
    tx_id_ext <- if (length(valid_ext) > 0) valid_ext[1] else if (length(cands_ext) > 0) cands_ext[1] else NA
    tx_id_int <- if (length(valid_int) > 0) valid_int[1] else if (length(cands_int) > 0) cands_int[1] else NA

    df$tx_id_int[i] <- tx_id_int
    df$tx_id_ext[i] <- tx_id_ext

    if (!is.na(tx_id_ext) && tx_id_ext %in% names(cds_by_tx)) {
      df$prot_ext[i] <- get_aa_from_grl(cds_by_tx[[tx_id_ext]], genome)
    }
    if (!is.na(tx_id_int) && tx_id_int %in% names(cds_by_tx)) {
      df$prot_int[i] <- get_aa_from_grl(cds_by_tx[[tx_id_int]], genome)
    }

    # In silico mutually exclusive exon swap fallback
    if (!is.na(tx_id_ext) && tx_id_ext %in% names(cds_by_tx) && is.na(df$prot_int[i])) {
      cds_ext <- cds_by_tx[[tx_id_ext]]
      p2 <- as.numeric(row$Pos2); p3 <- as.numeric(row$Pos3)
      p4 <- as.numeric(row$Pos4); p5 <- as.numeric(row$Pos5)
      has_exon_A <- any(abs(start(cds_ext) - min(p2, p3)) <= tol & abs(end(cds_ext) - max(p2, p3)) <= tol)
      if (has_exon_A) {
        cds_custom <- cds_ext[!(abs(start(cds_ext) - min(p2, p3)) <= tol & abs(end(cds_ext) - max(p2, p3)) <= tol)]
        m_exon <- GRanges(seqnames = as.character(seqnames(cds_ext)[1]),
                          ranges = IRanges(start = min(p4, p5), end = max(p4, p5)),
                          strand = row$str)
        cds_custom <- sort(c(cds_custom, m_exon), decreasing = (row$str == "-"))
        mcols(cds_custom) <- NULL
        df$prot_int[i] <- get_aa_from_grl(cds_custom, genome)
      } else {
        df$prot_int[i] <- df$prot_ext[i]
      }
    }

    if (!is.na(tx_id_int) && tx_id_int %in% names(cds_by_tx) && is.na(df$prot_ext[i])) {
      cds_int_tmp <- cds_by_tx[[tx_id_int]]
      p2 <- as.numeric(row$Pos2); p3 <- as.numeric(row$Pos3)
      p4 <- as.numeric(row$Pos4); p5 <- as.numeric(row$Pos5)
      has_exon_B <- any(abs(start(cds_int_tmp) - min(p4, p5)) <= tol & abs(end(cds_int_tmp) - max(p4, p5)) <= tol)
      if (has_exon_B) {
        cds_custom <- cds_int_tmp[!(abs(start(cds_int_tmp) - min(p4, p5)) <= tol & abs(end(cds_int_tmp) - max(p4, p5)) <= tol)]
        m_exon <- GRanges(seqnames = as.character(seqnames(cds_int_tmp)[1]),
                          ranges = IRanges(start = min(p2, p3), end = max(p2, p3)),
                          strand = row$str)
        cds_custom <- sort(c(cds_custom, m_exon), decreasing = (row$str == "-"))
        mcols(cds_custom) <- NULL
        df$prot_ext[i] <- get_aa_from_grl(cds_custom, genome)
      } else {
        df$prot_ext[i] <- df$prot_int[i]
      }
    }
  }
  return(df)
}

# Shared helper for boundary-shift events (A5SS, A3SS, AFE, ALE)
adjust_boundary_and_translate <- function(cds_custom, strand_val, target_pos, new_pos, side = c("start", "end"), tol = 2, genome) {
  side <- match.arg(side)
  if (side == "end") {
    idx_match <- which(abs(end(cds_custom) - target_pos) <= tol)
    if (length(idx_match) == 1) {
      if (new_pos >= start(cds_custom)[idx_match]) {
        end(cds_custom)[idx_match] <- new_pos
        return(get_aa_from_grl(cds_custom, genome))
      } else {
        return(NA_character_)
      }
    }
  } else {
    idx_match <- which(abs(start(cds_custom) - target_pos) <= tol)
    if (length(idx_match) == 1) {
      if (new_pos <= end(cds_custom)[idx_match]) {
        start(cds_custom)[idx_match] <- new_pos
        return(get_aa_from_grl(cds_custom, genome))
      } else {
        return(NA_character_)
      }
    }
  }
  return(NULL) # Signals fallback to partner isoform sequence
}

translate_boundary_event <- function(df, event_type, txdb, cds_by_tx, exons_by_tx, genome, tol = 2) {
  if (nrow(df) == 0) return(df)
  for (i in seq_len(nrow(df))) {
    row <- df[i, ]
    if (is.na(row$gene_id)) next
    tx_of_gene <- transcripts(txdb, filter = list(gene_id = row$gene_id))
    tx_ids_of_gene <- as.character(tx_of_gene$tx_id)
    exons_of_gene <- exons_by_tx[names(exons_by_tx) %in% tx_ids_of_gene]

    cands_ext <- character()
    cands_int <- character()

    for (tx_id in names(exons_of_gene)) {
      tx_exons <- exons_of_gene[[tx_id]]
      n_exons <- length(tx_exons)
      if (n_exons < 2) next

      if (event_type == "A5SS") {
        if (row$str == "+") {
          idx1 <- which(abs(end(tx_exons) - row$Pos1) <= tol)
          if (length(idx1) == 1 && idx1 < n_exons && abs(start(tx_exons)[idx1 + 1] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          idx2 <- which(abs(end(tx_exons) - row$Pos2) <= tol)
          if (length(idx2) == 1 && idx2 < n_exons && abs(start(tx_exons)[idx2 + 1] - row$Pos3) <= tol) cands_int <- c(cands_int, tx_id)
        } else {
          idx1 <- which(abs(start(tx_exons) - row$Pos1) <= tol)
          if (length(idx1) == 1 && idx1 < n_exons && abs(end(tx_exons)[idx1 + 1] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          idx2 <- which(abs(start(tx_exons) - row$Pos2) <= tol)
          if (length(idx2) == 1 && idx2 < n_exons && abs(end(tx_exons)[idx2 + 1] - row$Pos3) <= tol) cands_int <- c(cands_int, tx_id)
        }
      } else if (event_type == "A3SS") {
        if (row$str == "+") {
          idx1 <- which(abs(start(tx_exons) - row$Pos3) <= tol)
          if (length(idx1) == 1 && idx1 > 1 && abs(end(tx_exons)[idx1 - 1] - row$Pos1) <= tol) cands_ext <- c(cands_ext, tx_id)
          idx2 <- which(abs(start(tx_exons) - row$Pos2) <= tol)
          if (length(idx2) == 1 && idx2 > 1 && abs(end(tx_exons)[idx2 - 1] - row$Pos1) <= tol) cands_int <- c(cands_int, tx_id)
        } else {
          idx1 <- which(abs(end(tx_exons) - row$Pos3) <= tol)
          if (length(idx1) == 1 && idx1 > 1 && abs(start(tx_exons)[idx1 - 1] - row$Pos1) <= tol) cands_ext <- c(cands_ext, tx_id)
          idx2 <- which(abs(end(tx_exons) - row$Pos2) <= tol)
          if (length(idx2) == 1 && idx2 > 1 && abs(start(tx_exons)[idx2 - 1] - row$Pos1) <= tol) cands_int <- c(cands_int, tx_id)
        }
      } else if (event_type == "AFE") {
        if (row$str == "+") {
          if (abs(end(tx_exons)[1] - row$Pos1) <= tol && abs(start(tx_exons)[2] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          if (abs(end(tx_exons)[1] - row$Pos2) <= tol && abs(start(tx_exons)[2] - row$Pos3) <= tol) cands_int <- c(cands_int, tx_id)
        } else {
          if (abs(start(tx_exons)[1] - row$Pos1) <= tol && abs(end(tx_exons)[2] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          if (abs(start(tx_exons)[1] - row$Pos2) <= tol && abs(end(tx_exons)[2] - row$Pos3) <= tol) cands_int <- c(cands_int, tx_id)
        }
      } else if (event_type == "ALE") {
        if (row$str == "+") {
          if (abs(end(tx_exons)[n_exons - 1] - row$Pos1) <= tol && abs(start(tx_exons)[n_exons] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          if (abs(end(tx_exons)[n_exons - 1] - row$Pos2) <= tol && abs(start(tx_exons)[n_exons] - row$Pos3) <= tol) cands_int <- c(cands_int, tx_id)
        } else {
          if (abs(start(tx_exons)[n_exons - 1] - row$Pos1) <= tol && abs(end(tx_exons)[n_exons] - row$Pos3) <= tol) cands_ext <- c(cands_ext, tx_id)
          if (abs(start(tx_exons)[n_exons - 1] - row$Pos1) <= tol && abs(end(tx_exons)[n_exons] - row$Pos2) <= tol) cands_int <- c(cands_int, tx_id)
        }
      }
    }

    valid_ext <- cands_ext[cands_ext %in% names(cds_by_tx)]
    valid_int <- cands_int[cands_int %in% names(cds_by_tx)]
    tx_id_ext <- if (length(valid_ext) > 0) valid_ext[1] else if (length(cands_ext) > 0) cands_ext[1] else NA
    tx_id_int <- if (length(valid_int) > 0) valid_int[1] else if (length(cands_int) > 0) cands_int[1] else NA

    df$tx_id_int[i] <- tx_id_int
    df$tx_id_ext[i] <- tx_id_ext

    if (!is.na(tx_id_ext) && tx_id_ext %in% names(cds_by_tx)) {
      df$prot_ext[i] <- get_aa_from_grl(cds_by_tx[[tx_id_ext]], genome)
    }
    if (!is.na(tx_id_int) && tx_id_int %in% names(cds_by_tx)) {
      df$prot_int[i] <- get_aa_from_grl(cds_by_tx[[tx_id_int]], genome)
    }

    # In silico boundary shift fallback when one partner lacks annotated CDS
    is_5prime_type <- event_type %in% c("A5SS", "AFE")
    pos_ext_target <- if (is_5prime_type) row$Pos1 else row$Pos3
    pos_int_target <- row$Pos2
    edit_side <- if ((is_5prime_type && row$str == "+") || (!is_5prime_type && row$str == "-")) "end" else "start"

    if (!is.na(tx_id_ext) && tx_id_ext %in% names(cds_by_tx) && is.na(df$prot_int[i])) {
      res_aa <- adjust_boundary_and_translate(cds_by_tx[[tx_id_ext]], row$str, pos_ext_target, pos_int_target, edit_side, tol, genome)
      df$prot_int[i] <- if (is.null(res_aa)) df$prot_ext[i] else res_aa
    }
    if (!is.na(tx_id_int) && tx_id_int %in% names(cds_by_tx) && is.na(df$prot_ext[i])) {
      res_aa <- adjust_boundary_and_translate(cds_by_tx[[tx_id_int]], row$str, pos_int_target, pos_ext_target, edit_side, tol, genome)
      df$prot_ext[i] <- if (is.null(res_aa)) df$prot_int[i] else res_aa
    }
  }
  return(df)
}

# --- 5. Main Execution Pipeline ---

if (!file.exists(opt$input)) {
  stop(paste("Input file not found:", opt$input))
}

message(paste0("[INFO] Reading filtered AS events from ", opt$input, "..."))
filteredAS <- read.csv(opt$input, stringsAsFactors = FALSE)

# Optional pre-filtering if user passes raw/loosely filtered tables
if (!is.null(opt$pval_cut) && "pval_limma" %in% colnames(filteredAS)) {
  filteredAS <- filteredAS %>% filter(!is.na(pval_limma), pval_limma < opt$pval_cut)
}
if (!is.null(opt$dlogit_cut) && "delta_logit" %in% colnames(filteredAS)) {
  filteredAS <- filteredAS %>% filter(!is.na(delta_logit), abs(delta_logit) >= opt$dlogit_cut)
}
if (!is.null(opt$min_reads) && all(c("total_reads_ctrl", "total_reads_test") %in% colnames(filteredAS))) {
  filteredAS <- filteredAS %>% filter(total_reads_ctrl >= opt$min_reads, total_reads_test >= opt$min_reads)
}

filteredAS <- standardize_as_columns(filteredAS, orgdb)

# Initialize output columns
filteredAS$tx_id_int <- NA_character_
filteredAS$tx_id_ext <- NA_character_
filteredAS$prot_int  <- NA_character_
filteredAS$prot_ext  <- NA_character_

# All 6 possible AS types (AFE & ALE will naturally be skipped if absent, e.g., in rMATS input)
event_types <- c("SES", "MXE", "A5SS", "A3SS", "AFE", "ALE")
translated_list <- list()

for (ev in event_types) {
  sub_df <- filteredAS %>% filter(Type == ev)
  if (nrow(sub_df) == 0) {
    message(paste0("[INFO] Skipping ", ev, " (0 events present in input)."))
    next
  }

  message(paste0("[INFO] Translating ", nrow(sub_df), " ", ev, " events..."))
  res_df <- switch(
    ev,
    "SES"  = translate_SES(sub_df, txdb, cds_by_tx, exons_by_tx, genome, opt$tol),
    "MXE"  = translate_MXE(sub_df, txdb, cds_by_tx, exons_by_tx, genome, opt$tol),
    "A5SS" = translate_boundary_event(sub_df, "A5SS", txdb, cds_by_tx, exons_by_tx, genome, opt$tol),
    "A3SS" = translate_boundary_event(sub_df, "A3SS", txdb, cds_by_tx, exons_by_tx, genome, opt$tol),
    "AFE"  = translate_boundary_event(sub_df, "AFE",  txdb, cds_by_tx, exons_by_tx, genome, opt$tol),
    "ALE"  = translate_boundary_event(sub_df, "ALE",  txdb, cds_by_tx, exons_by_tx, genome, opt$tol)
  )

  translated_list[[ev]] <- res_df
  out_single <- file.path(opt$output_dir, paste0(ev, "_AAseq.csv"))
  write.csv(res_df, out_single, row.names = FALSE)
  message(paste0("       -> Saved ", out_single))
}

# Combine all translated events into a single master table for Step 2 (Pair filtering)
ASall_AAseq <- bind_rows(translated_list)
out_all <- file.path(opt$output_dir, "ASall_AAseq.csv")
write.csv(ASall_AAseq, out_all, row.names = FALSE)
message(paste0("[INFO] Completed in silico translation (", nrow(ASall_AAseq), " total events). Master table saved to ", out_all))