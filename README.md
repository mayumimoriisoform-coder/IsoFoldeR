# IsoFoldeR: Functional Prioritization of Alternative Splicing Isoforms

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![R](https://img.shields.io/badge/R-%3E%3D%204.3.1-276DC3.svg)](https://www.r-project.org/)

An R-based bioinformatics pipeline to filter statistically and biologically significant alternative splicing (AS) events, reconstruct full-length coding sequences (CDS) via transcript matching and *in silico* translation, and export paired protein-coding isoform FASTA sequences for downstream subcellular localization, domain architecture, and 3D structural profiling.

In this release, the pipeline automates differential splicing filtering, *in silico* CDS reconstruction, and paired FASTA generation (`Steps 1–3`), producing a curated set of protein-coding isoform pairs ready for direct submission to **DeepLoc**, **InterProScan**, and **AlphaFold** web servers/CLI.

---

## Table of Contents
- [Workflow Overview](#workflow-overview)
- [Repository Structure](#repository-structure)
- [Installation & Dependencies](#installation--dependencies)
- [Usage](#usage)
  - [Step 1a: Differential Splicing Filtering](#step-1a-differential-splicing-filtering)
  - [Step 1b: Transcript Matching & In Silico Translation](#step-1b-transcript-matching--in-silico-translation)
  - [Step 2: Protein-Coding Pair Selection & FASTA Export](#step-2-protein-coding-pair-selection--fasta-export)
  - [Step 3: Downstream Functional & Structural Profiling](#step-3-downstream-functional--structural-profiling)
- [Future Roadmap (v2.0)](#future-roadmap-v20)

---

## Workflow Overview

<!-- Uncomment and update the path once you upload your workflow figure to docs/ -->
<!-- ![Pipeline Workflow](docs/workflow_overview.png) -->

1. **Differential Splicing Filtering (`Step 1a`)**: Evaluates splicing changes in logit-transformed $\Psi$ space ($\Delta\text{logit}(\Psi)$) alongside $\Delta\Psi$, junction read depth, and statistical significance (rMATS FDR or empirical Bayes moderated *t*-statistics via `limma`). Supports both **rMATS** (`SE`, `MXE`, `A3SS`, `A5SS`) and **custom event tables** (`SES`, `MXE`, `A3SS`, `A5SS`, `AFE`, `ALE`).
2. ***In Silico* Translation (`Step 1b`)**: Maps splicing coordinates to reference transcript annotations (`UCSC TxDb` / `BSgenome`) to retrieve matched exclusion (`ext`) and inclusion (`int`) isoform pairs, performing exon-level *in silico* CDS editing when one partner lacks an annotated CDS.
3. **Protein-Coding Pair Filtering & FASTA Export (`Step 2`)**: Classifies isoform pairs into `Both Protein-coding`, `Truncated / PTC (<50% AA length)`, `Non-coding Isoform`, or `Unknown`, filters for pairs with altered amino acid sequences, and exports paired sequences in FASTA format (`>PairID|GeneSymbol|ext` and `>PairID|GeneSymbol|int`).
4. **Functional & Structural Profiling (`Step 3`)**: Uses the exported FASTA file as direct input for subcellular localization prediction (**DeepLoc 2.1**), functional domain annotation (**InterProScan**), and 3D structural comparison (**AlphaFold Database / AlphaFold3**).

---

## Repository Structure

```text
IsoFoldeR/
├── README.md
├── LICENSE
├── scripts/
│   ├── 01_AS_Filter_for_rMATS.R        # Step 1a: Filter standard rMATS output (*.MATS.JC.txt)
│   ├── 01_AS_Filter_custom.R           # Step 1a (Alt): Filter custom 6-type AS tables with limma & liftOver
│   ├── 02_AS_in_silico_translation.R   # Step 1b: Transcript matching & in silico CDS translation
│   └── 03_AS_AA_select.R               # Step 2: Filter coding pairs & export paired FASTA
├── example_data                        # Minimal test datasets for quick verification
└── docs/                               # Workflow diagrams and supplementary documentation
```

# Installation & Dependencies
R Environment (R >= 4.3.1)
Install the required CRAN and Bioconductor packages in R:

# CRAN packages
install.packages(c("getopt", "optparse", "dplyr", "ggplot2", "ggrepel"))

# Bioconductor core packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "Biostrings",
  "GenomicFeatures",
  "GenomicRanges",
  "IRanges",
  "rtracklayer",
  "limma"
))

# Reference genome & annotation packages (Mouse mm39 / Human hg38)
BiocManager::install(c(
  "TxDb.Mmusculus.UCSC.mm39.knownGene",
  "BSgenome.Mmusculus.UCSC.mm39",
  "org.Mm.eg.db",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "BSgenome.Hsapiens.UCSC.hg38",
  "org.Hs.eg.db"
))


# Usage
All scripts accept command-line arguments. Run any script with --help to inspect available options.

## Step 1a: Differential Splicing Filtering
### Option A: From rMATS output (SE, MXE, A3SS, A5SS)

Rscript scripts/01_AS_Filter_for_rMATS.R \
  --input_dir path/to/rmats_output \
  --output_dir results/01_filtered_AS \
  --fdr 0.05 \
  --dpsi 0.10 \
  --dlogit 0.80 \
  --min_reads 20

### Option B: From custom 6-type AS tables (SES, MXE, A3SS, A5SS, AFE, ALE)

Rscript scripts/01_AS_Filter_custom.R \
  --input path/to/AS_noFilter.csv \
  --output_dir results/01_filtered_AS \
  --dpsi 0.05 \
  --dlogit 0.693 \
  --min_reads 20

(Optional: add --chain path/to/mm10ToMm39.over.chain if coordinate liftOver is required.)

Primary Output: results/01_filtered_AS/ASall_filtered.csv and event-type summary plots (AS_types_summary.pdf).

## Step 1b: Transcript Matching & In Silico Translation
Reconstructs full-length amino acid sequences for exclusion (prot_ext) and inclusion (prot_int) isoforms:

Rscript scripts/02_AS_in_silico_translation.R \
  --input results/01_filtered_AS/ASall_filtered.csv \
  --output_dir results/02_AA_sequences \
  --species mm39 \
  --tol 2

(Use --species hg38 for human datasets.)

Primary Output: results/02_AA_sequences/ASall_AAseq.csv (and individual <EVENT>_AAseq.csv tables).

## Step 2: Protein-Coding Pair Selection & FASTA Export
Filters for valid protein-coding isoform pairs (N-terminal Methionine, length ratio between 0.5 and 2.0 to exclude NMD/truncated candidates, and non-identical amino acid sequences) and exports a multi-FASTA file:

Rscript scripts/03_AS_AA_select.R \
  --input results/02_AA_sequences/ASall_AAseq.csv \
  --output_dir results/03_selected_pairs \
  --min_len_ratio 0.5 \
  --max_len_ratio 2.0 \
  --export_fasta TRUE

Primary Outputs:

results/03_selected_pairs/selected_isoforms.fasta — Paired sequences formatted as >PairID|GeneSymbol|ext and >PairID|GeneSymbol|int.

results/03_selected_pairs/AS_AA_select.csv — Complete metadata and sequence table for selected candidates.

results/03_selected_pairs/category_summary.csv — Breakdown of coding vs. non-coding/truncated splicing events.


## Step 3: Downstream Functional & Structural Profiling
Submit results/03_selected_pairs/selected_isoforms.fasta directly to the following tools to evaluate isoform-specific functional divergence:Subcellular Localization: DeepLoc — Compare localization probability shifts between ext and int isoforms.Protein Domains & Motifs: InterProScan — Identify gained/lost functional domains, intrinsically disordered regions, and post-translational modification sites.3D Structure Comparison: AlphaFold Protein Structure Database / AlphaFold Server (AF3).

# Future Roadmap
(Test run)
Note that these scripts were modified from original R scripts for a general use. Example data should be included and tested.

(v2.0)
Planned developments for upcoming releases include:End-to-End Batch Automation: Wrapping CLI executions of DeepLoc, InterProScan, AlphaFold3, and US-align into an automated workflow. Machine Learning Prioritization: Integrating experimentally validated functional isoform scores and structural divergence metrics ($\Delta\text{PAE}$, $\Delta\text{pLDDT}$, TM-score) into a unified composite ranking model.

# Citation (to be updated)
If you use this pipeline in your research, please cite:

. (). . <Journal / BioRxiv>. DOI: <pending>

# License
This project is licensed under the MIT License - see the LICENSE file for details.




