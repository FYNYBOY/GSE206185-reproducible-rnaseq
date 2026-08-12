#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

project_dir <- normalizePath(".", mustWork = TRUE)

table_dir <- file.path(
  project_dir,
  "tables",
  "main"
)

source_dir <- file.path(
  project_dir,
  "results",
  "source_data"
)

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cat("Table 2: Software, references, and key parameters\n")
cat("Started:", format(Sys.time()), "\n\n")

table2 <- data.frame(
  Category = c(
    "Raw-data retrieval",
    "FASTQ conversion",
    "Sequence QC",
    "QC aggregation",
    "FASTQ statistics",
    "Reference annotation",
    "Genome assembly",
    "Transcript quantification",
    "Salmon index k-mer length",
    "Salmon mapping mode",
    "Library-type handling",
    "R",
    "Bioconductor",
    "tximport",
    "tximport abundance-to-count method",
    "DESeq2",
    "DESeq2 design",
    "DESeq2 test",
    "DESeq2 dispersion fit",
    "Low-expression filtering",
    "Fold-change shrinkage",
    "Gene annotation",
    "GO-BP/KEGG enrichment",
    "Hallmark gene sets",
    "GSEA engine",
    "GSEA ranking metric",
    "GSEA gene-set size",
    "Differential-expression threshold",
    "Hallmark GSEA threshold",
    "Heatmap transformation",
    "Heatmap distance",
    "Heatmap linkage",
    "Version control"
  ),

  Software_or_resource = c(
    "SRA Toolkit prefetch",
    "SRA Toolkit fasterq-dump",
    "FastQC",
    "MultiQC",
    "SeqKit",
    "GENCODE",
    "GRCh38 primary assembly",
    "Salmon",
    "Salmon",
    "Salmon selective alignment",
    "Automatic inference",
    "R",
    "Bioconductor",
    "tximport",
    "tximport",
    "DESeq2",
    "DESeq2",
    "DESeq2",
    "DESeq2",
    "DESeq2 preprocessing",
    "apeglm",
    "AnnotationDbi / org.Hs.eg.db",
    "clusterProfiler",
    "msigdbr / MSigDB Hallmark collection",
    "fgsea",
    "DESeq2 Wald statistic",
    "fgseaMultilevel",
    "DESeq2 + apeglm",
    "fgsea",
    "DESeq2 VST",
    "Euclidean",
    "Complete linkage",
    "Git"
  ),

  Version_or_parameter = c(
    "3.4.1",
    "3.4.1",
    "0.12.1",
    "1.35",
    "2.13.0",
    "release 25",
    "GRCh38",
    "2.4.1",
    "k = 31",
    "default selective-alignment mode",
    "SR for all six libraries",
    "4.4.3",
    "3.20",
    "1.34.0",
    "countsFromAbundance = lengthScaledTPM",
    "1.46.0",
    "~ condition",
    "Wald",
    "parametric",
    "counts >= 10 in at least 2 samples",
    "1.28.0",
    "AnnotationDbi 1.68.0 / org.Hs.eg.db 3.20.0",
    "clusterProfiler 4.14.0",
    "26.1.0; H collection",
    "1.32.2",
    "signed Wald statistic",
    "15–500 genes; eps = 0",
    "FDR < 0.05 and |shrunken log₂FC| ≥ 1",
    "FDR < 0.05",
    "variance-stabilizing transformation",
    "Euclidean",
    "complete",
    "version-controlled workflow"
  ),

  stringsAsFactors = FALSE
)

fwrite(
  table2,
  file.path(
    table_dir,
    "Table_2_software_reference_parameters.tsv"
  ),
  sep = "\t"
)

fwrite(
  table2,
  file.path(
    source_dir,
    "Table_2_software_reference_parameters_source_data.tsv"
  ),
  sep = "\t"
)

cat("Table 2 written successfully.\n")
cat("Rows:", nrow(table2), "\n")
cat("Completed:", format(Sys.time()), "\n")
