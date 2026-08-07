#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(rtracklayer)
  library(data.table)
})

options(stringsAsFactors = FALSE)

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

metadata_file <- file.path(
  project_dir,
  "data",
  "metadata",
  "samples.csv"
)

gtf_file <- file.path(
  project_dir,
  "reference",
  "gencode_v25",
  "gencode.v25.annotation.gtf.gz"
)

salmon_dir <- file.path(
  project_dir,
  "results",
  "salmon"
)

output_dir <- file.path(
  project_dir,
  "results",
  "deseq2"
)

source_dir <- file.path(
  project_dir,
  "results",
  "source_data"
)

table_dir <- file.path(
  project_dir,
  "tables",
  "main"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "01_tximport_deseq2.log")

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("tximport and DESeq2 workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

if (!file.exists(metadata_file)) {
  stop("Metadata file not found: ", metadata_file)
}

samples <- fread(metadata_file, data.table = FALSE)

required_columns <- c(
  "sample_id",
  "sra_run",
  "condition",
  "esr1_status",
  "treatment",
  "replicate",
  "layout"
)

missing_columns <- setdiff(required_columns, colnames(samples))

if (length(missing_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

if (anyDuplicated(samples$sample_id)) {
  stop("Duplicate sample_id values detected.")
}

if (anyDuplicated(samples$sra_run)) {
  stop("Duplicate sra_run values detected.")
}

samples$condition <- factor(
  samples$condition,
  levels = c(
    "WT_DMSO",
    "Y537S_DMSO",
    "Y537S_OTX015"
  )
)

if (any(is.na(samples$condition))) {
  stop("Unexpected condition values detected in metadata.")
}

rownames(samples) <- samples$sample_id

cat("Samples loaded:", nrow(samples), "\n")
print(samples)
cat("\n")

quant_files <- file.path(
  salmon_dir,
  samples$sra_run,
  "quant.sf"
)

names(quant_files) <- samples$sample_id

missing_quant <- quant_files[!file.exists(quant_files)]

if (length(missing_quant) > 0) {
  stop(
    "Missing quant.sf files:\n",
    paste(missing_quant, collapse = "\n")
  )
}

empty_quant <- quant_files[file.info(quant_files)$size == 0]

if (length(empty_quant) > 0) {
  stop(
    "Empty quant.sf files:\n",
    paste(empty_quant, collapse = "\n")
  )
}

cat("All Salmon quantification files verified.\n\n")

if (!file.exists(gtf_file)) {
  stop("GENCODE GTF not found: ", gtf_file)
}

cat("Importing GENCODE v25 annotation...\n")

gtf <- import(gtf_file)

tx_rows <- gtf$type == "transcript"

tx2gene <- unique(
  data.frame(
    transcript_id = gtf$transcript_id[tx_rows],
    gene_id = gtf$gene_id[tx_rows],
    stringsAsFactors = FALSE
  )
)

tx2gene <- tx2gene[
  !is.na(tx2gene$transcript_id) &
    !is.na(tx2gene$gene_id),
  ,
  drop = FALSE
]

tx2gene <- unique(tx2gene)

if (nrow(tx2gene) == 0) {
  stop("No transcript-to-gene mappings were generated.")
}

cat("Transcript-to-gene mappings:", nrow(tx2gene), "\n\n")

fwrite(
  tx2gene,
  file.path(source_dir, "gencode_v25_tx2gene.tsv"),
  sep = "\t"
)

cat("Importing Salmon quantifications with tximport...\n")

txi <- tximport(
  files = quant_files,
  type = "salmon",
  tx2gene = tx2gene,
  ignoreAfterBar = TRUE,
  countsFromAbundance = "lengthScaledTPM"
)

cat("Imported genes:", nrow(txi$counts), "\n")
cat("Imported samples:", ncol(txi$counts), "\n\n")

if (!identical(colnames(txi$counts), rownames(samples))) {
  stop("Sample order mismatch between tximport output and metadata.")
}

write_matrix <- function(matrix_object, filename) {
  output <- data.frame(
    gene_id = rownames(matrix_object),
    matrix_object,
    check.names = FALSE
  )

  fwrite(
    output,
    filename,
    sep = "\t"
  )
}

write_matrix(
  txi$counts,
  file.path(source_dir, "tximport_gene_counts_lengthScaledTPM.tsv")
)

write_matrix(
  txi$abundance,
  file.path(source_dir, "tximport_gene_TPM.tsv")
)

write_matrix(
  txi$length,
  file.path(source_dir, "tximport_gene_effective_lengths.tsv")
)

coldata <- samples[
  ,
  c(
    "condition",
    "esr1_status",
    "treatment",
    "replicate",
    "sra_run"
  ),
  drop = FALSE
]

dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = coldata,
  design = ~ condition
)

genes_before_filtering <- nrow(dds)

keep <- rowSums(counts(dds) >= 10) >= 2

dds <- dds[keep, ]

genes_after_filtering <- nrow(dds)

cat("Genes before filtering:", genes_before_filtering, "\n")
cat("Genes after filtering:", genes_after_filtering, "\n")
cat(
  "Genes removed:",
  genes_before_filtering - genes_after_filtering,
  "\n\n"
)

cat("Running DESeq2...\n")

dds <- DESeq(
  dds,
  test = "Wald",
  fitType = "parametric",
  quiet = FALSE
)

cat("DESeq2 completed.\n\n")

cat("Applying variance-stabilizing transformation...\n")

vsd <- vst(
  dds,
  blind = FALSE
)

cat("VST completed.\n\n")

normalized_counts <- counts(
  dds,
  normalized = TRUE
)

vst_matrix <- assay(vsd)

write_matrix(
  normalized_counts,
  file.path(source_dir, "DESeq2_normalized_counts.tsv")
)

write_matrix(
  vst_matrix,
  file.path(source_dir, "DESeq2_VST_matrix.tsv")
)

saveRDS(
  txi,
  file.path(output_dir, "tximport_object.rds")
)

saveRDS(
  dds,
  file.path(output_dir, "dds_DESeq2.rds")
)

saveRDS(
  vsd,
  file.path(output_dir, "vsd_DESeq2.rds")
)

saveRDS(
  samples,
  file.path(output_dir, "sample_metadata.rds")
)

saveRDS(
  tx2gene,
  file.path(output_dir, "tx2gene_gencode_v25.rds")
)

summary_table <- data.frame(
  metric = c(
    "samples",
    "transcript_to_gene_mappings",
    "genes_imported",
    "genes_before_filtering",
    "genes_after_filtering",
    "genes_removed"
  ),
  value = c(
    nrow(samples),
    nrow(tx2gene),
    nrow(txi$counts),
    genes_before_filtering,
    genes_after_filtering,
    genes_before_filtering - genes_after_filtering
  )
)

fwrite(
  summary_table,
  file.path(table_dir, "Table_4_tximport_DESeq2_summary.tsv"),
  sep = "\t"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo_tximport_DESeq2.txt")
)

cat("Workflow completed:", format(Sys.time()), "\n")
cat("Log:", log_file, "\n")
