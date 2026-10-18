suppressPackageStartupMessages({
  library(rtracklayer)
  library(data.table)
})

input_dir <- "results/reversal"
gtf_file <- "reference/gencode.v25.annotation.gtf.gz"

stopifnot(file.exists(gtf_file))

gtf <- import(gtf_file)

genes <- as.data.frame(
  gtf[gtf$type == "gene"]
)

annotation <- unique(
  genes[, c("gene_id", "gene_name", "gene_type")]
)

stopifnot(
  !anyDuplicated(annotation$gene_id)
)

files <- c(
  "all_genes_reversal_analysis.csv",
  "opposite_direction_331_genes.csv",
  "closer_to_WT_candidates.csv"
)

for (filename in files) {

  input_file <- file.path(input_dir, filename)

  stopifnot(file.exists(input_file))

  x <- fread(input_file, data.table = FALSE)

  stopifnot(
    "gene_id" %in% names(x),
    !anyDuplicated(x$gene_id)
  )

  idx <- match(x$gene_id, annotation$gene_id)

  stopifnot(!anyNA(idx))

  x$gene_name <- annotation$gene_name[idx]
  x$gene_type <- annotation$gene_type[idx]

  stopifnot(
    !anyNA(x$gene_name),
    !anyNA(x$gene_type)
  )

  output_file <- file.path(
    input_dir,
    sub("\\.csv$", "_annotated.csv", filename)
  )

  # Regenerate annotations when Snakemake schedules this rule.
  # Write to a temporary file first, then replace the completed output.
  temporary_file <- paste0(output_file, ".tmp")

  fwrite(x, temporary_file)

  if (!file.rename(temporary_file, output_file)) {
    stop("Failed to replace annotation output: ", output_file)
  }

  cat(
    "Created:", output_file,
    "| Genes:", nrow(x),
    "\n"
  )
}

cat("Annotation step completed.\n")
