suppressPackageStartupMessages(library(DESeq2))

input_dir <- "results/analysis"
output_dir <- "results/reversal"

a <- read.csv(file.path(input_dir, "Y537S_DMSO_vs_WT_DMSO.csv"))
b <- read.csv(file.path(input_dir, "Y537S_OTX015_vs_Y537S_DMSO.csv"))
c <- read.csv(file.path(input_dir, "Y537S_OTX015_vs_WT_DMSO.csv"))

dds <- readRDS(file.path(input_dir, "dds.rds"))

stopifnot(
  !anyDuplicated(a$gene_id),
  !anyDuplicated(b$gene_id),
  !anyDuplicated(c$gene_id)
)

select_columns <- function(d, prefix) {
  d <- d[, c("gene_id", "log2FoldChange",
             "wald_padj", "significant")]
  names(d)[-1] <- paste0(prefix, names(d)[-1])
  d
}

x <- Reduce(
  function(u, v) merge(u, v, by = "gene_id"),
  list(
    select_columns(a, "mutation_"),
    select_columns(b, "treatment_"),
    select_columns(c, "residual_")
  )
)

coef <- as.data.frame(
  mcols(dds)[, c(
    "condition_Y537S_DMSO_vs_WT_DMSO",
    "condition_Y537S_OTX015_vs_WT_DMSO"
  )]
)

rownames(coef) <- rownames(dds)

x$mutation_unshrunken <- coef[x$gene_id, 1]
x$residual_unshrunken <- coef[x$gene_id, 2]

x$treatment_unshrunken <-
  x$residual_unshrunken - x$mutation_unshrunken

x$both_significant <-
  !is.na(x$mutation_significant) &
  !is.na(x$treatment_significant) &
  x$mutation_significant &
  x$treatment_significant

x$opposite_direction <-
  x$both_significant &
  !is.na(x$mutation_log2FoldChange) &
  !is.na(x$treatment_log2FoldChange) &
  x$mutation_log2FoldChange *
    x$treatment_log2FoldChange < 0

x$closer_to_WT <-
  !is.na(x$mutation_unshrunken) &
  !is.na(x$residual_unshrunken) &
  abs(x$residual_unshrunken) <
    abs(x$mutation_unshrunken)

x$opposite_unshrunken <-
  !is.na(x$mutation_unshrunken) &
  !is.na(x$treatment_unshrunken) &
  x$mutation_unshrunken *
    x$treatment_unshrunken < 0

x$reversal_candidate <-
  x$opposite_direction &
  x$opposite_unshrunken &
  x$closer_to_WT

candidates <- x[x$opposite_direction, ]
closer <- candidates[candidates$reversal_candidate, ]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  x,
  file.path(output_dir, "all_genes_reversal_analysis.csv"),
  row.names = FALSE
)

write.csv(
  candidates,
  file.path(output_dir, "opposite_direction_331_genes.csv"),
  row.names = FALSE
)

write.csv(
  closer,
  file.path(output_dir, "closer_to_WT_candidates.csv"),
  row.names = FALSE
)

cat("Total genes:", nrow(x), "\n")
cat("Significant in both:", sum(x$both_significant), "\n")
cat("Opposite-direction candidates:",
    nrow(candidates), "\n")
cat("Opposite-direction and closer to WT:",
    nrow(closer), "\n")
cat("Opposite-direction but not closer:",
    sum(candidates$opposite_unshrunken &
        !candidates$closer_to_WT), "\n")

cat("\nOutput directory:", output_dir, "\n")
