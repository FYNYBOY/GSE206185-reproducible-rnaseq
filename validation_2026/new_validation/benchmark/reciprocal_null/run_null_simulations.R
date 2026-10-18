suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
})

args <- commandArgs(trailingOnly = TRUE)
target <- as.integer(args[1])
stopifnot(length(target) == 1, !is.na(target), target >= 1)

folder <- "benchmark/reciprocal_null"
output <- file.path(folder, "GSE206185_null_simulations.csv")

p <- readRDS(
  file.path(folder, "GSE206185_null_parameters.rds")
)

metadata <- data.frame(
  condition = factor(
    p$condition,
    levels = c("WT_DMSO", "Y537S_DMSO", "Y537S_OTX015")
  ),
  row.names = colnames(p$mu)
)

completed <- if (file.exists(output)) {
  read.csv(output)$simulation
} else {
  integer()
}

for (i in seq_len(target)) {

  if (i %in% completed) next

  start <- Sys.time()
  set.seed(202600 + i)

  simulated <- matrix(
    rnbinom(
      length(p$mu),
      mu = as.vector(p$mu),
      size = rep(1 / p$dispersion, ncol(p$mu))
    ),
    nrow = nrow(p$mu),
    dimnames = dimnames(p$mu)
  )

  dds <- suppressMessages(DESeqDataSetFromMatrix(
    countData = simulated,
    colData = metadata,
    design = ~ condition
  ))

  sizeFactors(dds) <- p$size_factors

  dds <- DESeq(dds, fitType = "parametric", quiet = TRUE)

  mname <- "condition_Y537S_DMSO_vs_WT_DMSO"

  mr <- results(dds, name = mname, alpha = 0.05)

  ms <- suppressMessages(
    lfcShrink(dds, coef = mname, type = "apeglm")
  )

  dt <- dds
  dt$condition <- relevel(dt$condition, ref = "Y537S_DMSO")
  dt <- DESeq(dt, fitType = "parametric", quiet = TRUE)

  tname <- "condition_Y537S_OTX015_vs_Y537S_DMSO"

  tr <- results(dt, name = tname, alpha = 0.05)

  ts <- suppressMessages(
    lfcShrink(dt, coef = tname, type = "apeglm")
  )

  mutation_sig <- (
    !is.na(mr$padj) &
    mr$padj < 0.05 &
    abs(ms$log2FoldChange) >= 1
  )

  treatment_sig <- (
    !is.na(tr$padj) &
    tr$padj < 0.05 &
    abs(ts$log2FoldChange) >= 1
  )

  opposite <- (
    mutation_sig &
    treatment_sig &
    ms$log2FoldChange * ts$log2FoldChange < 0
  )

  coefficients <- as.data.frame(mcols(dds)[, c(
    "condition_Y537S_DMSO_vs_WT_DMSO",
    "condition_Y537S_OTX015_vs_WT_DMSO"
  )])

  mutation <- coefficients[[1]]
  residual <- coefficients[[2]]
  treatment <- residual - mutation

  closer <- (
    opposite &
    mutation * treatment < 0 &
    abs(residual) < abs(mutation)
  )

  record <- data.frame(
    simulation = i,
    mutation_significant = sum(mutation_sig, na.rm = TRUE),
    treatment_significant = sum(treatment_sig, na.rm = TRUE),
    opposite_direction = sum(opposite, na.rm = TRUE),
    closer_to_WT = sum(closer, na.rm = TRUE),
    elapsed_seconds = round(
      as.numeric(difftime(Sys.time(), start, units = "secs")), 1
    )
  )

  write.table(
    record,
    output,
    sep = ",",
    row.names = FALSE,
    col.names = !file.exists(output),
    append = file.exists(output),
    quote = FALSE
  )

  cat(
    sprintf(
      "Simulation %d: mutation=%d, treatment=%d, opposite=%d, closer=%d, seconds=%.1f\n",
      i,
      record$mutation_significant,
      record$treatment_significant,
      record$opposite_direction,
      record$closer_to_WT,
      record$elapsed_seconds
    )
  )
  flush.console()
}

all_results <- read.csv(output)
all_results <- all_results[
  order(all_results$simulation),
]

cat("\n=== Completed null simulations ===\n")
cat("Replicates:", nrow(all_results), "\n")

print(summary(all_results[, c(
  "mutation_significant",
  "treatment_significant",
  "opposite_direction",
  "closer_to_WT"
)]))

cat("\nObserved opposite-direction genes: 329\n")
cat("Observed closer-to-WT candidates: 305\n")

cat("\nSimulations reaching observed counts:\n")
cat("Opposite-direction:",
    sum(all_results$opposite_direction >= 329), "\n")
cat("Closer-to-WT:",
    sum(all_results$closer_to_WT >= 305), "\n")

cat("\nResults saved:", output, "\n")
