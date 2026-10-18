input_dir <- "results/enrichment"

mutation <- read.csv(
  file.path(input_dir, "hallmark_fgsea_mutation.csv")
)

treatment <- read.csv(
  file.path(input_dir, "hallmark_fgsea_treatment.csv")
)

stopifnot(
  !anyDuplicated(mutation$pathway),
  !anyDuplicated(treatment$pathway)
)

a <- mutation[, c("pathway", "NES", "padj")]
b <- treatment[, c("pathway", "NES", "padj")]

names(a) <- c("pathway", "NES_mutation", "padj_mutation")
names(b) <- c("pathway", "NES_treatment", "padj_treatment")

x <- merge(a, b, by = "pathway")

x$significant_both <- (
  !is.na(x$padj_mutation) &
  !is.na(x$padj_treatment) &
  x$padj_mutation < 0.05 &
  x$padj_treatment < 0.05
)

x$opposite_NES <- (
  !is.na(x$NES_mutation) &
  !is.na(x$NES_treatment) &
  x$NES_mutation * x$NES_treatment < 0
)

x$opposite_significant <- (
  x$significant_both & x$opposite_NES
)

x <- x[
  order(
    -as.integer(x$opposite_significant),
    pmax(x$padj_mutation, x$padj_treatment)
  ),
]

rownames(x) <- NULL

stopifnot(
  nrow(x) == 50,
  !anyNA(x$opposite_significant)
)

output <- file.path(
  input_dir,
  "hallmark_fgsea_comparison_validation.csv"
)

write.csv(x, output, row.names = FALSE)

cat("Pathways compared:", nrow(x), "\n")
cat("Opposite NES:", sum(x$opposite_NES), "\n")
cat("Significant in both:", sum(x$significant_both), "\n")
cat("Opposite and significant:", sum(x$opposite_significant), "\n")
cat("Validation file:", output, "\n")
