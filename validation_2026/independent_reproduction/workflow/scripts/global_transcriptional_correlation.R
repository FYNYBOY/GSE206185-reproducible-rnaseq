input <- "results/reversal/all_genes_reversal_analysis_annotated.csv"

output <- "results/enrichment/global_transcriptional_correlation_validation.csv"

x <- read.csv(input, stringsAsFactors = FALSE)

required <- c(
  "gene_id",
  "gene_type",
  "mutation_unshrunken",
  "treatment_unshrunken"
)

stopifnot(all(required %in% names(x)))
stopifnot(!anyDuplicated(x$gene_id))

x <- x[
  !is.na(x$gene_type) &
  x$gene_type == "protein_coding",
  ,
  drop = FALSE
]

x <- x[
  is.finite(x$mutation_unshrunken) &
  is.finite(x$treatment_unshrunken),
  ,
  drop = FALSE
]

mutation <- x$mutation_unshrunken
treatment <- x$treatment_unshrunken

opposite <- sum(mutation * treatment < 0)
same <- sum(mutation * treatment > 0)
zero <- sum(mutation * treatment == 0)

stopifnot(
  zero == 0,
  opposite + same == nrow(x)
)

result <- data.frame(
  genes_analyzed = nrow(x),
  pearson_r = cor(mutation, treatment, method = "pearson"),
  spearman_rho = cor(mutation, treatment, method = "spearman"),
  opposite_direction_genes = opposite,
  opposite_direction_percent = 100 * opposite / nrow(x),
  same_direction_genes = same
)

write.csv(result, output, row.names = FALSE)

print(result, row.names = FALSE)
cat("\nValidation file:", output, "\n")
