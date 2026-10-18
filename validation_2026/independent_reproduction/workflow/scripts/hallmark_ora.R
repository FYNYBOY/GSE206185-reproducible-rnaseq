suppressPackageStartupMessages(library(msigdbr))

input_dir <- "results/reversal"
output_dir <- "results/enrichment"

all <- read.csv(
  file.path(input_dir, "all_genes_reversal_analysis_annotated.csv")
)

selected <- read.csv(
  file.path(input_dir, "closer_to_WT_candidates_annotated.csv")
)

strip_version <- function(x) {
  sub("[.][0-9]+$", "", x)
}

universe <- unique(strip_version(
  all$gene_id[all$gene_type == "protein_coding"]
))

candidates <- unique(strip_version(
  selected$gene_id[selected$gene_type == "protein_coding"]
))

stopifnot(
  !anyDuplicated(universe),
  !anyDuplicated(candidates),
  all(candidates %in% universe)
)

h <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

h$ensembl_gene <- strip_version(h$ensembl_gene)

pathways <- split(h$ensembl_gene, h$gs_name)

N <- length(universe)
n <- length(candidates)

results <- do.call(
  rbind,
  lapply(names(pathways), function(p) {

    genes <- intersect(
      unique(na.omit(pathways[[p]])),
      universe
    )

    M <- length(genes)
    k <- sum(candidates %in% genes)

    pval <- if (M > 0) {
      phyper(
        k - 1,
        M,
        N - M,
        n,
        lower.tail = FALSE
      )
    } else {
      1
    }

    overlap_ids <- intersect(candidates, genes)

    data.frame(
      pathway = p,
      overlap = k,
      pathway_size = M,
      candidate_total = n,
      background_total = N,
      expected_overlap = n * M / N,
      fold_enrichment = if (M > 0) {
        k / (n * M / N)
      } else {
        NA_real_
      },
      overlapping_ensembl_ids = paste(
        overlap_ids,
        collapse = ";"
      ),
      pvalue = pval,
      stringsAsFactors = FALSE
    )
  })
)

results$padj <- p.adjust(
  results$pvalue,
  method = "BH"
)

results <- results[
  order(results$padj, results$pvalue),
  ,
  drop = FALSE
]

stopifnot(
  nrow(results) == 50,
  sum(results$overlap > 0) <= 50
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_dir,
  "hallmark_ORA_306_closer_to_WT.csv"
)

write.csv(
  results,
  output_file,
  row.names = FALSE
)

cat("===== HALLMARK ENRICHMENT RESULTS =====\n")
cat("Background genes:", N, "\n")
cat("Candidate genes:", n, "\n")
cat("Pathways tested:", nrow(results), "\n")
cat("Pathways with FDR < 0.05:",
    sum(results$padj < 0.05), "\n")

cat("\n===== TOP 15 PATHWAYS =====\n")

print(
  head(
    results[, c(
      "pathway",
      "overlap",
      "pathway_size",
      "fold_enrichment",
      "pvalue",
      "padj"
    )],
    15
  ),
  row.names = FALSE
)

cat("\nSaved:", output_file, "\n")
