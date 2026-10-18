suppressPackageStartupMessages({
  library(msigdbr)
  library(fgsea)
})

input_dir <- "results/analysis"
output_dir <- "results/enrichment"

annotation <- read.csv(
  "results/reversal/all_genes_reversal_analysis_annotated.csv"
)

annotation <- annotation[
  annotation$gene_type == "protein_coding",
]

strip_version <- function(x) {
  sub("[.][0-9]+$", "", x)
}

universe <- unique(strip_version(annotation$gene_id))

h <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

h$ensembl_gene <- strip_version(h$ensembl_gene)

pathways <- lapply(
  split(h$ensembl_gene, h$gs_name),
  function(ids) intersect(unique(na.omit(ids)), universe)
)

files <- c(
  mutation = "Y537S_DMSO_vs_WT_DMSO.csv",
  treatment = "Y537S_OTX015_vs_Y537S_DMSO.csv"
)

for (comparison in names(files)) {

  x <- read.csv(
    file.path(input_dir, files[[comparison]])
  )

  x$ensembl_base <- strip_version(x$gene_id)

  x <- x[
    x$ensembl_base %in% universe &
      is.finite(x$wald_stat),
  ]

  stopifnot(!anyDuplicated(x$ensembl_base))

  ranks <- x$wald_stat
  names(ranks) <- x$ensembl_base

  ranks <- sort(ranks, decreasing = TRUE)

  set.seed(2026)

  fg <- fgseaMultilevel(
    pathways = pathways,
    stats = ranks,
    minSize = 10,
    maxSize = 500,
    eps = 0
  )

  fg <- as.data.frame(fg)

  fg$leadingEdge <- vapply(
    fg$leadingEdge,
    function(ids) paste(ids, collapse = ";"),
    character(1)
  )

  fg <- fg[
    order(fg$padj, fg$pval),
    ,
    drop = FALSE
  ]

  output <- file.path(
    output_dir,
    paste0("hallmark_fgsea_", comparison, ".csv")
  )

  write.csv(fg, output, row.names = FALSE)

  cat("\n===== ", comparison, " =====\n", sep = "")
  cat("Ranked genes:", length(ranks), "\n")
  cat("Pathways tested:", nrow(fg), "\n")
  cat("Significant pathways (FDR < 0.05):",
      sum(fg$padj < 0.05, na.rm = TRUE), "\n")

  cat("\nTOP 10 PATHWAYS\n")

  print(
    head(
      fg[, c(
        "pathway",
        "size",
        "NES",
        "pval",
        "padj"
      )],
      10
    ),
    row.names = FALSE
  )

  cat("\nSaved:", output, "\n")
}
