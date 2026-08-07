#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

gsea_file <- file.path(
  project_dir,
  "results/source_data/Hallmark_GSEA_significant_pathways.tsv"
)

de_dir <- file.path(
  project_dir,
  "results/deseq2/contrasts"
)

source_dir <- file.path(
  project_dir,
  "results/source_data"
)

table_dir <- file.path(
  project_dir,
  "tables/supplementary"
)

dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

gsea <- fread(gsea_file, data.table = FALSE)

target_pathways <- c(
  "HALLMARK_ESTROGEN_RESPONSE_EARLY",
  "HALLMARK_ESTROGEN_RESPONSE_LATE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MYC_TARGETS_V2",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_HYPOXIA"
)

contrast_mut <- "Y537S_DMSO_vs_WT_DMSO"
contrast_otx <- "Y537S_OTX015_vs_Y537S_DMSO"

gsea <- gsea[
  gsea$pathway %in% target_pathways &
  gsea$contrast %in% c(contrast_mut, contrast_otx),
  ,
  drop = FALSE
]

parse_leading_edge <- function(x) {
  if (is.na(x) || x == "") {
    return(character(0))
  }

  unique(
    trimws(
      unlist(
        strsplit(x, ";", fixed = TRUE)
      )
    )
  )
}

de_mut <- fread(
  file.path(
    de_dir,
    paste0(contrast_mut, "_all_genes.tsv")
  ),
  data.table = FALSE
)

de_otx <- fread(
  file.path(
    de_dir,
    paste0(contrast_otx, "_all_genes.tsv")
  ),
  data.table = FALSE
)

de_mut$ENTREZID <- as.character(de_mut$ENTREZID)
de_otx$ENTREZID <- as.character(de_otx$ENTREZID)

results <- list()

for (pathway_name in target_pathways) {

  mut_row <- gsea[
    gsea$pathway == pathway_name &
    gsea$contrast == contrast_mut,
    ,
    drop = FALSE
  ]

  otx_row <- gsea[
    gsea$pathway == pathway_name &
    gsea$contrast == contrast_otx,
    ,
    drop = FALSE
  ]

  if (nrow(mut_row) != 1 || nrow(otx_row) != 1) {
    warning("Missing pathway comparison: ", pathway_name)
    next
  }

  mut_le <- parse_leading_edge(mut_row$leadingEdge[1])
  otx_le <- parse_leading_edge(otx_row$leadingEdge[1])

  shared <- intersect(mut_le, otx_le)
  union_genes <- union(mut_le, otx_le)

  if (length(union_genes) == 0) {
    next
  }

  mut_values <- de_mut[
    match(union_genes, de_mut$ENTREZID),
    c(
      "ENTREZID",
      "SYMBOL",
      "log2FoldChange",
      "padj"
    ),
    drop = FALSE
  ]

  otx_values <- de_otx[
    match(union_genes, de_otx$ENTREZID),
    c(
      "ENTREZID",
      "SYMBOL",
      "log2FoldChange",
      "padj"
    ),
    drop = FALSE
  ]

  names(mut_values)[3:4] <- c(
    "log2FC_Y537S_vs_WT",
    "FDR_Y537S_vs_WT"
  )

  names(otx_values)[3:4] <- c(
    "log2FC_OTX_vs_Y537S",
    "FDR_OTX_vs_Y537S"
  )

  merged <- merge(
    mut_values,
    otx_values,
    by = c("ENTREZID", "SYMBOL"),
    all = TRUE
  )

  merged$pathway <- pathway_name
  merged$leading_edge_Y537S_vs_WT <-
    merged$ENTREZID %in% mut_le
  merged$leading_edge_OTX_vs_Y537S <-
    merged$ENTREZID %in% otx_le
  merged$shared_leading_edge <-
    merged$ENTREZID %in% shared

  merged$reciprocal_gene_change <-
    !is.na(merged$log2FC_Y537S_vs_WT) &
    !is.na(merged$log2FC_OTX_vs_Y537S) &
    sign(merged$log2FC_Y537S_vs_WT) !=
      sign(merged$log2FC_OTX_vs_Y537S)

  results[[pathway_name]] <- merged
}

combined <- do.call(rbind, results)

combined <- combined[
  order(
    combined$pathway,
    !combined$shared_leading_edge,
    !combined$reciprocal_gene_change,
    -abs(combined$log2FC_Y537S_vs_WT)
  ),
  ,
  drop = FALSE
]

fwrite(
  combined,
  file.path(
    source_dir,
    "Hallmark_reciprocal_leading_edge_genes.tsv"
  ),
  sep = "\t",
  na = "NA"
)

summary <- do.call(
  rbind,
  lapply(target_pathways, function(p) {

    x <- combined[
      combined$pathway == p,
      ,
      drop = FALSE
    ]

    data.frame(
      pathway = p,
      genes_in_union = nrow(x),
      shared_leading_edge = sum(
        x$shared_leading_edge,
        na.rm = TRUE
      ),
      reciprocal_gene_changes = sum(
        x$reciprocal_gene_change,
        na.rm = TRUE
      ),
      shared_and_reciprocal = sum(
        x$shared_leading_edge &
        x$reciprocal_gene_change,
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  })
)

fwrite(
  summary,
  file.path(
    table_dir,
    "Table_S1_leading_edge_summary.tsv"
  ),
  sep = "\t"
)

cat("\nLeading-edge analysis completed.\n\n")
print(summary, row.names = FALSE)
