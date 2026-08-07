#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(pheatmap)
  library(RColorBrewer)
})

options(stringsAsFactors = FALSE)

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

vsd_file <- file.path(
  project_dir,
  "results",
  "deseq2",
  "vsd_DESeq2.rds"
)

metadata_file <- file.path(
  project_dir,
  "results",
  "deseq2",
  "sample_metadata.rds"
)

contrast_dir <- file.path(
  project_dir,
  "results",
  "deseq2",
  "contrasts"
)

figure_dir <- file.path(
  project_dir,
  "figures",
  "main"
)

supp_figure_dir <- file.path(
  project_dir,
  "figures",
  "supplementary"
)

source_dir <- file.path(
  project_dir,
  "results",
  "source_data"
)

heatmap_dir <- file.path(
  project_dir,
  "results",
  "heatmaps"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(heatmap_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "04_heatmaps.log")

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Heatmap and hierarchical-clustering workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

vsd <- readRDS(vsd_file)
samples <- readRDS(metadata_file)

vst_matrix <- assay(vsd)

if (!identical(colnames(vst_matrix), rownames(samples))) {
  stop("Sample order mismatch between VST matrix and metadata.")
}

annotation_col <- data.frame(
  Condition = samples$condition,
  ESR1_status = samples$esr1_status,
  Treatment = samples$treatment,
  row.names = rownames(samples)
)

condition_colors <- c(
  WT_DMSO = "#4E79A7",
  Y537S_DMSO = "#E15759",
  Y537S_OTX015 = "#59A14F"
)

annotation_colors <- list(
  Condition = condition_colors,
  ESR1_status = c(
    WT = "#4E79A7",
    Y537S = "#E15759"
  ),
  Treatment = c(
    DMSO = "#9C9C9C",
    OTX015 = "#59A14F"
  )
)

heatmap_colors <- colorRampPalette(
  rev(brewer.pal(n = 11, name = "RdBu"))
)(101)

scale_rows <- function(mat) {
  scaled <- t(scale(t(mat)))
  scaled[is.na(scaled)] <- 0
  scaled
}

save_heatmap <- function(
  matrix_object,
  labels,
  pdf_file,
  tiff_file,
  title,
  width = 8,
  height = 10
) {
  pdf(pdf_file, width = width, height = height)

  pheatmap(
    matrix_object,
    labels_row = labels,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    color = heatmap_colors,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "complete",
    border_color = NA,
    fontsize_row = 7,
    fontsize_col = 10,
    main = title
  )

  dev.off()

  tiff(
    tiff_file,
    width = width,
    height = height,
    units = "in",
    res = 600,
    compression = "lzw"
  )

  pheatmap(
    matrix_object,
    labels_row = labels,
    annotation_col = annotation_col,
    annotation_colors = annotation_colors,
    color = heatmap_colors,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "complete",
    border_color = NA,
    fontsize_row = 7,
    fontsize_col = 10,
    main = title
  )

  dev.off()
}

# ============================================================
# Main heatmap: top 50 most variable genes
# ============================================================

gene_variance <- apply(vst_matrix, 1, var)

top_variable_ids <- names(
  sort(gene_variance, decreasing = TRUE)
)[seq_len(min(50, length(gene_variance)))]

top_variable_matrix <- vst_matrix[
  top_variable_ids,
  ,
  drop = FALSE
]

top_variable_scaled <- scale_rows(top_variable_matrix)

annotation_reference <- fread(
  file.path(
    contrast_dir,
    "Y537S_DMSO_vs_WT_DMSO_all_genes.tsv"
  ),
  data.table = FALSE
)

symbol_map <- setNames(
  annotation_reference$SYMBOL,
  annotation_reference$gene_id_versioned
)

top_variable_labels <- symbol_map[top_variable_ids]

missing_labels <- is.na(top_variable_labels) |
  top_variable_labels == ""

top_variable_labels[missing_labels] <- sub(
  "\\..*$",
  "",
  top_variable_ids[missing_labels]
)

save_heatmap(
  matrix_object = top_variable_scaled,
  labels = top_variable_labels,
  pdf_file = file.path(
    figure_dir,
    "Figure_7_top50_variable_genes_heatmap.pdf"
  ),
  tiff_file = file.path(
    figure_dir,
    "Figure_7_top50_variable_genes_heatmap.tiff"
  ),
  title = "Top 50 most variable genes",
  width = 8,
  height = 11
)

fwrite(
  data.frame(
    gene_id = rownames(top_variable_scaled),
    gene_symbol = top_variable_labels,
    top_variable_scaled,
    check.names = FALSE
  ),
  file.path(
    source_dir,
    "Figure_7_top50_variable_genes_source_data.tsv"
  ),
  sep = "\t"
)

# ============================================================
# Contrast-specific DEG heatmaps
# ============================================================

contrasts <- c(
  "Y537S_DMSO_vs_WT_DMSO",
  "Y537S_OTX015_vs_WT_DMSO",
  "Y537S_OTX015_vs_Y537S_DMSO"
)

for (contrast_id in contrasts) {

  cat("Processing heatmap:", contrast_id, "\n")

  results_file <- file.path(
    contrast_dir,
    paste0(contrast_id, "_significant_genes.tsv")
  )

  if (!file.exists(results_file)) {
    stop("Missing significant-gene file: ", results_file)
  }

  result_table <- fread(
    results_file,
    data.table = FALSE
  )

  result_table <- result_table[
    !is.na(result_table$padj),
    ,
    drop = FALSE
  ]

  result_table <- result_table[
    order(
      result_table$padj,
      -abs(result_table$log2FoldChange)
    ),
    ,
    drop = FALSE
  ]

  top_n <- min(50, nrow(result_table))

  if (top_n < 2) {
    warning(
      "Insufficient significant genes for ",
      contrast_id
    )
    next
  }

  selected <- result_table[
    seq_len(top_n),
    ,
    drop = FALSE
  ]

  selected_ids <- selected$gene_id_versioned

  selected_ids <- selected_ids[
    selected_ids %in% rownames(vst_matrix)
  ]

  selected <- selected[
    match(selected_ids, selected$gene_id_versioned),
    ,
    drop = FALSE
  ]

  selected_matrix <- vst_matrix[
    selected_ids,
    ,
    drop = FALSE
  ]

  selected_scaled <- scale_rows(selected_matrix)

  selected_labels <- selected$SYMBOL

  missing_labels <- is.na(selected_labels) |
    selected_labels == ""

  selected_labels[missing_labels] <- selected$gene_id[
    missing_labels
  ]

  safe_name <- gsub("[^A-Za-z0-9_]", "_", contrast_id)

  save_heatmap(
    matrix_object = selected_scaled,
    labels = selected_labels,
    pdf_file = file.path(
      supp_figure_dir,
      paste0(
        "Heatmap_top50_",
        safe_name,
        ".pdf"
      )
    ),
    tiff_file = file.path(
      supp_figure_dir,
      paste0(
        "Heatmap_top50_",
        safe_name,
        ".tiff"
      )
    ),
    title = paste0(
      "Top differentially expressed genes: ",
      contrast_id
    ),
    width = 8,
    height = 11
  )

  fwrite(
    data.frame(
      gene_id = rownames(selected_scaled),
      gene_symbol = selected_labels,
      log2FoldChange = selected$log2FoldChange,
      padj = selected$padj,
      selected_scaled,
      check.names = FALSE
    ),
    file.path(
      source_dir,
      paste0(
        "Heatmap_top50_",
        safe_name,
        "_source_data.tsv"
      )
    ),
    sep = "\t"
  )

  saveRDS(
    selected_scaled,
    file.path(
      heatmap_dir,
      paste0(
        "Heatmap_top50_",
        safe_name,
        "_matrix.rds"
      )
    )
  )
}

# ============================================================
# Save summary
# ============================================================

summary_lines <- c(
  paste0(
    "Main heatmap genes: ",
    nrow(top_variable_scaled)
  ),
  paste0(
    "Main heatmap samples: ",
    ncol(top_variable_scaled)
  ),
  "Transformation: DESeq2 variance-stabilizing transformation",
  "Row scaling: Z-score",
  "Distance metric: Euclidean",
  "Clustering method: complete linkage"
)

writeLines(
  summary_lines,
  file.path(
    heatmap_dir,
    "heatmap_summary.txt"
  )
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    heatmap_dir,
    "sessionInfo_heatmaps.txt"
  )
)

cat("\nHeatmap workflow completed:", format(Sys.time()), "\n")
cat("Log:", log_file, "\n")
