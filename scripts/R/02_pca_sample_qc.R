#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(data.table)
  library(RColorBrewer)
})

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

pca_dir <- file.path(
  project_dir,
  "results",
  "pca"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pca_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "02_pca_sample_qc.log")

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("PCA and sample QC workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

if (!file.exists(vsd_file)) {
  stop("Missing VST object: ", vsd_file)
}

if (!file.exists(metadata_file)) {
  stop("Missing metadata object: ", metadata_file)
}

vsd <- readRDS(vsd_file)
samples <- readRDS(metadata_file)

vst_matrix <- assay(vsd)

if (!identical(colnames(vst_matrix), rownames(samples))) {
  stop("Sample order mismatch between VST matrix and metadata.")
}

cat("Samples:", ncol(vst_matrix), "\n")
cat("Genes:", nrow(vst_matrix), "\n\n")

# ============================================================
# PCA
# ============================================================

pca <- prcomp(
  t(vst_matrix),
  center = TRUE,
  scale. = FALSE
)

percent_var <- 100 * (pca$sdev^2 / sum(pca$sdev^2))

pca_data <- data.frame(
  sample_id = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = pca$x[, 3],
  condition = samples[rownames(pca$x), "condition"],
  esr1_status = samples[rownames(pca$x), "esr1_status"],
  treatment = samples[rownames(pca$x), "treatment"],
  replicate = samples[rownames(pca$x), "replicate"],
  stringsAsFactors = FALSE
)

pca_data$condition <- factor(
  pca_data$condition,
  levels = c(
    "WT_DMSO",
    "Y537S_DMSO",
    "Y537S_OTX015"
  )
)

fwrite(
  pca_data,
  file.path(source_dir, "Figure_5A_PCA_source_data.tsv"),
  sep = "\t"
)

variance_table <- data.frame(
  principal_component = paste0("PC", seq_along(percent_var)),
  percent_variance = percent_var
)

fwrite(
  variance_table,
  file.path(source_dir, "Figure_S1_PCA_variance.tsv"),
  sep = "\t"
)

p_pca <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    shape = condition
  )
) +
  geom_point(size = 4) +
  geom_text_repel(
    aes(label = sample_id),
    size = 3.5,
    max.overlaps = Inf
  ) +
  labs(
    x = sprintf("PC1 (%.1f%%)", percent_var[1]),
    y = sprintf("PC2 (%.1f%%)", percent_var[2]),
    title = "Principal component analysis",
    shape = "Condition"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "right"
  )

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_5A_PCA.pdf"
  ),
  plot = p_pca,
  width = 7,
  height = 6
)

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_5A_PCA.tiff"
  ),
  plot = p_pca,
  width = 7,
  height = 6,
  dpi = 600,
  compression = "lzw"
)

# ============================================================
# Scree plot
# ============================================================

scree_data <- variance_table[
  seq_len(min(10, nrow(variance_table))),
  ,
  drop = FALSE
]

p_scree <- ggplot(
  scree_data,
  aes(
    x = principal_component,
    y = percent_variance,
    group = 1
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  labs(
    x = "Principal component",
    y = "Variance explained (%)",
    title = "PCA scree plot"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

ggsave(
  filename = file.path(
    supp_figure_dir,
    "Figure_S1_PCA_scree_plot.pdf"
  ),
  plot = p_scree,
  width = 7,
  height = 5
)

ggsave(
  filename = file.path(
    supp_figure_dir,
    "Figure_S1_PCA_scree_plot.tiff"
  ),
  plot = p_scree,
  width = 7,
  height = 5,
  dpi = 600,
  compression = "lzw"
)

# ============================================================
# Sample distance matrix
# ============================================================

sample_distance <- dist(t(vst_matrix))

distance_matrix <- as.matrix(sample_distance)

fwrite(
  data.frame(
    sample_id = rownames(distance_matrix),
    distance_matrix,
    check.names = FALSE
  ),
  file.path(
    source_dir,
    "Figure_5B_sample_distance_matrix.tsv"
  ),
  sep = "\t"
)

annotation_col <- data.frame(
  condition = samples$condition,
  row.names = rownames(samples)
)

pdf(
  file.path(
    figure_dir,
    "Figure_5B_sample_distance_heatmap.pdf"
  ),
  width = 7,
  height = 6
)

pheatmap(
  distance_matrix,
  clustering_distance_rows = sample_distance,
  clustering_distance_cols = sample_distance,
  annotation_col = annotation_col,
  border_color = NA,
  main = "Sample distance matrix"
)

dev.off()

tiff(
  file.path(
    figure_dir,
    "Figure_5B_sample_distance_heatmap.tiff"
  ),
  width = 7,
  height = 6,
  units = "in",
  res = 600,
  compression = "lzw"
)

pheatmap(
  distance_matrix,
  clustering_distance_rows = sample_distance,
  clustering_distance_cols = sample_distance,
  annotation_col = annotation_col,
  border_color = NA,
  main = "Sample distance matrix"
)

dev.off()

# ============================================================
# Sample correlation matrix
# ============================================================

correlation_matrix <- cor(
  vst_matrix,
  method = "pearson"
)

fwrite(
  data.frame(
    sample_id = rownames(correlation_matrix),
    correlation_matrix,
    check.names = FALSE
  ),
  file.path(
    source_dir,
    "Figure_S2_sample_correlation_matrix.tsv"
  ),
  sep = "\t"
)

pdf(
  file.path(
    supp_figure_dir,
    "Figure_S2_sample_correlation_heatmap.pdf"
  ),
  width = 7,
  height = 6
)

pheatmap(
  correlation_matrix,
  annotation_col = annotation_col,
  border_color = NA,
  main = "Sample correlation matrix"
)

dev.off()

tiff(
  file.path(
    supp_figure_dir,
    "Figure_S2_sample_correlation_heatmap.tiff"
  ),
  width = 7,
  height = 6,
  units = "in",
  res = 600,
  compression = "lzw"
)

pheatmap(
  correlation_matrix,
  annotation_col = annotation_col,
  border_color = NA,
  main = "Sample correlation matrix"
)

dev.off()

# ============================================================
# Save PCA object and summary
# ============================================================

saveRDS(
  pca,
  file.path(pca_dir, "pca_object.rds")
)

summary_file <- file.path(
  pca_dir,
  "pca_summary.txt"
)

writeLines(
  c(
    paste0("PC1 variance (%): ", round(percent_var[1], 3)),
    paste0("PC2 variance (%): ", round(percent_var[2], 3)),
    paste0("PC3 variance (%): ", round(percent_var[3], 3)),
    paste0(
      "PC1 + PC2 variance (%): ",
      round(sum(percent_var[1:2]), 3)
    )
  ),
  summary_file
)

cat("PC1 variance:", round(percent_var[1], 3), "%\n")
cat("PC2 variance:", round(percent_var[2], 3), "%\n")
cat(
  "PC1 + PC2 variance:",
  round(sum(percent_var[1:2]), 3),
  "%\n"
)

cat("\nWorkflow completed:", format(Sys.time()), "\n")
cat("Log:", log_file, "\n")
