suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

input_file <- file.path(
  project_dir,
  "results/source_data/Hallmark_GSEA_reciprocal_pathways.tsv"
)

figure_dir <- file.path(project_dir, "figures/main")
source_dir <- file.path(project_dir, "results/source_data")
log_dir <- file.path(project_dir, "logs/R")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

x <- read.delim(input_file, check.names = FALSE)

x <- x[x$reciprocal %in% c(TRUE, "TRUE"), ]

x$Pathway <- gsub("^HALLMARK_", "", x$pathway)
x$Pathway <- gsub("_", " ", x$Pathway)
x$Pathway <- tools::toTitleCase(tolower(x$Pathway))

# Order according to the magnitude of the Y537S effect
ord <- x$Pathway[order(x$NES_Y537S_vs_WT)]

x$Pathway <- factor(x$Pathway, levels = ord)

p1 <- ggplot(
  x,
  aes(x = NES_Y537S_vs_WT, y = Pathway)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = NES_Y537S_vs_WT,
      yend = Pathway
    ),
    linewidth = 0.8
  ) +
  geom_point(size = 3) +
  labs(
    title = "A. Y537S DMSO vs WT DMSO",
    x = "Normalized enrichment score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

p2 <- ggplot(
  x,
  aes(x = NES_OTX_vs_Y537S, y = Pathway)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = NES_OTX_vs_Y537S,
      yend = Pathway
    ),
    linewidth = 0.8
  ) +
  geom_point(size = 3) +
  labs(
    title = "B. Y537S OTX015 vs Y537S DMSO",
    x = "Normalized enrichment score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

combined <- p1 + p2 +
  plot_layout(ncol = 2)

ggsave(
  file.path(
    figure_dir,
    "Figure_10_reciprocal_Hallmark_pathways.pdf"
  ),
  combined,
  width = 13,
  height = 6
)

ggsave(
  file.path(
    figure_dir,
    "Figure_10_reciprocal_Hallmark_pathways.tiff"
  ),
  combined,
  width = 13,
  height = 6,
  dpi = 600,
  compression = "lzw"
)

write.table(
  x,
  file.path(
    source_dir,
    "Figure_10_reciprocal_Hallmark_source_data.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    source_dir,
    "sessionInfo_reciprocal_Hallmark_figure.txt"
  )
)

cat("\nFigure 10 completed successfully.\n")
cat("Reciprocal pathways:", nrow(x), "\n")
