#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

input_file <- file.path(
  project_dir,
  "results",
  "source_data",
  "Hallmark_reciprocal_leading_edge_genes.tsv"
)

figure_dir <- file.path(
  project_dir,
  "figures",
  "main"
)

source_dir <- file.path(
  project_dir,
  "results",
  "source_data"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(
  log_dir,
  "09_reciprocal_leading_edge_heatmap.log"
)

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Reciprocal leading-edge heatmap workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

x <- fread(
  input_file,
  data.table = FALSE
)

x <- x[
  x$shared_leading_edge &
  x$reciprocal_gene_change,
  ,
  drop = FALSE
]

target_pathways <- c(
  "HALLMARK_ESTROGEN_RESPONSE_EARLY",
  "HALLMARK_ESTROGEN_RESPONSE_LATE",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MYC_TARGETS_V2",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_HYPOXIA"
)

x <- x[
  x$pathway %in% target_pathways,
  ,
  drop = FALSE
]

# ------------------------------------------------------------
# Select representative genes per pathway
# ------------------------------------------------------------

genes_per_pathway <- 5

selected <- do.call(
  rbind,
  lapply(target_pathways, function(p) {

    d <- x[
      x$pathway == p,
      ,
      drop = FALSE
    ]

    d$combined_effect <- abs(d$log2FC_Y537S_vs_WT) +
      abs(d$log2FC_OTX_vs_Y537S)

    d <- d[
      order(
        -d$combined_effect,
        d$FDR_Y537S_vs_WT,
        d$FDR_OTX_vs_Y537S
      ),
      ,
      drop = FALSE
    ]

    head(d, genes_per_pathway)
  })
)

selected <- selected[
  !is.na(selected$SYMBOL) &
  selected$SYMBOL != "",
  ,
  drop = FALSE
]

# Keep the strongest pathway assignment when a gene appears
# in more than one pathway.
selected$combined_effect <- abs(selected$log2FC_Y537S_vs_WT) +
  abs(selected$log2FC_OTX_vs_Y537S)

selected <- selected[
  order(-selected$combined_effect),
  ,
  drop = FALSE
]

selected <- selected[
  !duplicated(selected$SYMBOL),
  ,
  drop = FALSE
]

selected$Pathway <- gsub("^HALLMARK_", "", selected$pathway)
selected$Pathway <- gsub("_", " ", selected$Pathway)
selected$Pathway <- tools::toTitleCase(tolower(selected$Pathway))

# ------------------------------------------------------------
# Convert to long format
# ------------------------------------------------------------

plot_data <- rbind(
  data.frame(
    SYMBOL = selected$SYMBOL,
    Pathway = selected$Pathway,
    Contrast = "Y537S vs WT",
    log2FC = selected$log2FC_Y537S_vs_WT,
    FDR = selected$FDR_Y537S_vs_WT,
    stringsAsFactors = FALSE
  ),
  data.frame(
    SYMBOL = selected$SYMBOL,
    Pathway = selected$Pathway,
    Contrast = "OTX015 vs Y537S",
    log2FC = selected$log2FC_OTX_vs_Y537S,
    FDR = selected$FDR_OTX_vs_Y537S,
    stringsAsFactors = FALSE
  )
)

gene_order <- unique(
  selected$SYMBOL[
    order(
      selected$Pathway,
      -abs(selected$log2FC_Y537S_vs_WT)
    )
  ]
)

plot_data$SYMBOL <- factor(
  plot_data$SYMBOL,
  levels = rev(gene_order)
)

plot_data$Contrast <- factor(
  plot_data$Contrast,
  levels = c(
    "Y537S vs WT",
    "OTX015 vs Y537S"
  )
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    x = Contrast,
    y = SYMBOL,
    fill = log2FC
  )
) +
  geom_tile() +
  facet_grid(
    Pathway ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "log2FC"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Reciprocal leading-edge gene expression"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      hjust = 1
    ),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    figure_dir,
    "Figure_11_reciprocal_leading_edge_heatmap.pdf"
  ),
  p,
  width = 8,
  height = 12
)

ggsave(
  file.path(
    figure_dir,
    "Figure_11_reciprocal_leading_edge_heatmap.tiff"
  ),
  p,
  width = 8,
  height = 12,
  dpi = 600,
  compression = "lzw"
)

fwrite(
  plot_data,
  file.path(
    source_dir,
    "Figure_11_reciprocal_leading_edge_heatmap_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  selected,
  file.path(
    source_dir,
    "Figure_11_selected_leading_edge_genes.tsv"
  ),
  sep = "\t"
)

cat("Selected genes:", length(unique(plot_data$SYMBOL)), "\n")
cat("Pathways represented:", length(unique(plot_data$Pathway)), "\n")
cat("Figure 11 completed successfully.\n")
cat("Completed:", format(Sys.time()), "\n")
