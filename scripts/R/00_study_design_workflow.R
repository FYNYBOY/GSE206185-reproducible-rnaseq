#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

metadata_file <- file.path(
  project_dir, "data", "metadata", "samples.csv"
)

figure_dir <- file.path(project_dir, "figures", "main")
table_dir  <- file.path(project_dir, "tables", "main")
source_dir <- file.path(project_dir, "results", "source_data")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cat("Study-design and workflow figure generation\n")
cat("Started:", format(Sys.time()), "\n\n")

# ============================================================
# TABLE 1
# ============================================================

meta <- fread(metadata_file, data.table = FALSE)

required <- c(
  "sample_id", "sra_run", "condition",
  "esr1_status", "treatment", "replicate", "layout"
)

missing_columns <- setdiff(required, names(meta))

if (length(missing_columns) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

table1 <- meta[, required]

names(table1) <- c(
  "Sample",
  "SRA_run",
  "Condition",
  "ESR1_status",
  "Treatment",
  "Replicate",
  "Library_layout"
)

fwrite(
  table1,
  file.path(table_dir, "Table_1_sample_metadata.tsv"),
  sep = "\t"
)

cat("Table 1 written successfully.\n")

# ============================================================
# FIGURE 1 — EXPERIMENTAL DESIGN
# ============================================================

design <- data.frame(
  x = c(1, 2, 3),
  y = c(1, 1, 1),
  group = c(
    "WT + DMSO\n(n = 2)",
    "ESR1 Y537S + DMSO\n(n = 2)",
    "ESR1 Y537S + OTX015\n(n = 2)"
  )
)

p1 <- ggplot(design, aes(x = x, y = y)) +
  geom_point(size = 18, shape = 21, fill = "white") +
  geom_text(
    aes(label = group),
    size = 4,
    fontface = "bold"
  ) +
  annotate(
    "segment",
    x = 1.15, xend = 1.85,
    y = 1, yend = 1,
    arrow = arrow(length = unit(0.18, "cm"))
  ) +
  annotate(
    "segment",
    x = 2.15, xend = 2.85,
    y = 1, yend = 1,
    arrow = arrow(length = unit(0.18, "cm"))
  ) +
  annotate(
    "text",
    x = 1.5, y = 1.13,
    label = "ESR1 Y537S effect",
    size = 3.5
  ) +
  annotate(
    "text",
    x = 2.5, y = 1.13,
    label = "OTX015 effect",
    size = 3.5
  ) +
  annotate(
    "segment",
    x = 1.05, xend = 2.95,
    y = 0.70, yend = 0.70,
    arrow = arrow(length = unit(0.18, "cm"))
  ) +
  annotate(
    "text",
    x = 2, y = 0.59,
    label = "Y537S + OTX015 vs WT comparison",
    size = 3.5
  ) +
  coord_cartesian(
    xlim = c(0.6, 3.4),
    ylim = c(0.45, 1.30)
  ) +
  labs(
    title = "Experimental design and principal RNA-seq comparisons"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

ggsave(
  file.path(figure_dir, "Figure_1_experimental_design.pdf"),
  p1,
  width = 10,
  height = 4.5
)

ggsave(
  file.path(figure_dir, "Figure_1_experimental_design.tiff"),
  p1,
  width = 10,
  height = 4.5,
  dpi = 600,
  compression = "lzw"
)

cat("Figure 1 written successfully.\n")

# ============================================================
# FIGURE 2 — REPRODUCIBLE COMPUTATIONAL WORKFLOW
# ============================================================

workflow <- data.frame(
  x = 1:8,
  y = rep(1, 8),
  label = c(
    "SRA\nacquisition",
    "FASTQ\nconversion",
    "FastQC +\nMultiQC",
    "GENCODE v25\nGRCh38",
    "Salmon\nquantification",
    "tximport +\nDESeq2",
    "PCA +\nDE analysis",
    "GO/KEGG +\nHallmark GSEA"
  )
)

# Seven arrows connecting the eight workflow stages
edges <- data.frame(
  x = workflow$x[-nrow(workflow)] + 0.28,
  xend = workflow$x[-1] - 0.28,
  y = rep(1, nrow(workflow) - 1),
  yend = rep(1, nrow(workflow) - 1)
)

p2 <- ggplot() +
  geom_segment(
    data = edges,
    aes(
      x = x,
      xend = xend,
      y = y,
      yend = yend
    ),
    arrow = arrow(length = unit(0.15, "cm")),
    linewidth = 0.5
  ) +
  geom_label(
    data = workflow,
    aes(
      x = x,
      y = y,
      label = label
    ),
    size = 3.3,
    linewidth = 0.4,
    label.padding = unit(0.35, "lines")
  ) +
  coord_cartesian(
    xlim = c(0.5, 8.5),
    ylim = c(0.7, 1.3)
  ) +
  labs(
    title = "Reproducible RNA-seq analysis workflow"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

ggsave(
  file.path(
    figure_dir,
    "Figure_2_RNAseq_workflow.pdf"
  ),
  p2,
  width = 14,
  height = 4
)

ggsave(
  file.path(
    figure_dir,
    "Figure_2_RNAseq_workflow.tiff"
  ),
  p2,
  width = 14,
  height = 4,
  dpi = 600,
  compression = "lzw"
)

cat("Figure 2 written successfully.\n")
fwrite(
  design,
  file.path(
    source_dir,
    "Figure_1_experimental_design_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  workflow,
  file.path(
    source_dir,
    "Figure_2_workflow_source_data.tsv"
  ),
  sep = "\t"
)

# ============================================================
# SOURCE DATA
# ============================================================

fwrite(
  design,
  file.path(
    source_dir,
    "Figure_1_experimental_design_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  workflow,
  file.path(
    source_dir,
    "Figure_2_workflow_source_data.tsv"
  ),
  sep = "\t"
)

cat("\nCompleted:", format(Sys.time()), "\n")
