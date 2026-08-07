#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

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

volcano_dir <- file.path(
  project_dir,
  "results",
  "volcano"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(volcano_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "05_volcano_plots.log")

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Volcano-plot workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

alpha_threshold <- 0.05
lfc_threshold <- 1
max_labels <- 15

contrast_info <- data.frame(
  contrast_id = c(
    "Y537S_DMSO_vs_WT_DMSO",
    "Y537S_OTX015_vs_WT_DMSO",
    "Y537S_OTX015_vs_Y537S_DMSO"
  ),
  title = c(
    "Y537S DMSO vs WT DMSO",
    "Y537S OTX015 vs WT DMSO",
    "Y537S OTX015 vs Y537S DMSO"
  ),
  panel = c("A", "B", "C"),
  stringsAsFactors = FALSE
)

plots <- list()
summary_rows <- list()

for (i in seq_len(nrow(contrast_info))) {

  contrast_id <- contrast_info$contrast_id[i]
  plot_title <- contrast_info$title[i]
  panel_label <- contrast_info$panel[i]

  input_file <- file.path(
    contrast_dir,
    paste0(contrast_id, "_all_genes.tsv")
  )

  if (!file.exists(input_file)) {
    stop("Missing DE result file: ", input_file)
  }

  dat <- fread(input_file, data.table = FALSE)

  dat$plot_status <- "Not significant"

  dat$plot_status[
    !is.na(dat$padj) &
    dat$padj < alpha_threshold &
    dat$log2FoldChange >= lfc_threshold
  ] <- "Upregulated"

  dat$plot_status[
    !is.na(dat$padj) &
    dat$padj < alpha_threshold &
    dat$log2FoldChange <= -lfc_threshold
  ] <- "Downregulated"

  dat$plot_status <- factor(
    dat$plot_status,
    levels = c(
      "Downregulated",
      "Not significant",
      "Upregulated"
    )
  )

  dat$minus_log10_padj <- -log10(dat$padj)

  dat$minus_log10_padj[
    !is.finite(dat$minus_log10_padj)
  ] <- NA_real_

  label_pool <- dat[
    dat$plot_status != "Not significant" &
    !is.na(dat$SYMBOL) &
    dat$SYMBOL != "" &
    !is.na(dat$padj),
    ,
    drop = FALSE
  ]

  label_pool <- label_pool[
    order(
      label_pool$padj,
      -abs(label_pool$log2FoldChange)
    ),
    ,
    drop = FALSE
  ]

  label_pool <- label_pool[
    !duplicated(label_pool$SYMBOL),
    ,
    drop = FALSE
  ]

  label_data <- head(label_pool, max_labels)

  fwrite(
    dat,
    file.path(
      source_dir,
      paste0(
        "Volcano_",
        contrast_id,
        "_source_data.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  fwrite(
    label_data,
    file.path(
      volcano_dir,
      paste0(
        "Volcano_",
        contrast_id,
        "_labeled_genes.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  p <- ggplot(
    dat,
    aes(
      x = log2FoldChange,
      y = minus_log10_padj,
      shape = plot_status
    )
  ) +
    geom_point(
      alpha = 0.55,
      size = 1.2,
      na.rm = TRUE
    ) +
    geom_vline(
      xintercept = c(-lfc_threshold, lfc_threshold),
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_hline(
      yintercept = -log10(alpha_threshold),
      linetype = "dashed",
      linewidth = 0.5
    ) +
    geom_text_repel(
      data = label_data,
      aes(label = SYMBOL),
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.size = 0.3,
      show.legend = FALSE
    ) +
    labs(
      title = paste0(panel_label, ". ", plot_title),
      x = "Shrunken log2 fold change",
      y = expression(-log[10]("adjusted P value")),
      shape = "Classification"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0
      ),
      legend.position = "bottom"
    )

  plots[[contrast_id]] <- p

  ggsave(
    filename = file.path(
      supp_figure_dir,
      paste0(
        "Volcano_",
        contrast_id,
        ".pdf"
      )
    ),
    plot = p,
    width = 7,
    height = 6
  )

  ggsave(
    filename = file.path(
      supp_figure_dir,
      paste0(
        "Volcano_",
        contrast_id,
        ".tiff"
      )
    ),
    plot = p,
    width = 7,
    height = 6,
    dpi = 600,
    compression = "lzw"
  )

  summary_rows[[contrast_id]] <- data.frame(
    contrast = contrast_id,
    upregulated = sum(
      dat$plot_status == "Upregulated",
      na.rm = TRUE
    ),
    downregulated = sum(
      dat$plot_status == "Downregulated",
      na.rm = TRUE
    ),
    labeled_genes = nrow(label_data),
    stringsAsFactors = FALSE
  )
}

combined_plot <- plots[[1]] +
  plots[[2]] +
  plots[[3]] +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_8_combined_volcano_plots.pdf"
  ),
  plot = combined_plot,
  width = 18,
  height = 6
)

ggsave(
  filename = file.path(
    figure_dir,
    "Figure_8_combined_volcano_plots.tiff"
  ),
  plot = combined_plot,
  width = 18,
  height = 6,
  dpi = 600,
  compression = "lzw"
)

summary_table <- do.call(rbind, summary_rows)

fwrite(
  summary_table,
  file.path(
    volcano_dir,
    "volcano_plot_summary.tsv"
  ),
  sep = "\t"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    volcano_dir,
    "sessionInfo_volcano_plots.txt"
  )
)

cat("\nVolcano-plot workflow completed:", format(Sys.time()), "\n")
cat("Log:", log_file, "\n")
print(summary_table)
