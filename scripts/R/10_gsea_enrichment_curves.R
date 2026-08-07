#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(msigdbr)
  library(fgsea)
  library(ggplot2)
  library(patchwork)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

gsea_dir <- file.path(
  project_dir,
  "results",
  "gsea"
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
  "10_gsea_enrichment_curves.log"
)

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Representative Hallmark GSEA curves\n")
cat("Started:", format(Sys.time()), "\n\n")

# ============================================================
# Hallmark gene sets
# ============================================================

hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

hallmark_sets <- split(
  as.character(hallmark$ncbi_gene),
  hallmark$gs_name
)

hallmark_sets <- lapply(
  hallmark_sets,
  unique
)

target_pathways <- c(
  "HALLMARK_ESTROGEN_RESPONSE_EARLY",
  "HALLMARK_MYC_TARGETS_V2",
  "HALLMARK_P53_PATHWAY"
)

comparisons <- data.frame(
  contrast = c(
    "Y537S_DMSO_vs_WT_DMSO",
    "Y537S_OTX015_vs_Y537S_DMSO"
  ),
  label = c(
    "Y537S vs WT",
    "OTX015 vs Y537S"
  ),
  stringsAsFactors = FALSE
)

# ============================================================
# Helper to read rank vector
# ============================================================

read_ranks <- function(contrast) {

  rank_file <- file.path(
    gsea_dir,
    paste0(
      contrast,
      "_GSEA_ranked_genes.tsv"
    )
  )

  x <- fread(rank_file, data.table = FALSE)

  ranks <- x$ranking_statistic
  names(ranks) <- as.character(x$ENTREZID)

  ranks <- ranks[
    !is.na(ranks) &
    is.finite(ranks)
  ]

  ranks <- sort(
    ranks,
    decreasing = TRUE
  )

  ranks
}

# ============================================================
# Read pathway statistics for annotation
# ============================================================

read_gsea_result <- function(contrast) {

  fread(
    file.path(
      gsea_dir,
      paste0(
        contrast,
        "_Hallmark_GSEA.tsv"
      )
    ),
    data.table = FALSE
  )
}

plots <- list()
summary_rows <- list()

panel_letters <- LETTERS[1:6]
panel_counter <- 1

for (pathway in target_pathways) {

  for (i in seq_len(nrow(comparisons))) {

    contrast <- comparisons$contrast[i]
    contrast_label <- comparisons$label[i]

    ranks <- read_ranks(contrast)

    gsea_result <- read_gsea_result(contrast)

    stat_row <- gsea_result[
      gsea_result$pathway == pathway,
      ,
      drop = FALSE
    ]

    if (nrow(stat_row) != 1) {
      stop(
        "Could not find unique GSEA result for ",
        pathway,
        " / ",
        contrast
      )
    }

    pathway_genes <- hallmark_sets[[pathway]]

    if (is.null(pathway_genes)) {
      stop("Missing Hallmark gene set: ", pathway)
    }

    pathway_label <- gsub(
      "^HALLMARK_",
      "",
      pathway
    )

    pathway_label <- gsub(
      "_",
      " ",
      pathway_label
    )

    pathway_label <- tools::toTitleCase(
      tolower(pathway_label)
    )

    p <- plotEnrichment(
      pathway = pathway_genes,
      stats = ranks
    ) +
      labs(
        title = paste0(
          panel_letters[panel_counter],
          ". ",
          pathway_label
        ),
        subtitle = sprintf(
          "%s | NES = %.2f; FDR = %.2g",
          contrast_label,
          stat_row$NES,
          stat_row$padj
        ),
        x = "Rank in ordered gene list",
        y = "Running enrichment score"
      ) +
      theme_classic(base_size = 10) +
      theme(
        plot.title = element_text(
          face = "bold"
        ),
        plot.subtitle = element_text(
          size = 9
        )
      )

    plots[[panel_counter]] <- p

    summary_rows[[panel_counter]] <- data.frame(
      panel = panel_letters[panel_counter],
      pathway = pathway,
      contrast = contrast,
      NES = stat_row$NES,
      padj = stat_row$padj,
      size = stat_row$size,
      stringsAsFactors = FALSE
    )

    panel_counter <- panel_counter + 1
  }
}

# ============================================================
# Combined six-panel figure
# ============================================================

combined <- wrap_plots(
  plots,
  ncol = 2
)

ggsave(
  file.path(
    figure_dir,
    "Figure_12_representative_GSEA_curves.pdf"
  ),
  combined,
  width = 12,
  height = 12
)

ggsave(
  file.path(
    figure_dir,
    "Figure_12_representative_GSEA_curves.tiff"
  ),
  combined,
  width = 12,
  height = 12,
  dpi = 600,
  compression = "lzw"
)

summary_table <- do.call(
  rbind,
  summary_rows
)

fwrite(
  summary_table,
  file.path(
    source_dir,
    "Figure_12_GSEA_curve_summary.tsv"
  ),
  sep = "\t"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    source_dir,
    "sessionInfo_Figure_12_GSEA.txt"
  )
)

cat("\nFigure 12 completed successfully.\n")
print(summary_table, row.names = FALSE)

cat("\nCompleted:", format(Sys.time()), "\n")
