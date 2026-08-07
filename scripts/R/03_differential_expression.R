#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

dds_file <- file.path(
  project_dir,
  "results",
  "deseq2",
  "dds_DESeq2.rds"
)

output_dir <- file.path(
  project_dir,
  "results",
  "deseq2",
  "contrasts"
)

source_dir <- file.path(
  project_dir,
  "results",
  "source_data"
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

table_dir <- file.path(
  project_dir,
  "tables",
  "main"
)

supp_table_dir <- file.path(
  project_dir,
  "tables",
  "supplementary"
)

log_dir <- file.path(
  project_dir,
  "logs",
  "R"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "03_differential_expression.log")

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message", append = TRUE)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Differential-expression workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

if (!file.exists(dds_file)) {
  stop("Missing DESeq2 object: ", dds_file)
}

dds <- readRDS(dds_file)

cat("Original coefficient names:\n")
print(resultsNames(dds))
cat("\n")

alpha_threshold <- 0.05
lfc_threshold <- 1

# ============================================================
# Gene annotation helper
# ============================================================

annotate_results <- function(res_df) {
  res_df$gene_id_versioned <- rownames(res_df)
  res_df$gene_id <- sub("\\..*$", "", res_df$gene_id_versioned)

  annotation <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(res_df$gene_id),
    keytype = "ENSEMBL",
    columns = c(
      "SYMBOL",
      "GENENAME",
      "ENTREZID"
    )
  )

  annotation <- annotation[
    !duplicated(annotation$ENSEMBL),
    ,
    drop = FALSE
  ]

  merged <- merge(
    res_df,
    annotation,
    by.x = "gene_id",
    by.y = "ENSEMBL",
    all.x = TRUE,
    sort = FALSE
  )

  order_index <- match(
    res_df$gene_id,
    merged$gene_id
  )

  merged <- merged[order_index, , drop = FALSE]

  merged
}

# ============================================================
# Result-processing helper
# ============================================================

process_result <- function(
  dds_object,
  result_object,
  shrink_coef,
  contrast_id,
  numerator,
  denominator
) {
  cat("Processing:", contrast_id, "\n")

  shrunk <- lfcShrink(
    dds = dds_object,
    coef = shrink_coef,
    type = "apeglm",
    quiet = TRUE
  )

  raw_df <- as.data.frame(result_object)
  shrunk_df <- as.data.frame(shrunk)

  raw_df$log2FoldChange_unshrunken <- raw_df$log2FoldChange
  raw_df$lfcSE_unshrunken <- raw_df$lfcSE

  raw_df$log2FoldChange <- shrunk_df$log2FoldChange
  raw_df$lfcSE <- shrunk_df$lfcSE

  annotated <- annotate_results(raw_df)

  annotated$contrast <- contrast_id
  annotated$numerator <- numerator
  annotated$denominator <- denominator

  annotated$significance <- "Not significant"

  annotated$significance[
    !is.na(annotated$padj) &
    annotated$padj < alpha_threshold &
    annotated$log2FoldChange >= lfc_threshold
  ] <- "Upregulated"

  annotated$significance[
    !is.na(annotated$padj) &
    annotated$padj < alpha_threshold &
    annotated$log2FoldChange <= -lfc_threshold
  ] <- "Downregulated"

  annotated$significance <- factor(
    annotated$significance,
    levels = c(
      "Downregulated",
      "Not significant",
      "Upregulated"
    )
  )

  annotated <- annotated[
    order(
      is.na(annotated$padj),
      annotated$padj
    ),
    ,
    drop = FALSE
  ]

  full_file <- file.path(
    output_dir,
    paste0(contrast_id, "_all_genes.tsv")
  )

  sig_file <- file.path(
    output_dir,
    paste0(contrast_id, "_significant_genes.tsv")
  )

  fwrite(
    annotated,
    full_file,
    sep = "\t",
    na = "NA"
  )

  significant <- annotated[
    annotated$significance != "Not significant",
    ,
    drop = FALSE
  ]

  fwrite(
    significant,
    sig_file,
    sep = "\t",
    na = "NA"
  )

  fwrite(
    annotated,
    file.path(
      source_dir,
      paste0(
        contrast_id,
        "_differential_expression_source_data.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  top_genes <- annotated[
    !is.na(annotated$padj),
    ,
    drop = FALSE
  ]

  top_genes <- head(top_genes, 25)

  fwrite(
    top_genes,
    file.path(
      supp_table_dir,
      paste0(
        contrast_id,
        "_top25_genes.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  summary_row <- data.frame(
    contrast = contrast_id,
    numerator = numerator,
    denominator = denominator,
    tested_genes = nrow(annotated),
    genes_with_finite_padj = sum(!is.na(annotated$padj)),
    upregulated = sum(
      annotated$significance == "Upregulated",
      na.rm = TRUE
    ),
    downregulated = sum(
      annotated$significance == "Downregulated",
      na.rm = TRUE
    ),
    total_significant = sum(
      annotated$significance != "Not significant",
      na.rm = TRUE
    ),
    alpha = alpha_threshold,
    absolute_log2fc_threshold = lfc_threshold,
    stringsAsFactors = FALSE
  )

  # ----------------------------------------------------------
  # MA plot
  # ----------------------------------------------------------

  ma_data <- annotated[
    !is.na(annotated$baseMean) &
    is.finite(annotated$log2FoldChange),
    ,
    drop = FALSE
  ]

  p_ma <- ggplot(
    ma_data,
    aes(
      x = baseMean,
      y = log2FoldChange,
      shape = significance
    )
  ) +
    geom_point(
      alpha = 0.55,
      size = 1.2
    ) +
    scale_x_log10() +
    geom_hline(
      yintercept = c(-1, 0, 1),
      linetype = c("dashed", "solid", "dashed"),
      linewidth = c(0.5, 0.4, 0.5)
    ) +
    coord_cartesian(
      ylim = c(-8, 8)
    ) +
    labs(
      x = "Mean normalized expression",
      y = "Shrunken log2 fold change",
      title = paste0(
        numerator,
        " vs ",
        denominator
      ),
      shape = "Classification"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      )
    )

  pdf_file <- file.path(
    supp_figure_dir,
    paste0(
      "MA_",
      contrast_id,
      ".pdf"
    )
  )

  tiff_file <- file.path(
    supp_figure_dir,
    paste0(
      "MA_",
      contrast_id,
      ".tiff"
    )
  )

  ggsave(
    pdf_file,
    p_ma,
    width = 7,
    height = 5.5
  )

  ggsave(
    tiff_file,
    p_ma,
    width = 7,
    height = 5.5,
    dpi = 600,
    compression = "lzw"
  )

  saveRDS(
    result_object,
    file.path(
      output_dir,
      paste0(
        contrast_id,
        "_raw_DESeqResults.rds"
      )
    )
  )

  saveRDS(
    shrunk,
    file.path(
      output_dir,
      paste0(
        contrast_id,
        "_apeglm_DESeqResults.rds"
      )
    )
  )

  cat(
    "Upregulated:",
    summary_row$upregulated,
    "\n"
  )

  cat(
    "Downregulated:",
    summary_row$downregulated,
    "\n"
  )

  cat(
    "Total significant:",
    summary_row$total_significant,
    "\n\n"
  )

  summary_row
}

# ============================================================
# Comparison 1: Y537S_DMSO vs WT_DMSO
# ============================================================

res_mutant_vs_wt <- results(
  dds,
  name = "condition_Y537S_DMSO_vs_WT_DMSO",
  alpha = alpha_threshold
)

summary_1 <- process_result(
  dds_object = dds,
  result_object = res_mutant_vs_wt,
  shrink_coef = "condition_Y537S_DMSO_vs_WT_DMSO",
  contrast_id = "Y537S_DMSO_vs_WT_DMSO",
  numerator = "Y537S_DMSO",
  denominator = "WT_DMSO"
)

# ============================================================
# Comparison 2: Y537S_OTX015 vs WT_DMSO
# ============================================================

res_otx_vs_wt <- results(
  dds,
  name = "condition_Y537S_OTX015_vs_WT_DMSO",
  alpha = alpha_threshold
)

summary_2 <- process_result(
  dds_object = dds,
  result_object = res_otx_vs_wt,
  shrink_coef = "condition_Y537S_OTX015_vs_WT_DMSO",
  contrast_id = "Y537S_OTX015_vs_WT_DMSO",
  numerator = "Y537S_OTX015",
  denominator = "WT_DMSO"
)

# ============================================================
# Comparison 3: Y537S_OTX015 vs Y537S_DMSO
#
# Relevel and refit so this comparison becomes a named
# coefficient compatible with apeglm.
# ============================================================

dds_mutant_reference <- dds

dds_mutant_reference$condition <- relevel(
  dds_mutant_reference$condition,
  ref = "Y537S_DMSO"
)

design(dds_mutant_reference) <- ~ condition

dds_mutant_reference <- DESeq(
  dds_mutant_reference,
  test = "Wald",
  fitType = "parametric",
  quiet = FALSE
)

cat("Refitted coefficient names:\n")
print(resultsNames(dds_mutant_reference))
cat("\n")

required_coef <- "condition_Y537S_OTX015_vs_Y537S_DMSO"

if (!required_coef %in% resultsNames(dds_mutant_reference)) {
  stop(
    "Required coefficient was not generated: ",
    required_coef
  )
}

res_otx_vs_mutant <- results(
  dds_mutant_reference,
  name = required_coef,
  alpha = alpha_threshold
)

summary_3 <- process_result(
  dds_object = dds_mutant_reference,
  result_object = res_otx_vs_mutant,
  shrink_coef = required_coef,
  contrast_id = "Y537S_OTX015_vs_Y537S_DMSO",
  numerator = "Y537S_OTX015",
  denominator = "Y537S_DMSO"
)

saveRDS(
  dds_mutant_reference,
  file.path(
    output_dir,
    "dds_Y537S_DMSO_reference.rds"
  )
)

# ============================================================
# Combined summaries
# ============================================================

summary_table <- rbind(
  summary_1,
  summary_2,
  summary_3
)

fwrite(
  summary_table,
  file.path(
    table_dir,
    "Table_5_differential_expression_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_table,
  file.path(
    source_dir,
    "differential_expression_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# DEG count plot
# ============================================================

count_plot_data <- rbind(
  data.frame(
    contrast = summary_table$contrast,
    regulation = "Upregulated",
    count = summary_table$upregulated
  ),
  data.frame(
    contrast = summary_table$contrast,
    regulation = "Downregulated",
    count = summary_table$downregulated
  )
)

count_plot_data$contrast <- factor(
  count_plot_data$contrast,
  levels = summary_table$contrast
)

count_plot_data$regulation <- factor(
  count_plot_data$regulation,
  levels = c(
    "Downregulated",
    "Upregulated"
  )
)

fwrite(
  count_plot_data,
  file.path(
    source_dir,
    "Figure_6A_DEG_count_source_data.tsv"
  ),
  sep = "\t"
)

p_count <- ggplot(
  count_plot_data,
  aes(
    x = contrast,
    y = count,
    shape = regulation
  )
) +
  geom_point(
    size = 4
  ) +
  geom_segment(
    aes(
      xend = contrast,
      y = 0,
      yend = count
    ),
    linewidth = 0.7
  ) +
  labs(
    x = NULL,
    y = "Number of differentially expressed genes",
    title = "Differential-expression summary",
    shape = "Regulation"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

ggsave(
  file.path(
    figure_dir,
    "Figure_6A_DEG_summary.pdf"
  ),
  p_count,
  width = 8,
  height = 5.5
)

ggsave(
  file.path(
    figure_dir,
    "Figure_6A_DEG_summary.tiff"
  ),
  p_count,
  width = 8,
  height = 5.5,
  dpi = 600,
  compression = "lzw"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_dir,
    "sessionInfo_differential_expression.txt"
  )
)

cat("Differential-expression workflow completed.\n")
cat("Completed:", format(Sys.time()), "\n")
cat("Summary table:\n")
print(summary_table)
