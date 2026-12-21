#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(msigdbr)
  library(fgsea)
  library(ggplot2)
  library(enrichplot)
  library(patchwork)
})

options(stringsAsFactors = FALSE)

project_dir <- normalizePath(".", mustWork = TRUE)

contrast_dir <- file.path(
  project_dir,
  "results",
  "deseq2",
  "contrasts"
)

output_dir <- file.path(
  project_dir,
  "results",
  "enrichment"
)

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

dirs <- c(
  output_dir,
  gsea_dir,
  figure_dir,
  supp_figure_dir,
  table_dir,
  supp_table_dir,
  source_dir,
  log_dir
)

for (d in dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(
  log_dir,
  "06_functional_enrichment.log"
)

zz <- file(log_file, open = "wt")

sink(
  zz,
  type = "output",
  split = TRUE
)

sink(
  zz,
  type = "message",
  append = TRUE
)

on.exit({
  sink(type = "message")
  sink(type = "output")
  close(zz)
}, add = TRUE)

cat("Functional enrichment workflow\n")
cat("Started:", format(Sys.time()), "\n\n")

alpha_threshold <- 0.05
lfc_threshold <- 1

contrasts <- c(
  "Y537S_DMSO_vs_WT_DMSO",
  "Y537S_OTX015_vs_WT_DMSO",
  "Y537S_OTX015_vs_Y537S_DMSO"
)

# ============================================================
# Hallmark gene sets
# ============================================================

cat("Loading MSigDB Hallmark gene sets...\n")

hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

hallmark_sets <- split(
  hallmark$ncbi_gene,
  hallmark$gs_name
)

hallmark_sets <- lapply(
  hallmark_sets,
  function(x) unique(as.character(x))
)

cat("Hallmark gene sets:", length(hallmark_sets), "\n\n")

# ============================================================
# Helper functions
# ============================================================

safe_ratio <- function(x) {
  parts <- strsplit(x, "/")[[1]]
  as.numeric(parts[1]) / as.numeric(parts[2])
}

save_enrichment_table <- function(
  object,
  filename
) {
  df <- as.data.frame(object)

  if (nrow(df) > 0) {
    fwrite(
      df,
      filename,
      sep = "\t",
      na = "NA"
    )
  } else {
    fwrite(
      data.frame(),
      filename,
      sep = "\t"
    )
  }

  invisible(df)
}

make_dotplot <- function(
  df,
  title,
  top_n = 15
) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  df <- df[
    !is.na(df$p.adjust),
    ,
    drop = FALSE
  ]

  df <- df[
    order(df$p.adjust),
    ,
    drop = FALSE
  ]

  df <- head(df, top_n)

  if ("GeneRatio" %in% colnames(df)) {
    df$GeneRatioNumeric <- vapply(
      df$GeneRatio,
      safe_ratio,
      numeric(1)
    )
  } else {
    df$GeneRatioNumeric <- NA_real_
  }

  df$Description <- factor(
    df$Description,
    levels = rev(df$Description)
  )

  ggplot(
    df,
    aes(
      x = GeneRatioNumeric,
      y = Description,
      size = Count,
      shape = p.adjust < 0.01
    )
  ) +
    geom_point() +
    labs(
      x = "Gene ratio",
      y = NULL,
      title = title,
      size = "Gene count",
      shape = "FDR < 0.01"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text.y = element_text(
        size = 8
      )
    )
}

make_gsea_dotplot <- function(
  df,
  title,
  top_n = 15
) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  df <- df[
    !is.na(df$padj),
    ,
    drop = FALSE
  ]

  df <- df[
    order(df$padj),
    ,
    drop = FALSE
  ]

  df <- head(df, top_n)

  df$pathway <- factor(
    df$pathway,
    levels = rev(df$pathway)
  )

  ggplot(
    df,
    aes(
      x = NES,
      y = pathway,
      size = size,
      shape = NES > 0
    )
  ) +
    geom_point() +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    labs(
      x = "Normalized enrichment score",
      y = NULL,
      title = title,
      size = "Gene-set size",
      shape = "Positive NES"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text.y = element_text(
        size = 8
      )
    )
}

# ============================================================
# Analysis loop
# ============================================================

summary_rows <- list()

for (contrast_id in contrasts) {

  cat("==================================================\n")
  cat("Processing:", contrast_id, "\n")
  cat("==================================================\n")

  input_file <- file.path(
    contrast_dir,
    paste0(
      contrast_id,
      "_all_genes.tsv"
    )
  )

  dat <- fread(
    input_file,
    data.table = FALSE
  )

  dat$ENTREZID <- as.character(dat$ENTREZID)

  # ----------------------------------------------------------
  # Statistical universe
  # ----------------------------------------------------------

  universe <- unique(
    dat$ENTREZID[
      !is.na(dat$ENTREZID) &
      dat$ENTREZID != ""
    ]
  )

  up_genes <- unique(
    dat$ENTREZID[
      !is.na(dat$padj) &
      dat$padj < alpha_threshold &
      dat$log2FoldChange >= lfc_threshold &
      !is.na(dat$ENTREZID) &
      dat$ENTREZID != ""
    ]
  )

  down_genes <- unique(
    dat$ENTREZID[
      !is.na(dat$padj) &
      dat$padj < alpha_threshold &
      dat$log2FoldChange <= -lfc_threshold &
      !is.na(dat$ENTREZID) &
      dat$ENTREZID != ""
    ]
  )

  cat("Background genes:", length(universe), "\n")
  cat("Upregulated Entrez genes:", length(up_genes), "\n")
  cat("Downregulated Entrez genes:", length(down_genes), "\n")

  # ----------------------------------------------------------
  # GO enrichment
  # ----------------------------------------------------------

  go_results <- list()

  for (direction in c("Up", "Down")) {

    gene_list <- if (
      direction == "Up"
    ) {
      up_genes
    } else {
      down_genes
    }

    for (ontology in c("BP", "MF", "CC")) {

      result <- enrichGO(
        gene = gene_list,
        universe = universe,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = ontology,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05,
        readable = TRUE
      )

      result <- simplify(
        result,
        cutoff = 0.7,
        by = "p.adjust",
        select_fun = min
      )

      key <- paste(
        direction,
        ontology,
        sep = "_"
      )

      go_results[[key]] <- result

      out_file <- file.path(
        output_dir,
        paste0(
          contrast_id,
          "_GO_",
          ontology,
          "_",
          direction,
          ".tsv"
        )
      )

      go_df <- save_enrichment_table(
        result,
        out_file
      )

      if (nrow(go_df) > 0) {
        fwrite(
          go_df,
          file.path(
            source_dir,
            paste0(
              contrast_id,
              "_GO_",
              ontology,
              "_",
              direction,
              "_source_data.tsv"
            )
          ),
          sep = "\t",
          na = "NA"
        )
      }
    }
  }

  # ----------------------------------------------------------
  # KEGG enrichment
  # ----------------------------------------------------------

  kegg_up <- enrichKEGG(
    gene = up_genes,
    universe = universe,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )

  kegg_down <- enrichKEGG(
    gene = down_genes,
    universe = universe,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.05
  )

  kegg_up_df <- save_enrichment_table(
    kegg_up,
    file.path(
      output_dir,
      paste0(
        contrast_id,
        "_KEGG_Up.tsv"
      )
    )
  )

  kegg_down_df <- save_enrichment_table(
    kegg_down,
    file.path(
      output_dir,
      paste0(
        contrast_id,
        "_KEGG_Down.tsv"
      )
    )
  )

  # ----------------------------------------------------------
  # Hallmark GSEA
  # Rank by signed Wald statistic.
  # ----------------------------------------------------------

  ranking_df <- dat[
    !is.na(dat$stat) &
    is.finite(dat$stat) &
    !is.na(dat$ENTREZID) &
    dat$ENTREZID != "",
    c(
      "ENTREZID",
      "stat"
    ),
    drop = FALSE
  ]

  ranking_df <- ranking_df[
    order(
      abs(ranking_df$stat),
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]

  ranking_df <- ranking_df[
    !duplicated(ranking_df$ENTREZID),
    ,
    drop = FALSE
  ]

  ranks <- ranking_df$stat
  names(ranks) <- ranking_df$ENTREZID

  ranks <- sort(
    ranks,
    decreasing = TRUE
  )

  fwrite(
    data.frame(
      ENTREZID = names(ranks),
      ranking_statistic = as.numeric(ranks)
    ),
    file.path(
      gsea_dir,
      paste0(
        contrast_id,
        "_GSEA_ranked_genes.tsv"
      )
    ),
    sep = "\t"
  )

  set.seed(12345)

  gsea_result <- fgseaMultilevel(
    pathways = hallmark_sets,
    stats = ranks,
    minSize = 15,
    maxSize = 500,
    eps = 0
  )

  gsea_result <- as.data.frame(
    gsea_result
  )

  gsea_result <- gsea_result[
    order(gsea_result$padj),
    ,
    drop = FALSE
  ]

  if ("leadingEdge" %in% names(gsea_result)) {
    gsea_result$leadingEdge <- vapply(
      gsea_result$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }

  fwrite(
    gsea_result,
    file.path(
      gsea_dir,
      paste0(
        contrast_id,
        "_Hallmark_GSEA.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  fwrite(
    gsea_result,
    file.path(
      source_dir,
      paste0(
        contrast_id,
        "_Hallmark_GSEA_source_data.tsv"
      )
    ),
    sep = "\t",
    na = "NA"
  )

  # ----------------------------------------------------------
  # Contrast-specific plots
  # ----------------------------------------------------------

  go_bp_up_df <- as.data.frame(
    go_results[["Up_BP"]]
  )

  go_bp_down_df <- as.data.frame(
    go_results[["Down_BP"]]
  )

  p_go_up <- make_dotplot(
    go_bp_up_df,
    paste0(
      contrast_id,
      "\nGO Biological Process — Upregulated"
    )
  )

  p_go_down <- make_dotplot(
    go_bp_down_df,
    paste0(
      contrast_id,
      "\nGO Biological Process — Downregulated"
    )
  )

  if (!is.null(p_go_up)) {
    ggsave(
      file.path(
        supp_figure_dir,
        paste0(
          "GO_BP_Up_",
          contrast_id,
          ".pdf"
        )
      ),
      p_go_up,
      width = 8,
      height = 6
    )
  }

  if (!is.null(p_go_down)) {
    ggsave(
      file.path(
        supp_figure_dir,
        paste0(
          "GO_BP_Down_",
          contrast_id,
          ".pdf"
        )
      ),
      p_go_down,
      width = 8,
      height = 6
    )
  }

  p_kegg_up <- make_dotplot(
    kegg_up_df,
    paste0(
      contrast_id,
      "\nKEGG — Upregulated"
    )
  )

  p_kegg_down <- make_dotplot(
    kegg_down_df,
    paste0(
      contrast_id,
      "\nKEGG — Downregulated"
    )
  )

  if (!is.null(p_kegg_up)) {
    ggsave(
      file.path(
        supp_figure_dir,
        paste0(
          "KEGG_Up_",
          contrast_id,
          ".pdf"
        )
      ),
      p_kegg_up,
      width = 8,
      height = 6
    )
  }

  if (!is.null(p_kegg_down)) {
    ggsave(
      file.path(
        supp_figure_dir,
        paste0(
          "KEGG_Down_",
          contrast_id,
          ".pdf"
        )
      ),
      p_kegg_down,
      width = 8,
      height = 6
    )
  }

  significant_gsea <- gsea_result[
    !is.na(gsea_result$padj) &
    gsea_result$padj < 0.05,
    ,
    drop = FALSE
  ]

  p_gsea <- make_gsea_dotplot(
    significant_gsea,
    paste0(
      contrast_id,
      "\nHallmark GSEA"
    )
  )

  if (!is.null(p_gsea)) {
    ggsave(
      file.path(
        supp_figure_dir,
        paste0(
          "Hallmark_GSEA_",
          contrast_id,
          ".pdf"
        )
      ),
      p_gsea,
      width = 8,
      height = 6
    )
  }

  # ----------------------------------------------------------
  # Summary
  # ----------------------------------------------------------

  summary_rows[[contrast_id]] <- data.frame(
    contrast = contrast_id,
    background_entrez_genes = length(universe),
    upregulated_entrez_genes = length(up_genes),
    downregulated_entrez_genes = length(down_genes),

    GO_BP_up = nrow(
      as.data.frame(
        go_results[["Up_BP"]]
      )
    ),

    GO_BP_down = nrow(
      as.data.frame(
        go_results[["Down_BP"]]
      )
    ),

    KEGG_up = nrow(kegg_up_df),
    KEGG_down = nrow(kegg_down_df),

    Hallmark_GSEA_FDR05 = sum(
      !is.na(gsea_result$padj) &
      gsea_result$padj < 0.05
    ),

    Hallmark_GSEA_positive = sum(
      !is.na(gsea_result$padj) &
      gsea_result$padj < 0.05 &
      gsea_result$NES > 0
    ),

    Hallmark_GSEA_negative = sum(
      !is.na(gsea_result$padj) &
      gsea_result$padj < 0.05 &
      gsea_result$NES < 0
    ),

    stringsAsFactors = FALSE
  )
}

# ============================================================
# Combined summary table
# ============================================================

summary_table <- do.call(
  rbind,
  summary_rows
)

fwrite(
  summary_table,
  file.path(
    table_dir,
    "Table_6_functional_enrichment_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_table,
  file.path(
    source_dir,
    "functional_enrichment_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# Figure 7 uses ONLY the primary mutation contrast, upregulated genes.
# The Hallmark results for this contrast are exported separately, avoiding
# duplication with the reciprocal NES figure (Figure 8).
mutation_id <- "Y537S_DMSO_vs_WT_DMSO"
read_sig <- function(path, fdr_column) {
  if (!file.exists(path)) stop("Missing input: ", path)
  d <- fread(path, data.table = FALSE)
  if (nrow(d) == 0) return(d)
  stopifnot(fdr_column %in% names(d))
  d[!is.na(d[[fdr_column]]) & d[[fdr_column]] < 0.05, , drop = FALSE]
}
main_go <- read_sig(file.path(output_dir, paste0(mutation_id, "_GO_BP_Up.tsv")), "p.adjust")
main_kegg <- read_sig(file.path(output_dir, paste0(mutation_id, "_KEGG_Up.tsv")), "p.adjust")
# Correct mutation contrast instead of treatment-vs-mutant.
main_gsea <- read_sig(file.path(gsea_dir, paste0(mutation_id, "_Hallmark_GSEA.tsv")), "padj")
p1 <- make_dotplot(main_go, "A. GO Biological Process: upregulated")
p2 <- make_dotplot(main_kegg, "B. KEGG pathways: upregulated")
if (is.null(p1) || is.null(p2)) stop("Primary GO/KEGG panel unavailable; inspect enrichment inputs.")
combined <- wrap_plots(p1, p2, ncol=2)
ggsave(file.path(figure_dir,"Figure_7_primary_GO_KEGG.pdf"), combined, width=13, height=7)
ggsave(file.path(figure_dir,"Figure_7_primary_GO_KEGG.tiff"), combined,
       width=13, height=7, dpi=600, compression="lzw")
fwrite(main_go, file.path(source_dir,"Figure_7A_primary_GO_BP_Up.tsv"), sep="\t")
fwrite(main_kegg, file.path(source_dir,"Figure_7B_primary_KEGG_Up.tsv"), sep="\t")
fwrite(main_gsea, file.path(source_dir,"mutation_Hallmark_all_significant.tsv"), sep="\t")
p3 <- make_gsea_dotplot(main_gsea, "Mutation contrast: all significant Hallmark sets",top_n=nrow(main_gsea))
if (!is.null(p3)) {
  ggsave(file.path(supp_figure_dir,"Mutation_Hallmark_all_significant.pdf"),
         p3, width=9, height=7)
}
cat("Figure 7 contrast:", mutation_id, "; GO and KEGG direction: UP\n")
