#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

multiqc_dir <- file.path(
  project_dir,
  "results",
  "multiqc",
  "GSE206185_MultiQC_report_data"
)

general_stats_file <- file.path(
  multiqc_dir,
  "multiqc_general_stats.txt"
)

fastqc_file <- file.path(
  multiqc_dir,
  "multiqc_fastqc.txt"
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

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cat("Figure 3: FastQC/MultiQC summary\n")
cat("Started:", format(Sys.time()), "\n\n")

# ============================================================
# Read general statistics
# ============================================================

general <- fread(
  general_stats_file,
  data.table = FALSE
)

names(general) <- c(
  "Sample",
  "Percent_duplicates",
  "Percent_GC",
  "Average_sequence_length",
  "Median_sequence_length",
  "Percent_fails",
  "Total_sequences_millions"
)

sample_order <- c(
  "SRR19662881",
  "SRR19662882",
  "SRR19662875",
  "SRR19662876",
  "SRR19662871",
  "SRR19662872"
)

condition_map <- c(
  SRR19662881 = "WT DMSO",
  SRR19662882 = "WT DMSO",
  SRR19662875 = "Y537S DMSO",
  SRR19662876 = "Y537S DMSO",
  SRR19662871 = "Y537S OTX015",
  SRR19662872 = "Y537S OTX015"
)

general$Condition <- condition_map[general$Sample]

general$Sample <- factor(
  general$Sample,
  levels = sample_order
)

# ============================================================
# Panel A — sequencing depth
# ============================================================

pA <- ggplot(
  general,
  aes(
    x = Sample,
    y = Total_sequences_millions
  )
) +
  geom_col(width = 0.72) +
  geom_text(
    aes(
      label = sprintf("%.1f", Total_sequences_millions)
    ),
    vjust = -0.4,
    size = 3
  ) +
  labs(
    title = "A. Sequencing depth",
    x = NULL,
    y = "Reads (millions)"
  ) +
  coord_cartesian(
    ylim = c(
      0,
      max(general$Total_sequences_millions) * 1.15
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

# ============================================================
# Panel B — GC content and duplication
# ============================================================

qc_long <- rbind(
  data.frame(
    Sample = general$Sample,
    Metric = "GC content (%)",
    Value = general$Percent_GC
  ),
  data.frame(
    Sample = general$Sample,
    Metric = "Duplicate reads (%)",
    Value = general$Percent_duplicates
  )
)

pB <- ggplot(
  qc_long,
  aes(
    x = Sample,
    y = Value,
    shape = Metric,
    group = Metric
  )
) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.6) +
  labs(
    title = "B. GC content and sequence duplication",
    x = NULL,
    y = "Percentage",
    shape = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "bottom"
  )

# ============================================================
# Panel C — FastQC module status
# ============================================================

fastqc <- fread(
  fastqc_file,
  data.table = FALSE
)

status_columns <- c(
  "basic_statistics",
  "per_base_sequence_quality",
  "per_tile_sequence_quality",
  "per_sequence_quality_scores",
  "per_base_sequence_content",
  "per_sequence_gc_content",
  "per_base_n_content",
  "sequence_length_distribution",
  "sequence_duplication_levels",
  "overrepresented_sequences",
  "adapter_content"
)

status_labels <- c(
  basic_statistics = "Basic statistics",
  per_base_sequence_quality = "Per-base quality",
  per_tile_sequence_quality = "Per-tile quality",
  per_sequence_quality_scores = "Per-sequence quality",
  per_base_sequence_content = "Per-base content",
  per_sequence_gc_content = "GC distribution",
  per_base_n_content = "N content",
  sequence_length_distribution = "Read length",
  sequence_duplication_levels = "Duplication",
  overrepresented_sequences = "Overrepresented sequences",
  adapter_content = "Adapter content"
)

status_long <- do.call(
  rbind,
  lapply(status_columns, function(col) {
    data.frame(
      Sample = fastqc$Sample,
      Module = status_labels[[col]],
      Status = fastqc[[col]],
      stringsAsFactors = FALSE
    )
  })
)

status_long$Sample <- factor(
  status_long$Sample,
  levels = sample_order
)

status_long$Module <- factor(
  status_long$Module,
  levels = rev(unname(status_labels))
)

status_long$Status <- factor(
  status_long$Status,
  levels = c("pass", "warn", "fail")
)

pC <- ggplot(
  status_long,
  aes(
    x = Sample,
    y = Module,
    fill = Status
  )
) +
  geom_tile(
    linewidth = 0.3
  ) +
  scale_fill_manual(
    values = c(
      pass = "#2E8B57",
      warn = "#E6A700",
      fail = "#B22222"
    ),
    drop = FALSE
  ) +
  labs(
    title = "C. FastQC module status",
    x = NULL,
    y = NULL,
    fill = "Status"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "bottom"
  )

# ============================================================
# Combined Figure 3
# ============================================================

combined <- (
  pA | pB
) /
  pC +
  plot_layout(
    heights = c(1, 1.35)
  )

ggsave(
  file.path(
    figure_dir,
    "Figure_3_raw_read_quality_control.pdf"
  ),
  combined,
  width = 13,
  height = 10
)

ggsave(
  file.path(
    figure_dir,
    "Figure_3_raw_read_quality_control.tiff"
  ),
  combined,
  width = 13,
  height = 10,
  dpi = 600,
  compression = "lzw"
)

# ============================================================
# Source data
# ============================================================

fwrite(
  general,
  file.path(
    source_dir,
    "Figure_3A_3B_MultiQC_general_stats_source_data.tsv"
  ),
  sep = "\t"
)

fwrite(
  status_long,
  file.path(
    source_dir,
    "Figure_3C_FastQC_status_source_data.tsv"
  ),
  sep = "\t"
)

cat("\nFigure 3 completed successfully.\n")
cat("Completed:", format(Sys.time()), "\n")
