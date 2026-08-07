#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

project_dir <- "/mnt/d/GSE206185_RNAseq_Manuscript"

input_file <- file.path(
  project_dir,
  "results",
  "source_data",
  "salmon_quantification_summary.tsv"
)

figure_dir <- file.path(project_dir, "figures", "main")
table_dir  <- file.path(project_dir, "tables", "main")
source_dir <- file.path(project_dir, "results", "source_data")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cat("Figure 4 and Table 3: Salmon quantification QC\n")
cat("Started:", format(Sys.time()), "\n\n")

x <- fread(input_file, data.table = FALSE)

sample_map <- c(
  SRR19662871 = "OTX015_1",
  SRR19662872 = "OTX015_2",
  SRR19662875 = "Y537S_1",
  SRR19662876 = "Y537S_2",
  SRR19662881 = "WT_1",
  SRR19662882 = "WT_2"
)

condition_map <- c(
  SRR19662871 = "Y537S OTX015",
  SRR19662872 = "Y537S OTX015",
  SRR19662875 = "Y537S DMSO",
  SRR19662876 = "Y537S DMSO",
  SRR19662881 = "WT DMSO",
  SRR19662882 = "WT DMSO"
)

x$Sample <- sample_map[x$sra_run]
x$Condition <- condition_map[x$sra_run]

sample_order <- c(
  "WT_1",
  "WT_2",
  "Y537S_1",
  "Y537S_2",
  "OTX015_1",
  "OTX015_2"
)

x$Sample <- factor(
  x$Sample,
  levels = sample_order
)

# ============================================================
# Table 3
# ============================================================

table3 <- data.frame(
  Sample = as.character(x$Sample),
  SRA_run = x$sra_run,
  Condition = x$Condition,
  Processed_reads = x$num_processed,
  Mapped_reads = x$num_mapped,
  Mapping_rate_percent = round(x$percent_mapped, 2),
  Decoy_fragments = x$num_decoy_fragments,
  Library_format = x$expected_format,
  Compatible_fragment_ratio = x$compatible_fragment_ratio,
  Assigned_fragments = x$num_assigned_fragments,
  stringsAsFactors = FALSE
)

table3 <- table3[
  match(sample_order, table3$Sample),
  ,
  drop = FALSE
]

fwrite(
  table3,
  file.path(
    table_dir,
    "Table_3_Salmon_quantification_statistics.tsv"
  ),
  sep = "\t"
)

cat("Table 3 written successfully.\n")

# ============================================================
# Figure 4A — processed and mapped reads
# ============================================================

reads_long <- rbind(
  data.frame(
    Sample = x$Sample,
    Metric = "Processed",
    Reads_millions = x$num_processed / 1e6
  ),
  data.frame(
    Sample = x$Sample,
    Metric = "Mapped",
    Reads_millions = x$num_mapped / 1e6
  )
)

pA <- ggplot(
  reads_long,
  aes(
    x = Sample,
    y = Reads_millions,
    shape = Metric,
    group = Metric
  )
) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.7) +
  labs(
    title = "A. Processed and mapped reads",
    x = NULL,
    y = "Fragments (millions)",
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
# Figure 4B — mapping rate
# ============================================================

pB <- ggplot(
  x,
  aes(
    x = Sample,
    y = percent_mapped
  )
) +
  geom_col(width = 0.72) +
  geom_text(
    aes(
      label = sprintf("%.2f%%", percent_mapped)
    ),
    vjust = -0.4,
    size = 3
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    title = "B. Salmon mapping rate",
    x = NULL,
    y = "Mapped fragments (%)"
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
# Figure 4C — decoy fragments
# ============================================================

pC <- ggplot(
  x,
  aes(
    x = Sample,
    y = num_decoy_fragments / 1e6
  )
) +
  geom_col(width = 0.72) +
  geom_text(
    aes(
      label = sprintf("%.2f", num_decoy_fragments / 1e6)
    ),
    vjust = -0.4,
    size = 3
  ) +
  labs(
    title = "C. Decoy-assigned fragments",
    x = NULL,
    y = "Fragments (millions)"
  ) +
  coord_cartesian(
    ylim = c(
      0,
      max(x$num_decoy_fragments / 1e6) * 1.18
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
# Combined Figure 4
# ============================================================

combined <- (pA | pB) / pC

ggsave(
  file.path(
    figure_dir,
    "Figure_4_Salmon_quantification_QC.pdf"
  ),
  combined,
  width = 13,
  height = 9
)

ggsave(
  file.path(
    figure_dir,
    "Figure_4_Salmon_quantification_QC.tiff"
  ),
  combined,
  width = 13,
  height = 9,
  dpi = 600,
  compression = "lzw"
)

fwrite(
  x,
  file.path(
    source_dir,
    "Figure_4_Salmon_quantification_QC_source_data.tsv"
  ),
  sep = "\t"
)

cat("\nFigure 4 completed successfully.\n")
cat("Completed:", format(Sys.time()), "\n")
