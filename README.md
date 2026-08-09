# Reproducible RNA-seq Analysis of ESR1 Y537S and OTX015 Treatment

## Overview

This repository contains a reproducible RNA-seq analysis workflow for evaluating transcriptional changes associated with the activating ESR1 Y537S mutation and pharmacologic treatment with the BET inhibitor OTX015.

Publicly available RNA-seq data from GEO/SRA accession GSE206185 were processed from raw sequencing reads through transcript quantification, gene-level differential-expression analysis, sample-level quality assessment, functional enrichment, Hallmark gene-set enrichment analysis (GSEA), and leading-edge analysis.

The workflow was designed to provide a transparent and reproducible computational framework in which the major analysis steps, software environments, reference resources, statistical parameters, source data, manuscript tables, and figure-generation scripts are preserved.

---

## Experimental Design

Six RNA-seq samples representing three experimental conditions were analyzed:

| Group | ESR1 status | Treatment | Replicates |
|---|---|---|---:|
| WT DMSO | WT | DMSO | 2 |
| Y537S DMSO | ESR1 Y537S | DMSO | 2 |
| Y537S OTX015 | ESR1 Y537S | OTX015 | 2 |

The three principal differential-expression contrasts were:

1. `Y537S_DMSO_vs_WT_DMSO`
2. `Y537S_OTX015_vs_WT_DMSO`
3. `Y537S_OTX015_vs_Y537S_DMSO`

The first contrast evaluates transcriptional changes associated with ESR1 Y537S relative to wild-type cells.

The third contrast evaluates transcriptional responses to OTX015 within the ESR1 Y537S background.

The second contrast provides an additional comparison of OTX015-treated Y537S cells with WT DMSO controls.

---

## Samples

| Sample | SRA accession | Condition | ESR1 status | Treatment | Replicate | Layout |
|---|---|---|---|---|---:|---|
| OTX015_1 | SRR19662871 | Y537S_OTX015 | Y537S | OTX015 | 1 | single |
| OTX015_2 | SRR19662872 | Y537S_OTX015 | Y537S | OTX015 | 2 | single |
| Y537S_1 | SRR19662875 | Y537S_DMSO | Y537S | DMSO | 1 | single |
| Y537S_2 | SRR19662876 | Y537S_DMSO | Y537S | DMSO | 2 | single |
| WT_1 | SRR19662881 | WT_DMSO | WT | DMSO | 1 | single |
| WT_2 | SRR19662882 | WT_DMSO | WT | DMSO | 2 | single |

Machine-readable metadata are stored in:

`data/metadata/samples.csv`

---

## Repository Structure

```text
GSE206185_RNAseq_Manuscript/
│
├── data/
│   └── metadata/
│       └── samples.csv
│
├── reference/
│   └── gencode_v25/
│       ├── SHA256SUMS.txt
│       ├── gencode_v25_annotation_summary.tsv
│       ├── gencode_v25_transcript_count.txt
│       ├── reference_file_sizes.txt
│       └── salmon_index_build_summary.txt
│
├── scripts/
│   ├── bash/
│   │   ├── 01_download_convert_fastqc.sh
│   │   ├── 04_download_gencode_v25.sh
│   │   ├── 05_build_salmon_index.sh
│   │   └── 06_salmon_quantification.sh
│   │
│   └── R/
│       ├── 00_study_design_workflow.R
│       ├── 00b_fastqc_multiqc_figure.R
│       ├── 00c_salmon_qc_table_figure.R
│       ├── 00d_software_reference_table.R
│       ├── 01_tximport_deseq2.R
│       ├── 02_pca_sample_qc.R
│       ├── 03_differential_expression.R
│       ├── 04_heatmaps.R
│       ├── 05_volcano_plots.R
│       ├── 06_functional_enrichment.R
│       ├── 07_reciprocal_hallmark_figure.R
│       ├── 08_leading_edge_analysis.R
│       ├── 09_reciprocal_leading_edge_heatmap.R
│       └── 10_gsea_enrichment_curves.R
│
├── software/
│   ├── r_sessionInfo_initial.txt
│   ├── rnaseq_environment.yml
│   ├── rnaseq_packages.txt
│   ├── rnaseq_r_environment.yml
│   └── rnaseq_r_packages.txt
│
├── results/
│   ├── deseq2/
│   ├── enrichment/
│   ├── gsea/
│   ├── heatmaps/
│   ├── multiqc/
│   ├── pca/
│   ├── source_data/
│   └── volcano/
│
├── figures/
│   ├── main/
│   └── supplementary/
│
├── tables/
│   ├── main/
│   └── supplementary/
│
└── logs/
    └── R/
```

Generated and/or large intermediate directories may be excluded from Git where appropriate. The analysis scripts and essential metadata required to regenerate these outputs are version controlled.

---

# Computational Workflow

## 1. Raw Data Acquisition and Quality Assessment

Raw sequencing data were obtained from the Sequence Read Archive.

The following script performs the raw-data acquisition/conversion and initial FastQC processing:

```bash
bash scripts/bash/01_download_convert_fastqc.sh
```

FastQC results were aggregated using MultiQC.

The resulting quality-control information was subsequently used to generate the manuscript raw-read QC summary.

### Raw-read characteristics

The six libraries contained approximately 31.1–47.0 million reads per sample.

Read lengths were 75–76 nucleotides, and GC content ranged from 48% to 51%.

FastQC reported passing results for major sequence-quality metrics, including:

- Basic Statistics
- Per Base Sequence Quality
- Per Tile Sequence Quality
- Per Sequence Quality Scores
- Per Sequence GC Content
- Per Base N Content
- Sequence Length Distribution
- Overrepresented Sequences
- Adapter Content

Per Base Sequence Content and Sequence Duplication Levels were flagged by FastQC across the libraries and were retained as documented QC characteristics rather than used alone as exclusion criteria.

Raw-read QC is summarized in **Figure 3**.

---

## 2. Reference Transcriptome and Annotation

GENCODE release 25 was used as the transcriptome/annotation reference.

Reference acquisition:

```bash
bash scripts/bash/04_download_gencode_v25.sh
```

Reference integrity and summary information are stored under:

```text
reference/gencode_v25/
```

The transcript-to-gene annotation generated from GENCODE v25 contained:

**198,093 transcript-to-gene mappings.**

Reference and software parameters are summarized in **Table 2**.

---

## 3. Salmon Index Construction

A Salmon index was constructed from the reference sequence resources using:

```bash
bash scripts/bash/05_build_salmon_index.sh
```

Index-building information is recorded in:

`reference/gencode_v25/salmon_index_build_summary.txt`

---

## 4. Transcript Quantification

Transcript abundance was estimated using Salmon.

Run:

```bash
bash scripts/bash/06_salmon_quantification.sh
```

All six samples were processed as single-read libraries.

Observed mapping rates were:

| Sample | Mapping rate (%) |
|---|---:|
| WT_1 | 93.60 |
| WT_2 | 93.47 |
| Y537S_1 | 93.21 |
| Y537S_2 | 94.13 |
| OTX015_1 | 92.80 |
| OTX015_2 | 93.49 |

Detailed Salmon quantification statistics are provided in **Table 3**, and the corresponding QC visualization is presented in **Figure 4**.

---

## 5. Study-Design and QC Figures

Study-design and workflow figures are generated using:

```bash
Rscript scripts/R/00_study_design_workflow.R
Rscript scripts/R/00b_fastqc_multiqc_figure.R
Rscript scripts/R/00c_salmon_qc_table_figure.R
Rscript scripts/R/00d_software_reference_table.R
```

These scripts generate:

- Figure 1 — Experimental design
- Figure 2 — RNA-seq computational workflow
- Figure 3 — Raw-read quality-control summary
- Figure 4 — Salmon quantification QC
- Table 1 — Sample metadata
- Table 2 — Software/reference parameters
- Table 3 — Salmon quantification statistics

---

## 6. Transcript-to-Gene Import and DESeq2 Processing

Salmon transcript-level estimates were imported into R and summarized at gene level using tximport.

Run:

```bash
Rscript scripts/R/01_tximport_deseq2.R
```

The analysis imported:

- 198,093 transcript-to-gene mappings
- 57,627 genes before filtering
- 16,503 genes after expression filtering
- 41,124 genes removed during filtering

DESeq2 was used for normalization and downstream differential-expression modeling.

Variance-stabilizing transformation (VST) was applied for sample-level exploratory analyses and visualization.

Major outputs include:

```text
results/deseq2/dds_DESeq2.rds
results/deseq2/vsd_DESeq2.rds
results/deseq2/tximport_object.rds
```

Source-data matrices include:

```text
results/source_data/DESeq2_normalized_counts.tsv
results/source_data/DESeq2_VST_matrix.tsv
results/source_data/tximport_gene_TPM.tsv
results/source_data/tximport_gene_counts_lengthScaledTPM.tsv
results/source_data/tximport_gene_effective_lengths.tsv
```

The preprocessing summary is reported in **Table 4**.

---

## 7. PCA and Sample-Level Quality Assessment

Run:

```bash
Rscript scripts/R/02_pca_sample_qc.R
```

Principal-component analysis was performed using variance-stabilized expression values.

Observed variance:

- PC1: 44.510%
- PC2: 31.332%
- PC3: 17.717%
- PC1 + PC2: 75.842%

Outputs include:

- **Figure 5A** — PCA
- **Figure 5B** — Sample-distance heatmap
- **Supplementary Figure S1** — PCA scree plot
- **Supplementary Figure S2** — Sample-correlation heatmap

---

## 8. Differential-Expression Analysis

Run:

```bash
Rscript scripts/R/03_differential_expression.R
```

The following contrasts were analyzed:

```text
Y537S_DMSO_vs_WT_DMSO
Y537S_OTX015_vs_WT_DMSO
Y537S_OTX015_vs_Y537S_DMSO
```

Statistical significance was defined using:

```text
Adjusted P value (FDR) < 0.05
Absolute log2 fold change >= 1
```

Fold-change shrinkage was applied using apeglm.

### Differential-expression summary

| Contrast | Upregulated | Downregulated | Total significant |
|---|---:|---:|---:|
| Y537S DMSO vs WT DMSO | 401 | 445 | 846 |
| Y537S OTX015 vs WT DMSO | 962 | 1,577 | 2,539 |
| Y537S OTX015 vs Y537S DMSO | 959 | 1,400 | 2,359 |

These results are summarized in:

- **Figure 6A**
- **Table 5**

Complete and significant gene-level results are stored under:

`results/deseq2/contrasts/`

---

## 9. Expression-Pattern and Hierarchical-Clustering Analysis

Run:

```bash
Rscript scripts/R/04_heatmaps.R
```

The principal heatmap contains 50 genes across six samples.

Analysis parameters:

```text
Transformation: DESeq2 VST
Row scaling: Z-score
Distance: Euclidean
Clustering: complete linkage
```

Outputs include:

- **Figure 7** — Top-50 variable-gene heatmap
- Contrast-specific supplementary heatmaps

---

## 10. Volcano Plots

Run:

```bash
Rscript scripts/R/05_volcano_plots.R
```

Volcano plots were generated for all three differential-expression contrasts using the same significance criteria as the differential-expression analysis.

Up to 15 significant genes were labeled per contrast according to the plotting workflow.

Outputs include:

- **Figure 8** — Combined volcano plots
- Individual supplementary volcano plots for all three contrasts

Source data are stored under:

`results/source_data/`

---

## 11. Functional Enrichment Analysis

Run:

```bash
Rscript scripts/R/06_functional_enrichment.R
```

Functional analyses included:

- Gene Ontology Biological Process (GO BP)
- Gene Ontology Cellular Component (GO CC)
- Gene Ontology Molecular Function (GO MF)
- KEGG pathway enrichment
- Hallmark gene-set enrichment analysis

A background of **14,494 Entrez-mapped genes** was available for enrichment analysis.

### Hallmark GSEA

Significant Hallmark enrichment was defined using:

```text
FDR < 0.05
```

The numbers of significant Hallmark pathways were:

| Contrast | Significant Hallmark pathways | Positive NES | Negative NES |
|---|---:|---:|---:|
| Y537S DMSO vs WT DMSO | 11 | 6 | 5 |
| Y537S OTX015 vs WT DMSO | 26 | 20 | 6 |
| Y537S OTX015 vs Y537S DMSO | 20 | 13 | 7 |

Results are summarized in:

- **Figure 9**
- **Table 6**

Detailed enrichment files are stored under:

```text
results/enrichment/
results/gsea/
```

---

## 12. Reciprocal Hallmark Pathway Analysis

Run:

```bash
Rscript scripts/R/07_reciprocal_hallmark_figure.R
```

This analysis identifies Hallmark pathways significantly enriched in both:

```text
Y537S DMSO vs WT DMSO
```

and

```text
Y537S OTX015 vs Y537S DMSO
```

but with enrichment in opposite directions.

Seven reciprocal Hallmark pathways were identified:

1. Estrogen Response Early
2. Estrogen Response Late
3. MYC Targets V2
4. MYC Targets V1
5. TNFA Signaling via NF-kB
6. P53 Pathway
7. Hypoxia

For example:

| Pathway | Y537S vs WT NES | OTX015 vs Y537S NES |
|---|---:|---:|
| Estrogen Response Early | 3.359 | -2.317 |
| Estrogen Response Late | 3.188 | -2.209 |
| MYC Targets V2 | 2.324 | -2.338 |
| MYC Targets V1 | 2.089 | -1.601 |
| TNFA Signaling via NF-kB | -1.513 | 1.577 |
| P53 Pathway | -1.509 | 2.057 |
| Hypoxia | -1.479 | 1.784 |

These reciprocal pathway relationships are shown in **Figure 10**.

---

## 13. Leading-Edge Analysis

Run:

```bash
Rscript scripts/R/08_leading_edge_analysis.R
```

Leading-edge genes contributing to the reciprocal Hallmark enrichment patterns were extracted and compared between contrasts.

The supplementary leading-edge results are reported in:

`tables/supplementary/Table_S1_leading_edge_summary.tsv`

Additional top-gene tables are:

```text
tables/supplementary/Table_S2_Y537S_DMSO_vs_WT_DMSO_top25_genes.tsv
tables/supplementary/Table_S3_Y537S_OTX015_vs_WT_DMSO_top25_genes.tsv
tables/supplementary/Table_S4_Y537S_OTX015_vs_Y537S_DMSO_top25_genes.tsv
```

---

## 14. Reciprocal Leading-Edge Heatmap

Run:

```bash
Rscript scripts/R/09_reciprocal_leading_edge_heatmap.R
```

The analysis selected:

- 27 genes
- 7 reciprocal Hallmark pathways

Representative genes include PDZK1, KLK11, GJA1, EGR3, IGSF1, AREG, ELOVL2, NR4A3, CCN2, CDKN2B, EGR1, SAT1, CXCR4, MCM5, MYC, and MCM2.

The resulting visualization is:

**Figure 11 — Reciprocal leading-edge heatmap**

Associated source data are stored in:

`results/source_data/Figure_11_selected_leading_edge_genes.tsv`

---

## 15. Representative GSEA Enrichment Profiles

Run:

```bash
Rscript scripts/R/10_gsea_enrichment_curves.R
```

Representative enrichment profiles were generated for three reciprocal biological programs:

### Estrogen Response Early

```text
Y537S vs WT:
NES = 3.359
FDR = 3.70 × 10^-41

OTX015 vs Y537S:
NES = -2.317
FDR = 4.05 × 10^-12
```

### MYC Targets V2

```text
Y537S vs WT:
NES = 2.324
FDR = 4.21 × 10^-6

OTX015 vs Y537S:
NES = -2.338
FDR = 6.36 × 10^-8
```

### P53 Pathway

```text
Y537S vs WT:
NES = -1.509
FDR = 0.0364

OTX015 vs Y537S:
NES = 2.057
FDR = 1.69 × 10^-7
```

These enrichment profiles are shown in **Figure 12**.

---

# Manuscript Figures

The workflow currently generates the following principal manuscript figures:

| Figure | Description |
|---|---|
| Figure 1 | Experimental design and principal RNA-seq comparisons |
| Figure 2 | Reproducible RNA-seq analysis workflow |
| Figure 3 | Raw-read quality-control summary |
| Figure 4 | Salmon quantification QC |
| Figure 5A | Principal-component analysis |
| Figure 5B | Sample-distance heatmap |
| Figure 6A | Differential-expression summary |
| Figure 7 | Top-50 variable-gene heatmap |
| Figure 8 | Combined volcano plots |
| Figure 9 | Functional enrichment analysis |
| Figure 10 | Reciprocal Hallmark pathway analysis |
| Figure 11 | Reciprocal leading-edge heatmap |
| Figure 12 | Representative GSEA enrichment curves |

Figures are generated in PDF and/or high-resolution TIFF formats under:

`figures/main/`

Generated figures are not necessarily version controlled because they can be regenerated from the corresponding scripts.

---

# Supplementary Figures

Current supplementary outputs include:

| Supplementary figure/output | Description |
|---|---|
| Figure S6 | PCA scree plot |
| Figure S7 | Sample-correlation heatmap |
| Contrast-specific heatmaps | Top-50 expression heatmaps |
| Contrast-specific MA plots | Differential-expression MA plots |
| Contrast-specific volcano plots | Individual volcano plots |
| GO BP plots | Upregulated and downregulated GO BP enrichment |
| KEGG plots | Upregulated and downregulated KEGG enrichment |
| Hallmark GSEA plots | Contrast-specific Hallmark enrichment |

Supplementary figures are stored under:

`figures/supplementary/`

---

# Main Tables

| Table | Description |
|---|---|
| Table 1 | Sample metadata and experimental groups |
| Table 2 | Software, reference resources, and analysis parameters |
| Table 3 | Salmon quantification statistics |
| Table 4 | tximport and DESeq2 preprocessing summary |
| Table 5 | Differential-expression summary |
| Table 6 | Functional-enrichment summary |

Main tables are stored under:

`tables/main/`

---

# Supplementary Tables

| Table | File |
|---|---|
| Table S1 | `Table_S1_leading_edge_summary.tsv` |
| Table S2 | `Table_S2_Y537S_DMSO_vs_WT_DMSO_top25_genes.tsv` |
| Table S3 | `Table_S3_Y537S_OTX015_vs_WT_DMSO_top25_genes.tsv` |
| Table S4 | `Table_S4_Y537S_OTX015_vs_Y537S_DMSO_top25_genes.tsv` |

Supplementary tables are stored under:

`tables/supplementary/`

---

# Reproducibility

Software environments are documented under:

`software/`

The repository contains environment specifications and package records for both the command-line RNA-seq workflow and R/Bioconductor analyses.

Important files include:

```text
software/rnaseq_environment.yml
software/rnaseq_packages.txt
software/rnaseq_r_environment.yml
software/rnaseq_r_packages.txt
software/r_sessionInfo_initial.txt
```

Individual workflows also preserve session information where generated.

---

# Recommended Execution Order

After configuring the required environments, the analysis should be executed approximately in the following order:

```bash
# Raw data and QC
bash scripts/bash/01_download_convert_fastqc.sh

# Reference preparation
bash scripts/bash/04_download_gencode_v25.sh
bash scripts/bash/05_build_salmon_index.sh

# Transcript quantification
bash scripts/bash/06_salmon_quantification.sh

# Manuscript design/QC outputs
Rscript scripts/R/00_study_design_workflow.R
Rscript scripts/R/00b_fastqc_multiqc_figure.R
Rscript scripts/R/00c_salmon_qc_table_figure.R
Rscript scripts/R/00d_software_reference_table.R

# Gene-level processing
Rscript scripts/R/01_tximport_deseq2.R

# Sample-level analysis
Rscript scripts/R/02_pca_sample_qc.R

# Differential expression
Rscript scripts/R/03_differential_expression.R

# Heatmaps
Rscript scripts/R/04_heatmaps.R

# Volcano plots
Rscript scripts/R/05_volcano_plots.R

# Functional enrichment and GSEA
Rscript scripts/R/06_functional_enrichment.R

# Reciprocal Hallmark analysis
Rscript scripts/R/07_reciprocal_hallmark_figure.R

# Leading-edge analysis
Rscript scripts/R/08_leading_edge_analysis.R

# Reciprocal leading-edge heatmap
Rscript scripts/R/09_reciprocal_leading_edge_heatmap.R

# Representative GSEA curves
Rscript scripts/R/10_gsea_enrichment_curves.R
```

---

# Key Analysis Summary

The completed workflow demonstrates that the ESR1 Y537S state is associated with extensive transcriptional remodeling and that OTX015 treatment produces additional broad transcriptional changes.

At the pathway level, reciprocal GSEA identified seven Hallmark programs whose enrichment direction differed between the Y537S-versus-WT and OTX015-treated-Y537S-versus-untreated-Y537S comparisons.

Among the strongest reciprocal relationships were estrogen-response and MYC-target programs, which were positively enriched in Y537S cells relative to WT and negatively enriched following OTX015 treatment. Conversely, the P53 pathway, TNFA signaling via NF-kB, and hypoxia-related programs showed reciprocal enrichment in the opposite direction.

These pathway-level observations were further examined through leading-edge analysis and representative GSEA enrichment profiles.

---

# Version Control

Analysis scripts, sample metadata, software-environment records, reference checksums/summaries, and manuscript tables are maintained under Git version control.

Large raw sequencing files, generated indexes, intermediate analysis objects, and regenerable figure files may be excluded from version control to avoid unnecessary repository size.

The Git history therefore provides a record of the computational development of the analysis while the scripts permit regeneration of the derived outputs.

---

# Data Availability

The RNA-seq data analyzed in this workflow are publicly available through GEO/SRA under accession **GSE206185** and the corresponding SRA run accessions listed above.

---

# Citation

If this workflow is used in a publication, the corresponding GEO/SRA dataset, software tools, reference annotation, and relevant computational methods should be cited according to the requirements of the final manuscript and target journal.
