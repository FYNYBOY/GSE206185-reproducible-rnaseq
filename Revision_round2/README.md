# IJMS-4770629: Round-2 computational materials

This directory contains additional computational materials supporting the second-round revision of the manuscript **An Auditable Bulk RNA-Seq Analysis Case Study with External-Dataset Portability Testing and Cross-Method Benchmarking** (manuscript ID: ijms-4770629).

The materials are intended for distribution through the [GSE206185-reproducible-rnaseq GitHub repository](https://github.com/FYNYBOY/GSE206185-reproducible-rnaseq) in the `revision_round2/` directory and as supplementary computational material accompanying the manuscript. The original primary-analysis files and previously archived independent-reproduction results are preserved. The existing Zenodo v1.1.0 record remains the archival source for the earlier analyses; the round-2 materials are provided through GitHub and are not part of a new Zenodo version.

These additional checks use existing publicly available RNA-seq data and archived analytical outputs. They do not constitute new RNA sequencing, independent biological validation, or an exact full primary-run reproduction.

## Inputs and reproducibility

- **Zenodo v1.1.0:** [DOI: 10.5281/zenodo.23445814](https://doi.org/10.5281/zenodo.23445814). The archived ZIP file has a size of 44,371,656 bytes and a verified MD5 checksum of `096108f957921170b16cae3b003250d6`. It contains the versioned-Ensembl-ID reversal table for 16,507 genes and three primary top-25 DEG tables, but not the full matching primary contrast files or primary GO/KEGG term-level tables.
- **Original 2022 processed expression data:** [GEO GSE206185](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206185). The original supplementary expression workbook is included as an unaltered input. It contains sample-level processed expression values, not the full published edgeR differential-expression statistics or adjusted P values.
- **Original primary Figures 6 and 7:** Historical figure exports are retained in `original_figures/`. Figure 6 corresponds to the primary differential-expression results (16,503 tested genes). Figure 7A/B are retained from the original upregulated-mutation-gene enrichment panels; the original Figure 7C used an inconsistent contrast and is excluded from the revised figure. These historical exports do not substitute for the complete primary source tables.
- **Previous supplementary analyses:** `previous_revision/` preserves the earlier computational scripts, independent-reproduction count/VST data, figures, simulation results, and the unexecuted exact-null R script. Its own README documents the procedures and limitations. The reproduced volcano plots in this directory are distinct from the primary-run Figure 6 in the revised manuscript.

The archived inputs required by the round-2 Python checks are included in `archived_inputs/` so that downloading the complete Zenodo archive is optional for those checks. The archived R scripts are included for provenance; this directory is not a complete standalone R workflow.

## Completed round-2 analyses

From the `revision_round2/` directory, install the required Python packages:

```bash
python -m pip install pandas numpy scipy matplotlib Pillow openpyxl
```

Run the analysis using the included archived input files:

```bash
python scripts/round2_checks.py --archive archived_inputs --original-2022 original_figures/GSE206185_Processed_RNA_Seq_data_for_Udden_et_al_2022.xlsx
```

Alternatively, `--archive` can point to the unpacked Zenodo v1.1.0 archive.

The script generates:

- Matched gene-level comparisons of the top 25 primary DEGs per contrast (75 contrast-specific comparisons in total), including Figure S8 and the accompanying source tables.
- Descriptive sensitivity analyses using each WT replicate separately as a reference.
- Quantitative comparisons of the original 2022 deposited expression values with the independently reproduced gene-level results.
- The restored historical GO and KEGG panels (Figure 7A/B).

The outputs are provided in `results/`, including summary CSV tables, compressed gene-level tables, and figures. The WT single-reference analyses are descriptive and do not perform a significance test against one WT replicate. The original-2022 comparisons quantify differences on the deposited expression scale and do not represent the original edgeR log2 fold changes or FDRs.

## Primary versus reproduction reconciliation

The primary-to-reproduction comparison is limited by the absence of the full matching primary-run files in the available archives. The reconciliation script has been syntax-checked but has not been executed against the missing primary inputs.

Once the original primary contrast tables are available, run:

```bash
python primary_audit/reconcile_primary_reproduction.py --primary-contrast-dir /path/to/original/results/deseq2/contrasts --archive archived_inputs --out primary_reconciliation
```

The primary analysis retained 16,503 genes; the independent reproduction retained 16,507. The respective DEG counts are 846 versus 848 for Y537S versus WT, 2,359 versus 2,386 for OTX015-treated versus untreated Y537S, and 2,539 versus 2,549 for OTX015-treated Y537S versus WT. A net difference of four retained genes does not establish that only four gene identifiers differ. A complete reconciliation would require the original primary quantification, tximport, count, model and contrast outputs, together with the reference and software metadata.

## Functional-enrichment script correction

`R_patch/06_functional_enrichment.R` is a proposed replacement for the archived functional-enrichment R script. It uses the upregulated mutation-gene list for the term-level GO and KEGG panels, explicitly selects the mutation contrast for a separate Hallmark visualization, and exports source tables.

The proposed correction has not been runtime-tested with the original primary inputs because the required R/Bioconductor environment and complete primary results were unavailable. Exact regeneration of the historical figures requires execution in the appropriate archived environment, recovery of the corresponding primary enrichment tables, and verification of term identifiers, counts, gene ratios, adjusted P values and Table 5. KEGG and MSigDB mappings and versions should be documented when regenerating enrichment results.

## Versioning and file integrity

The round-2 computational materials are maintained in GitHub within `revision_round2/`. The existing Zenodo v1.1.0 archive (DOI: [10.5281/zenodo.23445814](https://doi.org/10.5281/zenodo.23445814)) is retained unchanged and provides the archival reference for the earlier analyses.

Use the GitHub commit history to identify the exact revision of the round-2 materials and the Zenodo DOI to identify the earlier archived analysis. The two sources should be cited separately rather than implying that the existing Zenodo record contains the round-2 files.

From the `revision_round2/` directory, the supplied SHA-256 manifest can be checked using:

```bash
sha256sum -c SHA256SUMS
```

This manifest documents the supplied files before local analysis or regeneration. The original results, historical exports and previously archived code are retained; the additional checks do not overwrite the original primary analysis or establish exact genome-wide equivalence between the two computational runs.
