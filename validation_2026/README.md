# Post-review RNA-seq validation and benchmark deposit (2026)

**This directory is additive and separate from the original publication pipeline.** The existing `scripts/`, `tables/`, `software/`, `reference/`, original root `README.md`, and other study files are deliberately unchanged. Nothing in this folder replaces the originally reported GSE206185 results.

**Status at initial folder creation:** this is a *repository-ready scaffold*, not yet the final deposited data. The machine-readable results must be copied from the **actual Ubuntu/WSL2 analysis workspaces** before this can be cited as containing the new validation data. No numeric CSV results have been fabricated or embedded in the scaffold.

## Inputs and original analysis provenance

- Original case study: GEO **GSE206185**, six single-end libraries, two replicates per WT+DMSO, ESR1 Y537S+DMSO, and ESR1 Y537S+OTX015 group.
- Independent analysis directory: `~/rnaseq_methods/GSE206185_Snakemake_Independent_Reproduction/` (not the original publication repository).
- External test dataset: GEO **GSE188706**, nine paired-end MCF-7 libraries, three replicates per Vehicle / G1 100 nM / G1 1 µM group.
- New validation analysis directory: `~/rnaseq_methods/GSE206185_External_Validation_Benchmark/`.

The original case-study results and independent reproduction have numerical differences (16,503 vs 16,507 filtered genes; 846 vs 848 mutation DEGs; 2,359 vs 2,386 treatment DEGs). Treat them as **separate analyses**, and do not silently overwrite primary figures, tables, or scripts. External GSE188706 data test computational transfer to another design, not biological validation of ESR1/OTX015 reversal.

## How to collect actual files (Python standard library, no packages needed)

Place this complete **`validation_2026/` directory** into a *new local clone* of `FYNYBOY/GSE206185-reproducible-rnaseq`; then, in Ubuntu:

```bash
cd ~/rnaseq_methods/GSE206185-repository-deposit
python3 validation_2026/scripts/collect_results.py --dry-run
# Review all missing-file messages; after resolving them:
python3 validation_2026/scripts/collect_results.py
python3 validation_2026/scripts/verify_checksums.py
```

The collector refuses to overwrite existing destination folders. It uses only reads from the two source workspaces, copies allowed scripts, output tables, and selected serialized objects into `new_validation/` and `independent_reproduction/`, and emits `FILES_SHA256.tsv` for reproducibility. Large FASTQ reads and full genome/index files are excluded. An absence of required source files stops the collector *before any files are copied*. Review copied files for confidentiality, unpublished metadata, permissions and licensing before publishing.

If your clone is in another directory, use its actual path. The collector's source workspaces can be specified explicitly using `--benchmark-root` and `--independent-root`.

## Output layout (populated only after local collection)

- `new_validation/benchmark/` — independent GSE188706 edgeR/CAMERA comparisons, GSE206185 fgsea/CAMERA sensitivity, reciprocal thresholds, fitted null simulations, effect-size outputs, and associated saved scripts.
- `new_validation/results/` — available GSE188706 assay and pathway inputs, including the Hallmark gene-set object.
- `independent_reproduction/` — selected independent GSE206185 scripts and analysis outputs, *not* the published baseline artifacts.
- `FILES_SHA256.tsv` — source file sizes and SHA256 checksums generated during collection.
- `scripts/recompute_GSE206185_CAMERA.R` — re-runs the original-dataset CAMERA correlation-sensitivity checks once required objects are collected.
- `scripts/verify_checksums.py` — verifies the deposited files against their manifest.

**Important:** Some exploratory analyses were executed in interactive R here-documents instead of persisted standalone scripts. The collector preserves the scripts physically present in the working directory; it cannot reconstruct missing scripts retroactively. The added CAMERA script covers the documented independent CAMERA check only, not all benchmarking workflows. A deposit must disclose those limitations and add scripts for any analyses promised as fully reproducible.

## Summary of benchmark findings (for navigation, not a substitute for deposited data)

| Analysis | Observed result and constraint |
|---|---|
| Independent GSE206185 reproduction | 329 opposite-sign genes, 305 with smaller residual-to-WT effect; based on a six-library case study. |
| Nine threshold combinations | Baseline 305 closer-to-WT candidates; 212 with FDR < 0.01, absolute shrunken LFC >= 1. Threshold nesting is not independent biological validation. |
| Fitted no-treatment-effect simulations | 110 replicates; null means of 10.69 opposite-direction and 10.57 closer-to-WT; observed 329 and 305; empirical count-tail *P* = (0+1)/(110+1) = 0.009009. This does not establish specificity of the reciprocal rule or better prediction than existing methods. |
| GSE188706 high-dose DESeq2 vs edgeR | Pearson LFC r = 0.928–0.942 in two higher-dose contrasts; differing normalization and modeling choices. |
| GSE188706 fgsea vs CAMERA | Jaccard indices 0.765–0.788 in two higher-dose contrasts with CAMERA fixed correlation 0.01. |
| GSE206185 reciprocal Hallmark fgsea vs CAMERA | 7 fgsea pathways; CAMERA reciprocal count 4/2/1/0 at fixed rho .01/.03/.05/.10, and **0** with data-estimated inter-gene correlation. No robust cross-method confirmation of pathway significance. |

### Methodological qualifications

- The experiments lack a WT+OTX015 group, so no mutation-by-treatment interaction can be inferred.
- A nonsignificant treated-mutant-vs-WT contrast does **not** prove equivalence or biological normalization.
- Comparisons of distinct enrichment methods are not ground-truth assessments of pathway sensitivity/specificity.
- Simulations compare against a fitted *no-treatment-effect* null; they do not provide a biologically informed negative-control test of reciprocal classification accuracy.
- Pathway set-size agreement is not proof that two Hallmark definitions have identical membership.
- No head-to-head runtime or resource comparison with fully featured workflows was performed.

## CAMERA re-computation

After successfully collecting files, from the **`validation_2026/` directory** run:

```bash
Rscript scripts/recompute_GSE206185_CAMERA.R
```

The script writes new files inside `validation_2026/recomputed_camera/` and does not modify copied primary results.

## GitHub publishing safely

Stage **only this directory**, check that no original files are included, then push using your own configured GitHub credentials:

```bash
git status --short
git add -- validation_2026/
git diff --cached --name-only
git commit -m "Add independent post-review RNA-seq benchmark evidence"
git push
```

Before commit, every staged path must start with `validation_2026/`. If anything else is staged, **stop** and review it. The initial repository's contents are not amended by these collection scripts. If a file is larger than GitHub's push limits, deposit it in an appropriate scientific archive and cite its actual location, rather than omitting it silently.

## Citing this supplement

When the completed folder is published, add the **actual public repository path, commit hash, and release/DOI (if created)** to the manuscript Data and Code Availability statement. Do **not** claim a public deposit from this scaffold alone.
