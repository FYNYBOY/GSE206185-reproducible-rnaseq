# Reviewer-requested analyses from Zenodo v1.1.0

Source: Nasir FY, Obaid M, Udden SMN. GSE206185 Reproducible RNA-seq Workflow, v1.1.0, https://zenodo.org/records/23445814 (DOI 10.5281/zenodo.23445814). Downloaded archive: GSE206185_reproducible_rnaseq_v1.1.0.zip; MD5 096108f957921170b16cae3b003250d6. The archive's SHA-256 manifest was verified against all 151 entries. Original v1.0.0 (https://zenodo.org/records/21901166) is mostly code and summary tables; its ZIP MD5 is 328100c182b8eb4960315d2586dce0bf.

## Completed
- Reconstructed VST for 16,507 genes using the archived **independent reproduction** fitted DESeq2 object (its count matrix, size factors and parametric dispersion trend), following the DESeq2 parametric VST formula. Verified normalization by comparing row means to stored baseMean values. This is not the original primary 16,503-gene VST.
- Euclidean, Manhattan, and 1−Pearson complete-linkage dendrograms; all three give the same topology, with WT_1 separated and WT_2 clustering with mutant samples. PCA coordinates and Cook's summary from the reproduced fitted object.
- Matched independent-label expectation: 60.769 vs 329 observed. Unstratified and abundance/dispersion-stratified label permutations, 10,000 each. These are conditional label-exchangeability nulls; neither models shared-sample dependence.
- Approximate coupled negative-binomial simulation (1,000 iterations). All 6 libraries generated jointly under nonzero plug-in mutation and randomized treatment effects within fitted WT-mean/dispersion strata. Fixed dispersions, approximate count-ratio Wald tests, BH and unshrunken effect threshold. Compared observed 340 calls under the same approximate method to simulated mean 106.958. This is NOT a DESeq2/apeglm refit; no comparison of approximate null to original 329. It does not preserve cross-gene correlation, and uses fitted plug-in estimates.
- Colored Figure 6 reconstructed from independent-reproduction archived gene table, with labels contained in plot ranges; primary counts remain distinct. Additional supplementary figures S6 and S7.
- Original archived Table_3 confirms compatible-fragment ratio 1 in all six samples.

## Reproduce completed checks
Install Python packages rdata, numpy, pandas, scipy, matplotlib, and unpack the v1.1.0 Zenodo archive locally. From this package's folder:

    python analyze.py --archive /path/to/unpacked_v1.1.0 --out results
    python volcano.py --archive /path/to/unpacked_v1.1.0 --out results
    python nullfig.py --out results

See results/analysis_summary.json for exact output and the CSVs and plots for data. Counts and VST are derived directly from the archived object, not new sequencing or primary-run source files. rdata reads the relevant stored R S4 slots using its parser; no R evaluation occurs. The script uses the DESeq2 parametric formula as documented in https://github.com/thelovelab/DESeq2/blob/devel/R/vst.R.

## Still pending before final submission
The exact same-pipeline independent-nonzero-effect simulation (DESeq2 Wald + apeglm refit) was not executable here because R/Bioconductor was unavailable. An **unexecuted** R script is included. Run it in the archived independent reproduction's R/Bioconductor environment; it re-estimates dispersions, refits both contrasts, performs apeglm shrinkage and checks the observed baseline under the same pipeline. It resumes completed simulations and writes exact simulation results. Start with a small pilot and then increase to at least 1000:

    Rscript run_exact_independent_null.R /path/to/unpacked_v1.1.0 pilot 10
    Rscript run_exact_independent_null.R /path/to/unpacked_v1.1.0 exact_null_results 1000

Review warnings, convergence, observed counts and marginal simulated counts. If the method differs materially from the archived analysis, investigate before reporting. This script's correctness has not been tested in R and its output must not be claimed in the manuscript prior to execution.

The primary GSE206185 full VST and DESeq2 contrast files, primary GO/KEGG term-level tables, primary Salmon meta_info.json files and original article gene-level output were not in the v1.0.0 or v1.1.0 archives. The v1.1.0 Salmon JSON files belong to **external GSE188706**, not primary GSE206185. Retrieve these from the original WSL results for gene-by-gene primary/reproduction reconciliation and exact primary figures. The residual contrast's key values were available in all_genes_reversal_analysis_annotated.csv (the third standalone contrast CSV was absent). Confirm the source/data availability statement and deposit the additional material with an updated verified DOI before submitting.
