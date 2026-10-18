#!/usr/bin/env Rscript
# Independently recompute CAMERA sensitivity from deposited GSE206185 input objects.
# This reproduces CAMERA calculations; it does not regenerate all other benchmark metrics.
# Requires: DESeq2, edgeR, limma, base R. Run in deposit root:
#   Rscript reproduction_scripts/recompute_GSE206185_CAMERA.R
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(limma)})
root <- normalizePath(getwd(), winslash='/')
source_root <- file.path(root, 'independent_reproduction')
benchmark_root <- file.path(root, 'new_validation')
dds_file <- file.path(source_root, 'results/analysis/dds.rds')
ann_file <- file.path(source_root, 'results/reversal/all_genes_reversal_analysis_annotated.csv')
sets_file <- file.path(benchmark_root, 'results/pathways/GSE188706_Hallmark_gene_sets.rds')
fg_file <- file.path(source_root, 'results/enrichment/hallmark_fgsea_comparison_validation.csv')
for (f in c(dds_file, ann_file, sets_file, fg_file)) stopifnot(file.exists(f))
dds <- readRDS(dds_file)
ann <- read.csv(ann_file)
sets <- readRDS(sets_file)
fg <- read.csv(fg_file)
protein <- unique(ann$gene_id[!is.na(ann$gene_type) & ann$gene_type == 'protein_coding'])
counts_matrix <- counts(dds)[rownames(dds) %in% protein, , drop=FALSE]
stopifnot(nrow(counts_matrix)==13633, ncol(counts_matrix)==6)
condition <- factor(as.character(dds$condition), levels=c('WT_DMSO','Y537S_DMSO','Y537S_OTX015'))
stopifnot(!anyNA(condition))
design <- model.matrix(~0+condition)
colnames(design) <- levels(condition)
y <- DGEList(counts=counts_matrix)
y <- calcNormFactors(y, method='TMM')
v <- voom(y, design, plot=FALSE)
ids <- sub('\\.[0-9]+$', '', rownames(v$E))
stopifnot(!anyDuplicated(ids))
index <- lapply(sets, function(g) unique(na.omit(match(g, ids))))
stopifnot(length(index)==50)
original <- read.csv(file.path(source_root, 'results/enrichment/hallmark_fgsea_mutation.csv'))
stopifnot(all(original$pathway %in% names(index)))
stopifnot(all(lengths(index[original$pathway])==original$size))
contrasts <- makeContrasts(mutation=Y537S_DMSO-WT_DMSO,
                           treatment=Y537S_OTX015-Y537S_DMSO, levels=design)
rhos <- c(0.01,0.03,0.05,0.10,NA_real_)
rows <- list()
for (rho in rhos) {
  mut <- camera(v,index,design, contrast=contrasts[, 'mutation'], inter.gene.cor=rho)
  trt <- camera(v,index,design, contrast=contrasts[, 'treatment'], inter.gene.cor=rho)
  common <- intersect(rownames(mut), rownames(trt))
  for (p in common) {
    rows[[length(rows)+1]] <- data.frame(
      correlation_assumption=ifelse(is.na(rho),'data_estimated',as.character(rho)),
      pathway=p,
      mutation_FDR=mut[p,'FDR'], treatment_FDR=trt[p,'FDR'],
      mutation_direction=mut[p,'Direction'], treatment_direction=trt[p,'Direction'],
      estimated_mutation_correlation=if ('Correlation' %in% names(mut)) mut[p,'Correlation'] else NA_real_,
      estimated_treatment_correlation=if ('Correlation' %in% names(trt)) trt[p,'Correlation'] else NA_real_,
      reciprocal=mut[p,'FDR'] < .05 && trt[p,'FDR'] < .05 && mut[p,'Direction'] != trt[p,'Direction']
    )
  }
}
x <- do.call(rbind,rows)
folder <- file.path(root,'recomputed_camera')
dir.create(folder,showWarnings=FALSE)
write.csv(x,file.path(folder,'CAMERA_correlation_sensitivity_recomputed.csv'),row.names=FALSE)
for (rho in unique(x$correlation_assumption)) {
  z <- x[x$correlation_assumption==rho,]
  cat('Correlation assumption:',rho, '| reciprocal pathways:',sum(z$reciprocal),'\n')
}
writeLines(capture.output(sessionInfo()),file.path(folder,'R_sessionInfo_CAMERA.txt'))
# Compare number of candidate reciprocal pathways to deposited primary results.
fg_names <- fg$pathway[!is.na(fg$opposite_significant) & fg$opposite_significant]
cat('Primary fgsea reciprocal pathways:',length(fg_names),'\n')
cat('Recomputed CAMERA complete. Sources unchanged.\n')
