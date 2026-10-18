#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(tximport);library(DESeq2);library(apeglm);library(rtracklayer);library(yaml)})
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==2)
cfg <- yaml::read_yaml(a[1]); out <- a[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- read.csv(cfg$samples,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(!anyDuplicated(samples$sample_id),!anyDuplicated(samples$sra_run))
stopifnot(identical(gsub(' ', '', cfg$analysis$design), '~condition'))
samples$condition <- relevel(factor(samples$condition),ref=cfg$analysis$reference_level)
rownames(samples) <- samples$sample_id
quant <- file.path('results','salmon',samples$sra_run,'quant.sf');names(quant)<-samples$sample_id
stopifnot(all(file.exists(quant)))
gtf <- rtracklayer::import(cfg$reference$gtf)
features <- as.data.frame(gtf[gtf$type=='transcript'])
stopifnot(all(c('transcript_id','gene_id') %in% colnames(features)))
tx2gene <- unique(features[,c('transcript_id','gene_id')]); tx2gene <- tx2gene[!is.na(tx2gene$transcript_id)&!is.na(tx2gene$gene_id),]
# Salmon quant.sf may contain pipe-delimited GENCODE headers.
txi <- tximport(quant,type='salmon',tx2gene=tx2gene,ignoreAfterBar=TRUE,countsFromAbundance='lengthScaledTPM')
dds <- DESeqDataSetFromTximport(txi,colData=samples,design=as.formula(cfg$analysis$design))
keep <- rowSums(counts(dds)>=as.integer(cfg$analysis$min_count))>=as.integer(cfg$analysis$min_samples)
dds <- dds[keep,]; dds <- DESeq(dds,test='Wald',fitType='parametric')
saveRDS(dds,file.path(out,'dds.rds'))
write.csv(data.frame(sample_id=samples$sample_id,condition=as.character(samples$condition)),file.path(out,'sample_manifest.csv'),row.names=FALSE)
for (pair in cfg$analysis$contrasts) {
  numerator<-pair[[1]]; denominator<-pair[[2]]
  # Relevel + refit to make the desired coefficient explicit for apeglm.
  d<-dds;d$condition<-relevel(d$condition,ref=denominator);d<-DESeq(d,test='Wald',fitType='parametric')
  coefname<-paste0('condition_',numerator,'_vs_',denominator)
  stopifnot(coefname %in% resultsNames(d))
  raw<-results(d,name=coefname,alpha=cfg$analysis$fdr)
  shr<-lfcShrink(d,coef=coefname,type='apeglm')
  tab<-as.data.frame(shr)
  tab$gene_id<-rownames(tab)
  tab$wald_stat<-raw[rownames(tab),'stat']
  tab$wald_pvalue<-raw[rownames(tab),'pvalue']
  tab$wald_padj<-raw[rownames(tab),'padj']
  # Wald-test significance and shrunken effect-size filter are separate criteria.
  tab$wald_significant <- !is.na(raw[rownames(tab), "padj"]) &
    raw[rownames(tab), "padj"] < cfg$analysis$fdr
  tab$passes_shrunken_lfc <- !is.na(tab$log2FoldChange) &
    abs(tab$log2FoldChange) >= cfg$analysis$lfc_threshold
  tab$significant <- tab$wald_significant & tab$passes_shrunken_lfc
  write.csv(tab,file.path(out,paste0(numerator,'_vs_',denominator,'.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
