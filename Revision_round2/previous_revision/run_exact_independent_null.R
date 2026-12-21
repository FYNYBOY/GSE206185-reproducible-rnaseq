#!/usr/bin/env Rscript
# Same DESeq2/apeglm DEG rule as the archived independent reproduction.
# Run in its archived R/Bioconductor environment; this script is not yet executed.
# Usage: Rscript run_exact_independent_null.R <unpacked-v1.1.0> <output_dir> [iterations=1000]
suppressPackageStartupMessages({library(DESeq2); library(apeglm)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2)
base <- file.path(args[1],"validation_2026","independent_reproduction","results")
out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
B <- if(length(args)==3) as.integer(args[3]) else 1000L
stopifnot(is.finite(B), B>=1)
dds0 <- readRDS(file.path(base,"analysis","dds.rds"))
rev <- read.csv(file.path(base,"reversal","all_genes_reversal_analysis_annotated.csv"))
rev <- rev[match(rownames(dds0),rev$gene_id),]
stopifnot(identical(as.character(rev$gene_id),rownames(dds0)))
sf <- sizeFactors(dds0); disp <- dispersions(dds0)
wtmu <- 2^mcols(dds0)$Intercept
mt <- rev$mutation_log2FoldChange
tr <- rev$treatment_log2FoldChange
stopifnot(all(is.finite(mt)),all(is.finite(tr)),all(is.finite(disp)),all(disp>0),all(is.finite(wtmu)),all(wtmu>0))
cond <- factor(as.character(dds0$condition),levels=c("WT_DMSO","Y537S_DMSO","Y537S_OTX015"))
metadata <- data.frame(condition=cond,row.names=colnames(dds0))
# Same quantile definition as pandas qcut; unique cuts handle any tied boundaries.
bin <- function(x,n) cut(x,unique(quantile(x,probs=seq(0,1,length.out=n+1),type=7)), include.lowest=TRUE,labels=FALSE)
strata <- split(seq_along(mt),interaction(bin(wtmu,10),bin(disp,5),drop=TRUE))
fit_calls <- function(dds) {
 dds <- DESeq(dds,test="Wald",fitType="parametric",quiet=TRUE)
 mname <- "condition_Y537S_DMSO_vs_WT_DMSO"
 mr <- results(dds,name=mname,alpha=.05)
 ms <- suppressMessages(lfcShrink(dds,coef=mname,type="apeglm"))
 dt <- dds; dt$condition <- relevel(dt$condition,ref="Y537S_DMSO")
 dt <- DESeq(dt,test="Wald",fitType="parametric",quiet=TRUE)
 tname <- "condition_Y537S_OTX015_vs_Y537S_DMSO"
 rr <- results(dt,name=tname,alpha=.05)
 rs <- suppressMessages(lfcShrink(dt,coef=tname,type="apeglm"))
 mcall <- !is.na(mr$padj)&mr$padj<.05&abs(ms$log2FoldChange)>=1
 tcall <- !is.na(rr$padj)&rr$padj<.05&abs(rs$log2FoldChange)>=1
 opp <- mcall&tcall&ms$log2FoldChange*rs$log2FoldChange<0
 m <- mcols(dds)[[mname]]; residual <- mcols(dds)[["condition_Y537S_OTX015_vs_WT_DMSO"]]
 t <- residual-m
 c(mutation=sum(mcall,na.rm=TRUE),treatment=sum(tcall,na.rm=TRUE),opposite=sum(opp,na.rm=TRUE),closer=sum(opp&m*t<0&abs(residual)<abs(m),na.rm=TRUE))
}
# Baseline rerun using the same fitting function, rather than assume numerical identity.
obs <- fit_calls(dds0)
write.csv(as.data.frame(t(obs)),file.path(out,"observed.csv"),row.names=FALSE)
file <- file.path(out,"independent_effects_simulations.csv")
done <- if(file.exists(file)) read.csv(file)$simulation else integer()
for(i in seq_len(B)){
 if(i %in% done) next
 set.seed(20261215L+i)
 shuffled <- tr
 for(g in strata) shuffled[g] <- tr[g[sample.int(length(g))]]
 normalized_mu <- cbind(wtmu,wtmu*2^mt,wtmu*2^(mt+shuffled))
 mu <- sweep(normalized_mu[,as.integer(cond),drop=FALSE],2,sf,'*')
 y <- matrix(rnbinom(length(mu),mu=as.vector(mu),size=rep(1/disp,ncol(mu))),nrow=nrow(mu),dimnames=dimnames(dds0))
 dds <- DESeqDataSetFromMatrix(y,metadata,~condition);sizeFactors(dds) <- sf
 ans <- fit_calls(dds)
 record <- data.frame(simulation=i,as.data.frame(t(ans)))
 write.table(record,file,append=file.exists(file),col.names=!file.exists(file),row.names=FALSE,sep=",",quote=FALSE)
 cat(i,unlist(ans),"\n");flush.console()
}
results <- read.csv(file);results <- results[results$simulation<=B,]
stopifnot(nrow(results)==B, !anyDuplicated(results$simulation))
metrics <- c("opposite","closer")
summary <- do.call(rbind,lapply(metrics,function(metric) {
 x <- results[[metric]];o <- obs[[metric]]
 data.frame(metric=metric,observed=o,mean=mean(x),SD=sd(x),q025=quantile(x,.025),q975=quantile(x,.975),max=max(x),empirical_P=(1+sum(x>=o))/(1+length(x)))
}))
write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
