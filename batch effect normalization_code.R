#DEseq and figure 1 for Lieberman et al, PLoS Biology 2020
#naliebe@uw.edu

setwd("C:")
library(tidyverse)
library(forestmangr)
library(DESeq2)
library(pheatmap)
library(ggrepel)
library(viridis)


metadata_file <- file.choose()
metadata <- read_csv(metadata_file)
metadata <- column_to_rownames(metadata, "alt_name") 
all_names <- rownames(metadata)

counts_file <- file.choose() 
counts <- read_csv(counts_file)
counts <- round_df(counts, digits = 0, rf = "round")
counts <- column_to_rownames(counts, "gene") 
colnames(counts) <- all_names

#normalization
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metadata, design= ~ seq_run + covid_status) #last is for DEG, earlier are as counfounders (conf1 + conf2 + forDEG)
keep <- (rowSums(counts(dds)) >= 484) #pre-filter to remove any genes without avg 1 count per sample 
dds <- dds[keep,]
dds <- DESeq(dds, parallel=FALSE, quiet = FALSE) #BiocParallelParam not available on windows, changed parallel = FALSE
res <- results(dds)
sum(res$pvalue <0.05, na.rm = TRUE)
sum(res$padj <0.1, na.rm = TRUE)
resSig <- res[which(res$padj < 0.1 ), ]  
resSig <- as.data.frame(resSig)
resSig <- rownames_to_column(resSig)
resSig <- dplyr::arrange(resSig, padj)
norm_counts <- as.data.frame(counts(dds, normalized = TRUE)) 
sig_genes <- resSig$rowname
norm_sig <- norm_counts[sig_genes,]

#csv output
write.csv(results(dds), "C:")
write.csv(resSig, "C:")
write.csv(as.data.frame(counts(dds, normalized = TRUE)), "C:")
write.csv(norm_sig, "C:")
save.image("C:")