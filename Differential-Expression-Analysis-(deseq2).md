We used R to run this analysis. First, make the directory in isaac account.
```bash
cd /lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/
mkdir 04_deseq2
```
Then, to run R we need to go to [ISAAC Open On Demand](https://login2.isaac.utk.edu/pun/sys/dashboard), then navigate to the "Interactive Apps" and click on RStudio Server 2026.
Fill out forms with the details below
```
Account: ISAAC-UTK0505
Partition: short
QOS: short
Hours: 3
Cores: 4
Working directory: /lustre/isaac24/proj/UTK0505/YOURUSERID/rnaseq/04_deseq2
And leave the rest alone. 
```
Wait for a moment until it is ready to connect. Then, click connect to start working. We will be in R Studio mode.
# Setup
We need packages and load them all. Lets tell R where to find all the packages then load them all up
```
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R")) #tell R where to find all the packages
library(tidyverse)
library(tximport)
library(GenomicFeatures)
library(txdbmaker)
library(pheatmap)
library(DESeq2)
library(apeglm)
library(EnhancedVolcano)
library(ggpubr)
library(pheatmap)
```
Check working directory and set working directory to "04_deseq2"
```
getwd()
#[1] "/nfs/home/anadhif1"
setwd("/lustre/isaac24/proj/UTK0505/anadhif11/rnaseq/04_deseq2")
```

################################################################################
# load counts, metadata, and create deseq objects
################################################################################
# Find our counts files
count_files <- list.files("../03_featureCounts", pattern = "\\.counts\\.txt$",
                          full.names = TRUE)

# derive clean sample names from file names (strip path + suffix)
sample_names <- gsub("\\.counts\\.txt$", "", basename(count_files))
sample_names
# [1] "Col_0h_rep1." "Col_0h_rep2." "Col_0h_rep3." "Col_3h_rep1." "Col_3h_rep2." "Col_3h_rep3."
# featureCounts output format:
#   line 1  = "# Program:featureCounts ..." comment (skip with comment.char)
#   header  = Geneid, Chr, Start, End, Strand, Length, <bam path>  (one sample per file)
# We only need the Geneid (col 1) and the count column (last column, named
# after the bam file path used in the featureCounts command).
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]          # last column = counts for this sample's bam
})

count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names

# gene ids (same order/genes across all featureCounts files)
gene_ids <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                row.names = 1, comment.char = "#",
                                check.names = FALSE))
rownames(count_matrix) <- gene_ids

# make sure counts are integers for DESeq2
count_matrix[] <- lapply(count_matrix, as.integer)

head(count_matrix)
#                Col_0h_rep1. Col_0h_rep2. Col_0h_rep3. Col_3h_rep1. Col_3h_rep2. Col_3h_rep3.
#gene-AT1G01010          674          622          614          574          638          572
#gene-AT1G01020          692          694          584          617          670          614
#gene-AT1G03987            0            0            0            0            0            0
#gene-AT1G01030          251          224          206          314          344          301
#gene-AT1G01040         2028         2213         1900         2223         2380         2036
#gene-AT1G03993            0            0            2            4            3            2

# build metadata directly from sample names, e.g. "Col_0h_rep1"
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)
)

# convert fields to factors; set "0h" as the reference level
samples$time      <- factor(samples$time, levels = c("0h", "3h"))
samples$replicate <- factor(samples$replicate)

# sanity check: sample order in metadata must match count matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))
samples
# sample_id time    replicate
#1 Col_0h_rep1. <NA> Col_0h_rep1.
#2 Col_0h_rep2. <NA> Col_0h_rep2.
#3 Col_0h_rep3. <NA> Col_0h_rep3.
#4 Col_3h_rep1. <NA> Col_3h_rep1.
#5 Col_3h_rep2. <NA> Col_3h_rep2.
#6 Col_3h_rep3. <NA> Col_3h_rep3.

#Revision on build metadata directly from sample names, e.g. "Col_0h_rep1"
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep([0-9]+)[.]?$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)[.]?$", "\\2", sample_names)
)

samples
# sample_id time replicate
#1 Col_0h_rep1.   0h         1
#2 Col_0h_rep2.   0h         2
#3 Col_0h_rep3.   0h         3
#4 Col_3h_rep1.   3h         1
#5 Col_3h_rep2.   3h         2
#6 Col_3h_rep3.   3h         3

################################################################################
# build the DESeq2 object
################################################################################
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time
)
#Error in DESeqDataSet(se, design = design, ignoreRank) : 
#variables in design formula cannot contain NA: time
## Fixed by revising the metadata
dds <- DESeq(dds)
# plot dispersion
plotDispEsts(dds)
# https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#dispersion-plot-and-fitting-alternatives

################################################################################
# summarize results
################################################################################
# our simple model lets us make a very simple results object
res <- results(dds)

head(res)
#log2 fold change (MLE): time 3h vs 0h 
#Wald test p-value: time 3h vs 0h 
#DataFrame with 6 rows and 6 columns
#baseMean log2FoldChange     lfcSE      stat     pvalue      padj
#<numeric>      <numeric> <numeric> <numeric>  <numeric> <numeric>
#gene-AT1G01010  614.15923     -0.1428600 0.1049340 -1.361428 0.17337852  0.316096
#gene-AT1G01020  642.99795     -0.0932285 0.1046016 -0.891272 0.37278309  0.546360
#gene-AT1G03987    0.00000             NA        NA        NA         NA        NA
#gene-AT1G01030  271.63232      0.4499450 0.1510199  2.979376 0.00288836  0.010732
#gene-AT1G01040 2120.01043      0.0687299 0.0676324  1.016228 0.30952088  0.481152
#gene-AT1G03993    1.81673      2.0912888 1.9490096  1.073001 0.28327076  0.451917

summary(res)
#out of 26059 with nonzero total read count
#adjusted p-value < 0.1
#LFC > 0 (up)       : 4886, 19%
#LFC < 0 (down)     : 4501, 17%
#outliers [1]       : 12, 0.046%
#low counts [2]     : 2490, 9.6%
#(mean count < 2)
#[1] see 'cooksCutoff' argument of ?results
#[2] see 'independentFiltering' argument of ?results


# order the results by smallest padj, then largest absolute log change
res_ord <- res[order(res$padj, -abs(res$log2FoldChange)),]

# save the file
write.csv(res_ord, file="star_featurecounts_results.csv")

# get a list of the groupings (to use in contrasts if > 2 groups are in your design)
resultsNames(dds)

# perform variance stabilization transformation (move data to a scale less influenced by highly expressed genes)
vsd <- vst(dds)

# plot a PCA using the vst object, color groups by time (0 vs. 3 hours)
plotPCA(vsd, intgroup = c("time"))

# create a contrast with alpha cutoff (first list item is condition from samples object)
res_time <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))

# make a MA plot of differential expression
plotMA(res_time, ylim=c(-12,12))

# now create a contrast in the opposite direction
res_time <- results(dds, alpha = 0.05, contrast = c("time", "0h", "3h"))

# does the MA plot look identical?
plotMA(res_time, ylim=c(-12,12))

# manually filter the file down to desired padj level...
res_sig <- as.data.frame(res[ which(res$padj < 0.05),])

# ...and sort based on log2fold values ()
res_sig <- res_sig[order(res_sig$padj, -abs(res_sig$log2FoldChange)),]

# write the significant results to file
write.csv(res_sig, file="star_featurecounts_sig_results.csv")

# make a detailed volcano plot
EnhancedVolcano(res, x = 'log2FoldChange',
                lab = row.names(res),
                pCutoff = 1e-100,
                FCcutoff = 2,
                y = 'padj',)

# Lots of possible adjustments, see https://bioconductor.org/packages/3.23/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html#modify-cut-offs-for-log2fc-and-p-value-specify-title-adjust-point-and-label-size

# create a plot for a single gene using the normalized counts
plotCounts(dds, gene="gene-AT4G25480", intgroup="time")

# these can get far more complex, e.g. https://www.ncbi.nlm.nih.gov/core/lw/2.0/html/tileshop_pmc/tileshop_pmc_inline.html?title=Click%20on%20image%20to%20zoom&p=PMC3&id=7059448_fpls-11-00180-g001.jpg

# create a heatmap using the vst object from above (top 20 genes based on log2foldChange)
top_genes <- rownames(res_sig)[head(order(res_sig$padj, -abs(res_sig$log2FoldChange)), 20)]
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)
mat <- data.frame(mat)

pheatmap(mat, cluster_rows=TRUE, show_rownames=TRUE,
         cluster_cols=TRUE)

##-------------------
## interactive plot
## This crashed my R session on isaac, so leaving for the end in case it crashes again
## Save any code or results before running!
##-------------------
plotMA(res_time, ylim=c(-12,12))

# run this, then click on a point on the plot, be sure to hit "Finish" in the upper right of the plot
idx <- identify(res$baseMean, res$log2FoldChange)

# now see the gene name of that point
rownames(res)[idx]