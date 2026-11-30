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
Working directory: /lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/04_deseq2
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
```
Check working directory and make sure to set working directory to "04_deseq2"
```
getwd()
#[1] "/nfs/home/anadhif1"
setwd("/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/04_deseq2")
```

# Load counts

Find our counts files (.counts.txt) in the directory "03_featureCounts"
```
count_files <- list.files("../03_featureCounts", pattern = "\\.counts\\.txt$",
                          full.names = TRUE)
count_files
#[1] "../03_featureCounts/Col_0h_rep1..counts.txt" "../03_featureCounts/Col_0h_rep2..counts.txt"
#[3] "../03_featureCounts/Col_0h_rep3..counts.txt" "../03_featureCounts/Col_3h_rep1..counts.txt"
#[5] "../03_featureCounts/Col_3h_rep2..counts.txt" "../03_featureCounts/Col_3h_rep3..counts.txt"

# Make clean sample names from file names (remove the paths and extensions)
sample_names <- gsub("\\.counts\\.txt$", "", basename(count_files)) 
sample_names
# [1] "Col_0h_rep1." "Col_0h_rep2." "Col_0h_rep3." "Col_3h_rep1." "Col_3h_rep2." "Col_3h_rep3."
```
# Read the count files and create a count matrix
In featureCounts, the output format are:
```
# Program:featureCounts v2.1.1; Command:"featureCounts" "-p" "-s" "2" "-T" "8" "-t" "gene" "-g" "ID" "-F" "GTF" "-a" "/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff" "-o" "Col_0h_rep1..counts.txt" "/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam"
Geneid  Chr     Start   End     Strand  Length  /lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam
gene-AT1G01010  CP002684.1      3631    5899    +       2269    674
```
In the above example:

Line 1  = "# Program:featureCounts ..." We ignore lines beginning with "#" using "comment.char"

Header  = Geneid, Chr, Start, End, Strand, Length, <bam path>  (one sample per file)
We only need the Geneid (col 1) and the count column (last column, named after the bam file path used in the featureCounts command).
```
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]          # last column = counts for this sample's bam
})
# Combine all the counts into one matrix
count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names

# Assign gene IDs to the rows (same order/genes across all featureCounts files)
gene_ids <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                row.names = 1, comment.char = "#",
                                check.names = FALSE))
rownames(count_matrix) <- gene_ids

# Make sure counts are integers for DESeq2
count_matrix[] <- lapply(count_matrix, as.integer)

head(count_matrix)
#                Col_0h_rep1. Col_0h_rep2. Col_0h_rep3. Col_3h_rep1. Col_3h_rep2. Col_3h_rep3.
#gene-AT1G01010          674          622          614          574          638          572
#gene-AT1G01020          692          694          584          617          670          614
#gene-AT1G03987            0            0            0            0            0            0
#gene-AT1G01030          251          224          206          314          344          301
#gene-AT1G01040         2028         2213         1900         2223         2380         2036
#gene-AT1G03993            0            0            2            4            3            2

```
# Create metadata
Build metadata directly from sample names. The code below is a revised version from the example in the lab due to error message in the DESeq2 object.
```
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep([0-9]+)[.]?$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)[.]?$", "\\2", sample_names)
)
# Convert fields to factors; set "0h" as the reference level
samples$time      <- factor(samples$time, levels = c("0h", "3h"))
samples$replicate <- factor(samples$replicate)

# Sanity check: sample order in metadata must match count matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))

samples
#    sample_id  time replicate
#1 Col_0h_rep1.   0h         1
#2 Col_0h_rep2.   0h         2
#3 Col_0h_rep3.   0h         3
#4 Col_3h_rep1.   3h         1
#5 Col_3h_rep2.   3h         2
#6 Col_3h_rep3.   3h         3
```
The code below is the OLD VERSION and it did not work. This is only to show the differences with the revised code in the previous section.
```
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)
)

# Convert fields to factors; set "0h" as the reference level
samples$time      <- factor(samples$time, levels = c("0h", "3h"))
samples$replicate <- factor(samples$replicate)

# Sanity check: sample order in metadata must match count matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))
samples
# sample_id time    replicate
#1 Col_0h_rep1. <NA> Col_0h_rep1.
#2 Col_0h_rep2. <NA> Col_0h_rep2.
#3 Col_0h_rep3. <NA> Col_0h_rep3.
#4 Col_3h_rep1. <NA> Col_3h_rep1.
#5 Col_3h_rep2. <NA> Col_3h_rep2.
#6 Col_3h_rep3. <NA> Col_3h_rep3.
```
# Build the DESeq2 object
We build a DESeq2 object with experimental variable of time changes
```
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time  #investigate how gene expression changes depending on time
)

dds <- DESeq(dds) #this command indicates that DESeq2 performs its main statistical analysis, including
# estimating size factors
# estimating dispersions
# gene-wise dispersion estimates
# mean-dispersion relationship
# final dispersion estimates
# fitting model and testing

```
# Make plot dispersion
```
plotDispEsts(dds)
#https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#dispersion-plot-and-fitting-alternatives
```
<img width="861" height="560" alt="Rplot_dseq2" src="https://github.com/user-attachments/assets/bab45d58-dfc0-44f4-9c44-835dd66a8c1a" />
Figure 1. Dispersion Plot

# Summarize the results
The simple model (only time changes as a predictor) allows us make a very simple results object
```
res <- results(dds)

head(res)
# log2 fold change (MLE): time 3h vs 0h 
# Wald test p-value: time 3h vs 0h 
# DataFrame with 6 rows and 6 columns
#                   baseMean   log2FoldChange    lfcSE        stat        pvalue         padj
#                  <numeric>      <numeric>    <numeric>    <numeric>     <numeric>   <numeric>
# gene-AT1G01010   614.15923     -0.1428600    0.1049340    -1.361428    0.17337852    0.316096
# gene-AT1G01020   642.99795     -0.0932285    0.1046016    -0.891272    0.37278309    0.546360
# gene-AT1G03987     0.00000             NA           NA           NA            NA          NA
# gene-AT1G01030   271.63232      0.4499450    0.1510199     2.979376    0.00288836    0.010732
# gene-AT1G01040  2120.01043      0.0687299    0.0676324     1.016228    0.30952088    0.481152
# gene-AT1G03993     1.81673      2.0912888    1.9490096     1.073001    0.28327076    0.451917

summary(res)
# out of 26059 with nonzero total read count
# adjusted p-value < 0.1
# LFC > 0 (up)       : 4886, 19%
# LFC < 0 (down)     : 4501, 17%
# outliers [1]       : 12, 0.046%
# low counts [2]     : 2490, 9.6%
# (mean count < 2)
# [1] see 'cooksCutoff' argument of ?results
# [2] see 'independentFiltering' argument of ?results
```
Interpreting the table (modified from AI)
```
baseMean      : The average normalized gene expression across all samples.
log2FoldChange: How much expression changed between 3h and 0h.
  Positive value: upregulated (by 2 factor; for example 1: 2x higher; 2: 4x higher)
  Negative value: downregulated (by 2 factor; for example -1: 2x lower; 2: 4x lower)
lfcSE         : Sstandard error of the log2 fold-change estimate. It tells us how uncertain the estimated fold change is.
  Smaller lfcSE : more precise estimate.
  Larger lfcSE  : less precise estimate.
stat          : The statistical test statistic used by DESeq2. It reflects the estimated expression change relative to its uncertainty.
pvalue        : The p-value for the statistical test for that gene. 
padj          : The adjusted p-value using the Benjamini-Hochberg method by default. Common threshold is <0.05
```

Now we order the results by smallest "padj" then largest absolute log change
```
res_ord <- res[order(res$padj, -abs(res$log2FoldChange)),]

# Save the file
write.csv(res_ord, file="star_featurecounts_results.csv")
```

# Get a list of the groupings 
```
resultsNames(dds)
#[1] "Intercept"     "time_3h_vs_0h"
```
Interpretation
```
This step is to use in contrasts if > 2 groups are in our experimental design.
This asks DESeq2: "What comparisons or coefficients are available in my statistical model?"
Because we have a time variable with two levels (0h and 3h),
the important part is "time_3h_vs_0h" This tells us the direction of the comparison.
It means 3h relative to 0h.
If we have >2 experimental groups, we may have multiple possible comparisons.
For example: 3h vs 0h; 24h vs 0h.
```
# Perform variance stabilization transformation
This is an important step for data visualization. VST transforms the normalized count data to a scale where the variance is less dependent on the mean expression. It moves data to a scale less influenced by highly expressed genes and makes the expression values more suitable for visualization and clustering.

It is particularly useful for PCA plots, Heatmaps, and Sample clustering.
```
vsd <- vst(dds)
```

# Visualization
## Plot a PCA 
Using the vst object, color groups by time (0h vs 3h)
```
plotPCA(vsd, intgroup = c("time"))
```
<img width="861" height="560" alt="Rplot_PCA" src="https://github.com/user-attachments/assets/020bb14d-0342-4940-84b6-9c5e37a40a00" />
Figure 2. PCA plot

## Create a contrast with alpha cutoff
First list item is condition from samples object.
```
res_time <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))
```
## MA plot of differential expression
```
plotMA(res_time, ylim=c(-12,12))
```
<img width="861" height="560" alt="Rplot_MA" src="https://github.com/user-attachments/assets/9326502a-e724-4586-8ed1-d22d69b4e293" />
Figure 3. MA plot

Create a contrast in the opposite direction
```
res_time <- results(dds, alpha = 0.05, contrast = c("time", "0h", "3h"))
```
## Opposite MA plot 
Does it look identical?
```
plotMA(res_time, ylim=c(-12,12))
```
<img width="861" height="560" alt="Rplot_MA_opposite" src="https://github.com/user-attachments/assets/d5eadf5b-399e-49f3-8d50-6ebcc6786bdb" />
Figure 4. Opposite MA plot

Extract significantly differentially expressed genes. Manually filter the file down to desired padj level.
```
res_sig <- as.data.frame(res[ which(res$padj < 0.05),])

# and sort based on log2fold values ()
res_sig <- res_sig[order(res_sig$padj, -abs(res_sig$log2FoldChange)),]

# write the significant results to file
write.csv(res_sig, file="star_featurecounts_sig_results.csv")
```
## Make a detailed volcano plot
```
EnhancedVolcano(res, x = 'log2FoldChange',
                lab = row.names(res),
                pCutoff = 1e-100,
                FCcutoff = 2,
                y = 'padj',)

# Lots of possible adjustments, see https://bioconductor.org/packages/3.23/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html#modify-cut-offs-for-log2fc-and-p-value-specify-title-adjust-point-and-label-size
```
<img width="1952" height="875" alt="Rplot_volcano" src="https://github.com/user-attachments/assets/8a3ce832-fd6d-4422-8a98-18360f9d42dc" />
Figure 5. Volcano plot

## Create a plot for a single gene using the normalized counts
```
plotCounts(dds, gene="gene-AT4G25480", intgroup="time")

# these can get far more complex, e.g. https://www.ncbi.nlm.nih.gov/core/lw/2.0/html/tileshop_pmc/tileshop_pmc_inline.html?title=Click%20on%20image%20to%20zoom&p=PMC3&id=7059448_fpls-11-00180-g001.jpg
```
<img width="861" height="560" alt="Rplot_countsAT4G25480" src="https://github.com/user-attachments/assets/5c36bbfb-b887-44ad-a8cd-f85d52c05bfc" />
Figure 6. Count plot of AT4G25480 gene

## Create a heatmap for top 20 genes based on log2foldChange
```
top_genes <- rownames(res_sig)[head(order(res_sig$padj, -abs(res_sig$log2FoldChange)), 20)]
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)
mat <- data.frame(mat)

pheatmap(mat, cluster_rows=TRUE, show_rownames=TRUE,
         cluster_cols=TRUE)
```
<img width="861" height="560" alt="Rplot_heatmap" src="https://github.com/user-attachments/assets/80c7ce6d-220b-489f-af7f-b5405e17f649" />
Figure 7. Heatmap of top 20 genes

## Create a heatmap for top 50 genes based on log2foldChange
```
top_genes <- rownames(res_sig)[head(order(res_sig$padj, -abs(res_sig$log2FoldChange)), 50)]
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)
mat <- data.frame(mat)

pheatmap(mat, cluster_rows=TRUE, show_rownames=TRUE,
         cluster_cols=TRUE)
```
<img width="1730" height="1125" alt="Rplot_heatmap50" src="https://github.com/user-attachments/assets/1f2e5d75-44c5-4de9-9c5a-6df6f9abecb6" />
Figure 8. Heatmap of top 50 genes

## Interactive plot
This can crash R session on isaac, so leaving for the end in case it crashes again. Save any code or results before running!
```
plotMA(res_time, ylim=c(-12,12))
```
Run this, then click on a point on the plot, be sure to hit "Finish" in the upper right of the plot.
```
idx <- identify(res$baseMean, res$log2FoldChange)
```
Now see the gene name of that point.
```
rownames(res)[idx]
```