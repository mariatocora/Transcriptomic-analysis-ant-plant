DEG_analysis
================
Megan Frederickson
2026-12-03

# Differential Gene Expression (DGE) Analysis

Tocora et al., 2026

The following pipeline is modified from “Analyzing RNA-seq data with
DESeq2” by Love et al (2022) available here:
<http://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#differential-expression-analysis>

### Installing and loading packages

``` r
### DESeq2 (https://bioconductor.org/packages/release/bioc/html/DESeq2.html)
#if (!require("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("DESeq2")

### EnhacedVolcano (https://bioconductor.org/packages/release/bioc/html/EnhancedVolcano.html) and (https://bioconductor.org/packages/devel/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html)
#devtools::install_github('kevinblighe/EnhancedVolcano')
#OR
#if (!requireNamespace('BiocManager', quietly = TRUE))
#    install.packages('BiocManager')
#  BiocManager::install('EnhancedVolcano')
  
### Pheatmap (https://cran.r-project.org/web/packages/pheatmap/index.html)
#install.packages("pheatmap")

### tidyverse (https://www.tidyverse.org/)
#install.packages("tidyverse")

### RColorBrewer (https://cran.r-project.org/web/packages/RColorBrewer/RColorBrewer.pdf)
#install.packages("RColorBrewer")

### UpSetR (https://github.com/hms-dbmi/UpSetR)
#install.packages("UpSetR")

### ComplexHeatmap (https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html)
#if (!require("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("ComplexHeatmap")

library("DESeq2")
library(tidyverse)
library(apeglm)
library(here)
```

### Input data for activity comparison (high- vs low-activity bodyguards)

We manually obtained a matrix of read counts from the files obtained in
Salmon and imported this matrix under “countdata”. We also imported the
sample information table “coldata”. The “countdata” matrix has the
sample information in columns organized in the same order as the rows in
the “coldata” table. Then, we constructed a DESeqDataSet with the
DESeqDataSetFromMatrix() function.

``` r
countdata <- read.csv(here::here("DGE_analysis", "Data", "activity_count_matrix.csv"), header = TRUE, row.names = 1)
coldata <- read.delim(here::here("DGE_analysis", "Data", "activity_samples.txt"), header = TRUE, row.names = 1)
coldata$activity.level <- as.factor(coldata$activity.level)
all(rownames(coldata) == colnames(countdata))
```

    ## [1] TRUE

``` r
### Need TRUE as output 
dds <- DESeqDataSetFromMatrix(countData=round(countdata), 
                                  colData=coldata, 
                                  design=~activity.level)
```

    ## converting counts to integer mode

``` r
dds
```

    ## class: DESeqDataSet 
    ## dim: 67613 14 
    ## metadata(1): version
    ## assays(1): counts
    ## rownames(67613): g0 g1 ... g9998 g9999
    ## rowData names(0):
    ## colnames(14): sample1 sample2 ... sample17 sample19
    ## colData names(5): plant.id code treatment attack.avg activity.level

### Differential expression analysis for the activity comparison

Differential gene expression analysis based on the negative binomial
distribution described in Love et al (2014). For more information check
the Methods section of the paper.

``` r
dds$activity.level <- relevel(dds$activity.level, "low")
dds <- DESeq(dds)
res <- results(dds)
res
```

    ## log2 fold change (MLE): activity.level high vs low 
    ## Wald test p-value: activity.level high vs low 
    ## DataFrame with 67613 rows and 6 columns
    ##        baseMean log2FoldChange     lfcSE      stat    pvalue      padj
    ##       <numeric>      <numeric> <numeric> <numeric> <numeric> <numeric>
    ## g0    691562.95     -0.0227434 0.0311424 -0.730302  0.465205  0.930180
    ## g1      1377.38     -0.0752291 0.0651724 -1.154309  0.248373  0.854671
    ## g10     5681.82     -0.0189761 0.0859489 -0.220783  0.825261  0.981369
    ## g100    1670.83     -0.0432473 0.0946568 -0.456885  0.647754  0.960739
    ## g1000   1975.73      0.1105455 0.0822095  1.344680  0.178729  0.803750
    ## ...         ...            ...       ...       ...       ...       ...
    ## g9995 215.60103      -0.500811  0.306082 -1.636199 0.1017980  0.711373
    ## g9996  13.88057       0.766826  0.405554  1.890809 0.0586499  0.602872
    ## g9997  33.54615      -0.161097  0.207789 -0.775294 0.4381659  0.923719
    ## g9998  12.92051       0.308393  0.296378  1.040538 0.2980900  0.880777
    ## g9999   9.11452      -0.104017  0.593329 -0.175311 0.8608353        NA

With optional LFC shrinkage:

``` r
#Log fold change shrinkage
resultsNames(dds)
```

    ## [1] "Intercept"                  "activity.level_high_vs_low"

``` r
resLFC <- lfcShrink(dds, coef="activity.level_high_vs_low", type="apeglm")
resLFC
```

    ## log2 fold change (MAP): activity.level high vs low 
    ## Wald test p-value: activity.level high vs low 
    ## DataFrame with 67613 rows and 5 columns
    ##        baseMean log2FoldChange      lfcSE    pvalue      padj
    ##       <numeric>      <numeric>  <numeric> <numeric> <numeric>
    ## g0    691562.95   -2.43709e-05 0.00144125  0.465205  0.930180
    ## g1      1377.38   -2.14390e-05 0.00144242  0.248373  0.854671
    ## g10     5681.82   -2.65784e-06 0.00144249  0.825261  0.981369
    ## g100    1670.83    1.19686e-05 0.00144255  0.647754  0.960739
    ## g1000   1975.73   -1.88255e-06 0.00144247  0.178729  0.803750
    ## ...         ...            ...        ...       ...       ...
    ## g9995 215.60103   -5.62874e-06 0.00144268 0.1017980  0.711373
    ## g9996  13.88057    4.88614e-06 0.00144269 0.0586499  0.602872
    ## g9997  33.54615   -3.84311e-06 0.00144266 0.4381659  0.923719
    ## g9998  12.92051    3.67769e-06 0.00144268 0.2980900  0.880777
    ## g9999   9.11452   -3.04434e-07 0.00144269 0.8608353        NA

### Extracting significant differentially expressed genes in the activity comparison

The following pipeline modifies code from
<https://hbctraining.github.io/Intro-to-R-with-DGE/lessons/B1_DGE_visualizing_results.html>
Please consider that the lfc.cutoff is set to 0.58, so since we are
working with log2 fold changes so this translates to an actual fold
change of 1.5; and the padj.cutoff is set to 0.01. The final dataframe
“Activity_sigOE.csv” is in the folder “Data.”

``` r
#Re-order
res_ordered = res[order(res$pvalue),]
summary(res_ordered)
```

    ## 
    ## out of 66619 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 57, 0.086%
    ## LFC < 0 (down)     : 103, 0.15%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 49659, 75%
    ## (mean count < 9)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
#How many adjusted p values less than 0.01?
sum(res_ordered$padj < 0.01, na.rm=TRUE)
```

    ## [1] 50

``` r
#Set threshold parameters
padj.cutoff <- 0.01 #Require adjusted p-values less than 0.01
lfc.cutoff <- 0.58 #Require lfc greater than 0.58, which corresponds to log(1.5, 2)

#Vector containing genes that meet the criteria
res_ordered$threshold <- res_ordered$padj < padj.cutoff & abs(res_ordered$log2FoldChange) > lfc.cutoff 

#Number of significant genes
length(which(res_ordered$threshold)) 
```

    ## [1] 40

``` r
#Subset and save significant genes
sigOE <- data.frame(subset(res_ordered, threshold==TRUE)) 
write.csv(sigOE, file=here::here("DGE_analysis", "Data", "Activity_sigOE.csv"))

#Normalized counts
normalized_counts <- counts(dds, normalized=T) 
norm_OEsig <- normalized_counts[rownames(sigOE),] #Normalized counts for significant genes
write.csv(norm_OEsig, file=here::here("DGE_analysis", "Data", "Activity_norm_OEsig.csv"))
```

The same, but now with LFC shrinkage.

``` r
#Re-order
res_ordered_shrunk = resLFC[order(resLFC$pvalue),]
summary(res_ordered_shrunk)
```

    ## 
    ## out of 66619 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 56, 0.084%
    ## LFC < 0 (down)     : 104, 0.16%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 49659, 75%
    ## (mean count < 9)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
#How many adjusted p values less than 0.01?
sum(res_ordered_shrunk$padj < 0.01, na.rm=TRUE)
```

    ## [1] 50

``` r
#Vector containing genes that meet the criteria
res_ordered_shrunk$threshold <- res_ordered_shrunk$padj < padj.cutoff & abs(res_ordered_shrunk$log2FoldChange) > lfc.cutoff 

#Number of significant genes
length(which(res_ordered_shrunk$threshold)) 
```

    ## [1] 29

``` r
#29 instead of 40 significant genes

#Subset and save significant genes
sigOE_shrunk <- data.frame(subset(res_ordered_shrunk, threshold==TRUE)) 
write.csv(sigOE_shrunk, file=here::here("DGE_analysis", "Data", "Activity_sigOE_LFCshrink.csv"))

#Normalized counts
norm_OEsig_shrunk <- normalized_counts[rownames(sigOE_shrunk),] #Normalized counts for significant genes
write.csv(norm_OEsig_shrunk, file=here::here("DGE_analysis", "Data", "Activity_norm_OEsig_LFCshrink.csv"))
```

### Broodcare versus bodyguard comparison

With the following code we perform the analysis for the gene expression
comparison between bodyguards and broodcare workers. Please consider
that we used as input files the “caste_count_matrix.csv”, and the
samples information table “caste_samples.csv”. The final finals
“Caste_sigOE.csv” and “Caste_norm_OEsig.csv” are in the data folder.

``` r
countdata_caste <- read.csv(here::here("DGE_analysis", "Data", "CASTEgene_count_matrix_collapsedTranscriptomeWithDecoys.csv"), header = TRUE, row.names = 1)
coldata_caste <- read.delim(here::here("DGE_analysis", "Data", "caste_modified.txt"), header = TRUE, row.names = 1)
coldata_caste$treatment <- as.factor(coldata_caste$treatment)
all(rownames(coldata_caste) == colnames(countdata_caste))
```

    ## [1] TRUE

``` r
### Need TRUE as output 

dds_caste <- DESeqDataSetFromMatrix(countData=round(countdata_caste), 
                                  colData=coldata_caste, 
                                  design=~treatment)
```

    ## converting counts to integer mode

``` r
dds_caste
```

    ## class: DESeqDataSet 
    ## dim: 67613 12 
    ## metadata(1): version
    ## assays(1): counts
    ## rownames(67613): g0 g1 ... g9998 g9999
    ## rowData names(0):
    ## colnames(12): sample4 sample5 ... sample19 sample20
    ## colData names(13): plant.id treatment.code ... date time

``` r
dds_caste$treatment <- relevel(dds_caste$treatment, "brood")
dds_caste <- DESeq(dds_caste)
```

    ## estimating size factors

    ## estimating dispersions

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

``` r
res_caste <- results(dds_caste)
res_caste
```

    ## log2 fold change (MLE): treatment guard vs brood 
    ## Wald test p-value: treatment guard vs brood 
    ## DataFrame with 67613 rows and 6 columns
    ##        baseMean log2FoldChange     lfcSE      stat      pvalue        padj
    ##       <numeric>      <numeric> <numeric> <numeric>   <numeric>   <numeric>
    ## g0    646226.03      0.0231897 0.0339644  0.682765 4.94756e-01 8.42738e-01
    ## g1      1949.59     -1.0092958 0.1855331 -5.439977 5.32875e-08 7.75803e-06
    ## g10     5018.09      0.0977653 0.0887599  1.101459 2.70697e-01 6.85232e-01
    ## g100    1639.84     -0.3261107 0.1014927 -3.213144 1.31291e-03 3.08564e-02
    ## g1000   1727.17      0.1734244 0.1247245  1.390459 1.64389e-01 5.55803e-01
    ## ...         ...            ...       ...       ...         ...         ...
    ## g9995 165.22583     -0.0560022  0.284704 -0.196703 8.44060e-01 9.68139e-01
    ## g9996 119.14862     -3.9621458  0.606739 -6.530230 6.56686e-11 2.14662e-08
    ## g9997  27.33288      0.2010785  0.289068  0.695609 4.86674e-01 8.39535e-01
    ## g9998  13.00273     -0.4362270  0.387797 -1.124884 2.60638e-01 6.76087e-01
    ## g9999   7.87275      0.0785402  0.750745  0.104616 9.16680e-01          NA

Results for bodyguard versus broodcare worker comparison. This compares
broodcare workers with bodyguards regardless of bodyguard activity
level.

``` r
#Re-order
res_caste_ordered = res_caste[order(res_caste$pvalue),]
summary(res_caste_ordered)
```

    ## 
    ## out of 66428 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 474, 0.71%
    ## LFC < 0 (down)     : 770, 1.2%
    ## outliers [1]       : 547, 0.82%
    ## low counts [2]     : 48556, 73%
    ## (mean count < 9)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
#How many adjusted p values less than 0.01?
sum(res_caste_ordered$padj < 0.01, na.rm=TRUE)
```

    ## [1] 522

``` r
#Vector containing genes that meet the criteria
res_caste_ordered$threshold <- res_caste_ordered$padj < padj.cutoff & abs(res_ordered_shrunk$log2FoldChange) > lfc.cutoff 

#Number of significant genes
length(which(res_caste_ordered$threshold)) 
```

    ## [1] 88

``` r
#88 significant genes

#Subset and save significant genes
sigOE_caste <- data.frame(subset(res_caste_ordered, threshold==TRUE)) 
write.csv(sigOE_caste, file=here::here("DGE_analysis", "Data", "Caste_sigOE.csv"))

#Normalized counts
normalized_counts_caste <- counts(dds_caste, normalized=T) ###normalized counts
norm_OEsig_caste <- normalized_counts[rownames(sigOE_caste),] #Normalized counts for significant genes
write.csv(norm_OEsig_caste, file=here::here("DGE_analysis", "Data", "Caste_norm_OEsig.csv"))
```

With optional LFC shrinkage:

``` r
#Log fold change shrinkage
resultsNames(dds_caste)
```

    ## [1] "Intercept"                "treatment_guard_vs_brood"

``` r
resLFC_caste <- lfcShrink(dds_caste, coef="treatment_guard_vs_brood", type="apeglm")
resLFC_caste
```

    ## log2 fold change (MAP): treatment guard vs brood 
    ## Wald test p-value: treatment guard vs brood 
    ## DataFrame with 67613 rows and 5 columns
    ##        baseMean log2FoldChange     lfcSE      pvalue        padj
    ##       <numeric>      <numeric> <numeric>   <numeric>   <numeric>
    ## g0    646226.03      0.0260366 0.0323774 4.94756e-01 8.42738e-01
    ## g1      1949.59     -0.9372163 0.1927593 5.32875e-08 7.75803e-06
    ## g10     5018.09      0.0557138 0.0728240 2.70697e-01 6.85232e-01
    ## g100    1639.84     -0.2640778 0.1083767 1.31291e-03 3.08564e-02
    ## g1000   1727.17      0.0768667 0.0971414 1.64389e-01 5.55803e-01
    ## ...         ...            ...       ...         ...         ...
    ## g9995 165.22583    -0.00630811 0.0967218 8.44060e-01 9.68139e-01
    ## g9996 119.14862    -3.76488204 0.6210953 6.56686e-11 2.14662e-08
    ## g9997  27.33288     0.02286332 0.0999071 4.86674e-01 8.39535e-01
    ## g9998  13.00273    -0.02965886 0.1050565 2.60638e-01 6.76087e-01
    ## g9999   7.87275     0.00150249 0.1016006 9.16680e-01          NA

Results for caste comparison with LFC shrinkage.

``` r
#Re-order
res_caste_ordered_shrunk = resLFC_caste[order(resLFC_caste$pvalue),]
summary(res_caste_ordered_shrunk)
```

    ## 
    ## out of 66428 with nonzero total read count
    ## adjusted p-value < 0.1
    ## LFC > 0 (up)       : 474, 0.71%
    ## LFC < 0 (down)     : 770, 1.2%
    ## outliers [1]       : 547, 0.82%
    ## low counts [2]     : 48556, 73%
    ## (mean count < 9)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
#How many adjusted p values less than 0.01?
sum(res_caste_ordered_shrunk$padj < 0.01, na.rm=TRUE)
```

    ## [1] 522

``` r
#Vector containing genes that meet the criteria
res_caste_ordered_shrunk$threshold <- res_caste_ordered_shrunk$padj < padj.cutoff & abs(res_caste_ordered_shrunk$log2FoldChange) > lfc.cutoff 

#Number of significant genes
length(which(res_caste_ordered_shrunk$threshold)) 
```

    ## [1] 279

``` r
#279 instead of 88 significant genes

#Subset and save significant genes
sigOE_caste_shrunk <- data.frame(subset(res_caste_ordered_shrunk, threshold==TRUE)) 
write.csv(sigOE_caste_shrunk, file=here::here("DGE_analysis", "Data", "Caste_sigOE_LFCshrink.csv"))

#Normalized counts
norm_OEsig_caste_shrunk <- normalized_counts[rownames(sigOE_caste_shrunk),] #Normalized counts for significant genes
write.csv(norm_OEsig_caste_shrunk, file=here::here("DGE_analysis", "Data", "Caste_norm_OEsig_LFCshrink.csv"))
```

## **References**

1.  DESeq2: Love MI, Huber W, Anders S (2014). “Moderated estimation of
    fold change and dispersion for RNA-seq data with DESeq2.” Genome
    Biology, 15, 550. doi: 10.1186/s13059-014-0550-8.
