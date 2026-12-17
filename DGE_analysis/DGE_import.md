Import Data for Differential Gene Expression Analysis
================
Tocora et al., 2026

The following pipeline is modified from Love, M. I., Soneson, C., & Patro, R. (2018). Swimming downstream: statistical analysis of differential transcript usage following Salmon quantification. F1000Research, 7, 952. https://doi.org/10.12688/f1000research.15398.3

### Installing and loading packages

```{r Install and Load Packages}
## Install and load packages

install.packages("remotes")
remotes::install_github("mikelove/rnaseqDTU")

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("tximport")
BiocManager::install("tximeta")
BiocManager::install("fishpond")

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("SummarizedExperiment")
library(SummarizedExperiment)

if (!require("BiocManager", quietly =TRUE))
    install.packages("BiocManager")

BiocManager::install("rnaseqDTU")
install.packages("org.Hs.eg.db")

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("DRIMSeq")

library(tximport)
library(tximeta)
library(fishpond)
library(rnaseqDTU)
library(org.Hs.eg.db)
library(DRIMSeq)

##This code line imports the quant.sf files obtained with Salmon and transcript-to-gene mapping

samps <- read.csv(file.path("C:/path_to_files/", "samplesActivity.csv"))
head(samps)
names(samps) <- c("sample_id","plant.id","code","treatment", "attack.avg", "condition")
samps$condition <- factor(samps$condition)
table(samps$condition)
files <- file.path("C:/path_to_files/", samps$sample_id, "quant.sf")
names(files) <- samps$sample_id
head(files)
library(tximport)
txi <- tximport(files, type="salmon", txOut=TRUE,
 countsFromAbundance="scaledTPM") ##scaledTPM counts hinges on the fact that estimated fragment counts scale with transcript length in fragmented RNA-seq data
cts <- txi$counts
cts <- cts[rowSums(cts) > 0,]
### We generated a cts file with the code: write.csv(cts, file="cts.csv" for each comparison). This file contains the column sums are equal to the number of mapped paired-end reads per experiment. 
### To format the gene names, check the cts file format and edit it with Notepad++; you can also edit it from the command line on the server.
### NODE_1_length_27414_cov_892.910316_g0_i0 -> (^NODE_\d+_length_\d+_cov_\d+(...)?\d+_)

## We obtained a txdf file which links transcript IDs to gene IDs
library(GenomicFeatures)
gtf <- "annotation_file.gtf.gz"
txdb.filename <- "gft_annotation"
txdb <- makeTxDbFromGFF(gtf)
saveDb(txdb, txdb.filename)
Once the TxDb database has been generated and saved, it can be quickly reloaded:
txdb <- loadDb(txdb.filename)
txdf <- select(txdb, keys(txdb, "GENEID"), "TXNAME", "GENEID")

# Transcript to gene mappinging
cts <- read.csv(file.path("C:/path_to_file", "cts.csv"), row.names = 1)
txdf <- read.csv(file.path("C:/path_to_file", "txdf.csv"))
all(rownames(cts) %in% txdf$TXNAME)
txdf <- txdf[match(rownames(cts),txdf$TXNAME),]
all(rownames(cts) == txdf$TXNAME)
###In order to run the analysis, we build a data.frame with the gene ID, the feature (transcript) ID, and then columns for each of the samples:
counts <- data.frame(gene_id=txdf$GENEID,
 feature_id=txdf$TXNAME,
 cts)

### We obtained counts per comparison. 

```
