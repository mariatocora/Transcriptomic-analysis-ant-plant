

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


###csv.dir <- system.file("extdata", package="rnaseqDTU")
samps <- read.csv(file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Activity_level", "samplesActivity.csv"))
head(samps)
names(samps) <- c("sample_id","plant.id","code","treatment", "attack.avg", "condition")
samps$condition <- factor(samps$condition)
table(samps$condition)
files <- file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Activity_level", samps$sample_id, "quant.sf")
names(files) <- samps$sample_id
head(files)
library(tximport)
txi <- tximport(files, type="salmon", txOut=TRUE,
 countsFromAbundance="scaledTPM")
cts <- txi$counts #Extracts the count matrix
cts <- cts[rowSums(cts) > 0,]
###write.csv(cts, file="cts.csv")

##Transcript-to-gene mapping
###Harold changed the names of the genes
###Same code as above
samps <- read.csv(file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Activity_level", "samplesActivity.csv"))
head(samps)
names(samps) <- c("sample_id","plant.id","code","treatment", "attack.avg", "condition")
samps$condition <- factor(samps$condition)
table(samps$condition)
files <- file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Activity_level", samps$sample_id, "quant.sf")
names(files) <- samps$sample_id
head(files)
###
cts <- read.csv(file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Caste_level", "cts_caste.csv"), row.names = 1)
###Check the cts file format and edit it with NOTEPAD ++, you can also edit it with the command line in the server.
### NODE_1_length_27414_cov_892.910316_g0_i0 -> (^NODE_\d+_length_\d+_cov_\d+(...)?\d+_) 
txdf <- read.csv(file.path("C:/Users/Paula/Desktop/BODYGUARD PROJECT/Transcriptome analysis/DESeq2_analysis/AllTranscripts/QuantFiles/Caste_level", "txdf.csv"))
all(rownames(cts) %in% txdf$TXNAME)
txdf <- txdf[match(rownames(cts),txdf$TXNAME),]
all(rownames(cts) == txdf$TXNAME)
###In order to run DRIMSeq, we build a data.frame with the gene ID, the feature (transcript) ID, and then columns for each of the samples:
counts <- data.frame(gene_id=txdf$GENEID,
 feature_id=txdf$TXNAME,
 cts)
###We can now load the DRIMSeq package and create a dmDSdata object, with our counts and samps data.frames. Typing in the object name and pressing return will give information about the number of genes:
library(DRIMSeq)
d <- dmDSdata(counts=counts, samples=samps)
d
###The dmDSdata object has a number of specific methods. Note that the rows of the object are gene-oriented, so pulling out the first row corresponds to all of the transcripts of the first gene:
methods(class=class(d))
counts(d[1,])[,1:4]

n <- 12
n.small <- 6
d <- dmFilter(d,
 min_samps_feature_expr=n.small, min_feature_expr=10,
 min_samps_feature_prop=n.small, min_feature_prop=0.1,
 min_samps_gene_expr=n, min_gene_expr=10)
d

```
