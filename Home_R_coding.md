Welcome to the Human_microarray_E-MTAB-2594 wiki!
"""
### this code is to help Mostafa from FB in doing the analysis for the micorarray  E-MTAB-2594 on ArrayExpress ###
### our Goal is to generate the "expression data set" "Log2fold change and p values" ###
## following https://www.bioconductor.org/packages/release/bioc/vignettes/ArrayExpress/inst/doc/ArrayExpress.pdf ###
## for chip annotation https://www.biostars.org/p/69597/
setwd("Documents/Human_microarray/")
install.packages("BiocManager")
BiocManager::install("annotate")
BiocManager::install("hugene10sttranscriptcluster.db")
BiocManager::install("pd.hugene.1.0.st.v1")
library(annotate)
library(hugene10sttranscriptcluster.db)

# A tool for genomic data analysis 
#BiocManager::install("ArrayExpress")# This package is used to download the .CEL files
BiocManager::install("oligo")

library("ArrayExpress")
library("oligo")
#library("AffyBatch")
setwd("/Users/agshaarrawi/Documents/Human_microarray/CEL_Files")
getwd() #make sure that you have the .CEL files
#rawset = ArrayExpress("E-MTAB-2594") # this wasn't able to download the files ## files are empty##  


list = list.files(full.names=TRUE)
data = read.celfiles(list) 
ph = data@phenoData # sample annotation of the data
ph
#cdfName(data)
featureNames(data)
feat = data@featureData

pro=feat@data
rownames(pro)
length(featureNames(data)) # how many propes you have on the chip
probeNames(data)

data.rma = rma(data, normalize= FALSE, target="core" ) #normalizing the data
data.matrix = exprs(data.rma)
dim(data)
dim(data.rma)
dim(data.rma)

#33297       49 
#dim(data)
#Features  Samples 
#1102500       49 

porobeset= read.csv("../HuGene-1_0-st-v1.na36.hg19.probeset.csv/HuGene-1_0-st-v1.na36.hg19.probeset.csv")
dim(porobeset)
head(porobeset)

names(data.rma)
class(data.rma)
dft = as.data.frame(data@assayData[["exprs"]]) #extract the expression data with samples to a  transposed Data frame
dft[33290,]
df0t[33290,] #8180411
write.csv(dft, "data.csv")
df0t = as.data.frame(data.rma@assayData[["exprs"]]) #extract the expression data with samples to a  transposed Data frame
write.csv(df0t, "data_rma.csv")
annodb <- "hugene10sttranscriptcluster.db"
ID     <- featureNames(raw_data)
Symbol <- as.character(lookUp(ID, annodb, "SYMBOL"))
Name   <- as.character(lookUp(ID, annodb, "GENENAME"))
Entrez <- as.character(lookUp(ID, annodb, "ENTREZID"))

######
# setwd
raw_data_dir <- getwd()
if (!dir.exists(raw_data_dir)) {
  dir.create(raw_data_dir)
}
# get raw files
anno_AE <- getAE("E-MTAB-2594", path = raw_data_dir, type = "raw")
# get SDRF
sdrf_location <- file.path(raw_data_dir, "E-MTAB-2594.sdrf.txt")
SDRF <- read.delim(sdrf_location)
rownames(SDRF) <- SDRF$Array.Data.File
SDRF <- AnnotatedDataFrame(SDRF)

#### create the Expression Set object (raw_data)
raw_data <- oligo::read.celfiles(filenames = file.path(raw_data_dir,
                                                       SDRF$Array.Data.File),
                                 verbose = FALSE, phenoData = SDRF)
stopifnot(validObject(raw_data))

raw_data@featureData

columns(hugene10sttranscriptcluster.db)
keys= head(keys(hugene10sttranscriptcluster.db))
select(hugene10sttranscriptcluster.db, keys=keys, columns = c("ACCNUM","PROBEID","ENTREZID","PMID",""))

?select
"""