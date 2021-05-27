```
### this code is to help Mostafa from FB in doing the analysis for the micorarray  E-MTAB-2594 on ArrayExpress ###
### our Goal is to generate the "expression data set" "Log2fold change and p values" ###
## following https://www.bioconductor.org/packages/release/bioc/vignettes/ArrayExpress/inst/doc/ArrayExpress.pdf ###
## for chip annotation https://www.biostars.org/p/69597/


setwd("Documents/Human_microarray/")
install.packages("BiocManager")
BiocManager::install("annotate")
BiocManager::install("hugene10sttranscriptcluster.db")
BiocManager::install("hugene10stprobeset.db")
BiocManager::install("pd.hugene.1.0.st.v1")
BiocManager::install("biomaRt")
install.packages("xml2")
library(annotate)
library(hugene10sttranscriptcluster.db)
library("useMart")
library(biomaRt)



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
GM_Probes=read.table("../GM_AffyX_Probes.txt",header=T,sep="")
Data_N<-rma(Data,subset=as.character(GM_Probes$affyID))
data.rma = rma(data) #normalizing the data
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
df500N= df0t[1:500, ]

write.csv(df500N, "df500N.csv")
df0t = as.data.frame(data.rma@assayData[["exprs"]]) #extract the expression data with samples to a  transposed Data frame
write.csv(df0t, "data_rma.csv")
library(hugene10stprobeset.db)
annodb <- "hugene10stprobeset.db"
ID     <- featureNames(data.rma)
Symbol <- as.character(lookUp(ID, annodb, "SYMBOL"))
Name   <- as.character(lookUp(ID, annodb, "GENENAME"))
Entrez <- as.character(lookUp(ID, annodb, "ENTREZID"))

ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")


affyids=c("8180411")
getBM(attributes = c('hgnc_symbol', 'chromosome_name','entrezgene_id'),
      filters = 'affy_hugene_1_0_st_v1 ', 
      values = affyids, 
      mart = ensembl)

listFilterValues(mart, filter)
######
# setwd
raw_data_dir <- getwd()
if (!dir.exists(raw_data_dir)) {
  dir.create(raw_data_dir)
}
setwd("raw_data_dir/")
getwd()
# get raw files
anno_AE <- getAE("E-MTAB-2594", path = raw_data_dir, type = "raw")

data.rma = rma(data)
# get SDRF
sdrf_location <- file.path(raw_data_dir, "E-MTAB-2594.sdrf.txt")
SDRF <- read.delim(sdrf_location)
rownames(SDRF) <- SDRF$Array.Data.File
SDRF <- AnnotatedDataFrame(SDRF)

#### create the Expression Set object (raw_data)
raw_data <- oligo::read.celfiles(filenames = file.path("../",
                                                       SDRF$Array.Data.File),
                                 verbose = FALSE, phenoData = SDRF)


Probes=read.csv("../../annotation_file.csv",header=T)
data.rma.genename<-rma(raw_data)
df0t = as.data.frame(data.rma.genename@assayData[["exprs"]]) #extract the expression data with samples to a  transposed Data frame
write.csv(df0t, "df0t.csv")

df0t[1,1:2]
rownames(df0t)
Probes$probeset_id

probeset_id <- rownames(df0t)
df0t<- cbind(probeset_id, df0t)
rownames(Probes)= Probes$probeset_id
 
dim(df0t)
dim(Probes)
gene_name_df=Probes[,c("probeset_id","gene_name")]
rownames(df0t)= Probes$gene_name[match(rownames(df0t),Probes$probeset_id)]
mm <- merge(df0t,gene_name_df,by="probeset_id",all.x=T)
write.csv(mm, "mm.csv")
data = cbind(mm$probeset_id,mm$gene_name, mm)
data=data[,-3]
write.csv(data, "data.csv")
colnames(data)
colnames(data)[1]="probeset_id"
colnames(data)[2]="gene_name"  ### renaming column 2nd to gene_name
############################# how we have the data file with probe_id gene_name and samples expressions #############


data[1:5,]
raw_data@featureData
getwd()
columns(hugene10sttranscriptcluster.db)
keys= head(keys(hugene10sttranscriptcluster.db))
select(hugene10sttranscriptcluster.db, keys=keys, columns = c("ACCNUM","PROBEID","ENTREZID","PMID",""))

```
