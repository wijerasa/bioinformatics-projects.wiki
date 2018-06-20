
This document is a guide to do the downstream analysis of 16s Microbiome data analysis.
Following packages are used to do the data analysis. Please follow the documentation of each package for more details. 
 
 - [Phyloseq](https://joey711.github.io/phyloseq/)
 - [metagenomeSeq](https://bioconductor.org/packages/release/bioc/html/metagenomeSeq.html)
 


***

### Required R Libraries

Following R libraries are needed to complete this Pipeline and make all the libraries are properly installed.

```r
library('phyloseq')
library("DESeq2")
library("ggplot2")
library('gridExtra')
library('msa')
#library('dada2')
library('scales')
library("RColorBrewer") 
library('plyr')
library("colorspace")
require('gdata')
library('ClassDiscovery')
library('reshape2')
library('metagenomeSeq')
library('biomformat')
library('gss')
```

### Loading Qiime meta data to Phyloseq library



Now loading "biom" file to Phyloseq library
```{r  parameters}


biom_file<-"otu_table_mc10_w_tax.biom"
mapping_file<-"161108_batch_mod_corrected.txt"
treefilename<-"rep_set.tre"

```