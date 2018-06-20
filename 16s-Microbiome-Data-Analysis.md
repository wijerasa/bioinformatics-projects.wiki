# 16s Microbiome Data Analysis

This document is a guide to do the downstream analysis of 16s Microbiome data analysis.
Following packages are used to do the data analysis. Please follow the documentation of each package for more details. 
 
 - [Phyloseq](https://joey711.github.io/phyloseq/)
 - [metagenomeSeq](https://bioconductor.org/packages/release/bioc/html/metagenomeSeq.html)
 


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