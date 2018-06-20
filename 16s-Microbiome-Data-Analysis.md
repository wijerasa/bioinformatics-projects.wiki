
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

```r
biom_file<-"otu_table_mc10_w_tax.biom"
mapping_file<-"161108_batch_mod_corrected.txt"
treefilename<-"rep_set.tre"
```

Now loading "biom" file to Phyloseq library

```r
biom_otu_tax<-import_biom(biom_file, treefilename=treefilename)
import_merged_biom<-import_qiime_sample_data(mapping_file)
mapping_file<-subset_samples(import_merged_biom, !IncubationDate==0) #Remove 0 day
merged_mapping_biom<-merge_phyloseq(biom_otu_tax,mapping_file)
colnames(tax_table(merged_mapping_biom))<-c("kingdom", "Phylum","Class", "Order", "Family", "Genus", "species")
```

```r
merged_mapping_biom_edit<-merged_mapping_biom
tax_table( merged_mapping_biom_edit)<-gsub("k__([[:alnum:]])","\\1",tax_table( merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("p__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("c__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("o__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("f__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("g__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("s__([[:alnum:]])","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("p__(\\[)","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("c__(\\[)","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("o__(\\[)","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("f__(\\[)","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("g__(\\[)","\\1",tax_table(merged_mapping_biom_edit))
tax_table(merged_mapping_biom_edit)<-gsub("s__(\\[)","\\1",tax_table(merged_mapping_biom_edit))

merged_mapping_biom<-merged_mapping_biom_edit
```
### Prevalence filtering

phyloseq provides useful tools for filtering, subsetting, and agglomerating taxa – a task that is often appropriate or even necessary for effective analysis of microbiome count data. In this subsection, we graphically explore the prevalence of taxa in the example dataset and demonstrate how this can be used as a filtering criterion. One of the reasons to filter in this way is to avoid spending much time analyzing taxa that were only rarely seen.

```r
prevelance_th<-2
source('prevalencefiltering.R')
merged_mapping_biom_flt_unidentified_Phylum<-prevalence_filter(merged_mapping_biom,prevelance_th)
```

### Filter entries with unidentied Phylum

```r
ggplot(merged_mapping_biom_flt_unidentified_Phylum$prevdf1, aes(TotalAbundance, Prevalence, color = Phylum)) +
  geom_hline(yintercept = merged_mapping_biom_flt_unidentified_Phylum$prev_th, alpha = 0.5, linetype = 2) +
  geom_point(size = 2, alpha = 0.7) +
  scale_y_log10() + scale_x_log10() +xlab("Total~Abundance") +facet_wrap(~ Phylum)
```
![](https://github.com/wijerasa/bioinformatics-projects/blob/master/16s/Images/prevalenceFilter.png)

### Filtering and Normalization

Please read following articles before your pcik your normalization method and the cut-off thresholds.

1. [Qiime](http://qiime.org/scripts/normalize_table.html)
2. [CSS and TSS](http://www.nature.com/nmeth/journal/v10/n12/full/nmeth.2658.html)
3. [More filtering](http://f1000research.com/articles/5-1492/v1)

If you are using "TSS" method to normalize your data and using [filtering](http://f1000research.com/articles/5-1492/v1) method describes here,please fill the following section.

#### TSS
```{r normalization}
normalization_method<-"TSS"
source('normalization_tss.R')
merged_mapping_biom_norm_tss<-normalization_filter_tss(merged_mapping_biom_flt_unidentified_Phylum$flt_b,normalization_method)
```

#### Rarefying
```r
samplesize<-500
merged_mapping_biom_norm_raref<-rarefy_even_depth(merged_mapping_biom,  sample.size = samplesize, replace=F)

```r
merged_mapping_biom_norm_raref.ord<-ordinate(merged_mapping_biom_norm_raref, "NMDS", "bray", trymax=1000)
```

```r
plot_ordination(merged_mapping_biom_norm_raref, merged_mapping_biom_norm_raref.ord, type="taxa", color="Class", title='Class')+theme(axis.text.x = element_text(angle = 90, hjust = 0.5,vjust=0.5, size=8), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background =element_rect(fill='black', colour='black'), plot.background=element_rect(fill="gray80"))
```
![](https://github.com/wijerasa/bioinformatics-projects/blob/master/16s/Images/NMDS_p1.png)

```r
plot_ordination(merged_mapping_biom_norm_raref, merged_mapping_biom_norm_raref.ord, type="sample", color="Treatment", title='Sample', label="Description")+theme(axis.text.x = element_text(angle = 90, hjust = 0.5,vjust=0.5, size=8), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background =element_rect(fill='black', colour='black'), plot.background=element_rect(fill="gray80")) +geom_point(size = 3)
```
![](https://github.com/wijerasa/bioinformatics-projects/blob/master/16s/Images/NMDS_p2.png)

### Remove Outliers
```r
merged_mapping_biom_norm_raref_OR<-subset_samples(merged_mapping_biom_norm_raref,!Description %in% c('RE22','RE23', 'RE32'))
merged_mapping_biom_norm_raref.ord_OR<-ordinate(merged_mapping_biom_norm_raref_OR, "NMDS", "bray", trymax=1000)

```

```r
plot_ordination(merged_mapping_biom_norm_raref_OR, merged_mapping_biom_norm_raref.ord_OR, type="taxa", color="Class", title='Class')+theme(axis.text.x = element_text(angle = 90, hjust = 0.5,vjust=0.5, size=8), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background =element_rect(fill='black', colour='black'), plot.background=element_rect(fill="gray80"))

```
![](https://github.com/wijerasa/bioinformatics-projects/blob/master/16s/Images/NMDS_p3.png)

```r
plot_ordination(merged_mapping_biom_norm_raref_OR,merged_mapping_biom_norm_raref.ord_OR, type="sample", color="Treatment", title='Sample')+theme(axis.text.x = element_text(angle = 90, hjust = 0.5,vjust=0.5, size=8), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background =element_rect(fill='black', colour='black'), plot.background=element_rect(fill="gray80")) +geom_point(size = 3)
ggsave(file="plot_ordination_without_Outliers.png", width=15, height=10)

```
![](https://github.com/wijerasa/bioinformatics-projects/blob/master/16s/Images/NMDS_p4.png)