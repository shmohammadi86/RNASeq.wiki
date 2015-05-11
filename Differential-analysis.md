# Differential Expression Analysis

In this section, we will perform differential expression analysis of RNA-seq expression profiles. 

_Input:_ count matrix
_Output:_ 

## edgeR

Clean the working space, and load the library.
``` 
rm (list = ls ())
library(edgeR)
```

Read in the count matrix file.
```
data <- read.delim("pnas_expression.txt", row.names=1, stringsAsFactors=FALSE)
head(data)
```

Specify the groups.
```
grps <- c("A","A","B","B")
```

Put the counts and other information into a DGEList object to be passed to the `edgeR` functions.
```
data <- DGEList(counts=data, group=grps)
dim(data)
```

Filter out very lowly expressed tags, keeping genes that are expressed at a reasonable
level in at least one treatment condition. Since the smallest group size is three, we keep
genes that achieve at least one count per million (cpm) in at least three samples.
```
keep <- rowSums(cpm(data)>1) >= 3
data <- data[keep,]
dim(data)
```

Recompute the library sizes.
```
data$samples$lib.size <- colSums(data$counts)
```

Compute effective library sizes using TMM normalization.
```
data <-  calcNormFactors(data)
data$samples
```

An MDS plots shows "distances" between the samples, in terms of biological coefficient of variation (BCV).
```
plotMDS(data)
```

The common dispersion estimates the overall BCV of the dataset, averaged over all genes.
```
data <- estimateCommonDisp(data, verbose=TRUE)
```

Now estimate gene-specific dispersions.
```
data <- estimateTagwiseDisp(data)
```

Compute exact genewise tests for differential expression between groups.
```
res <- exactTest (data)
```

Report the most significant genes. 
```
topTags (res)
```

Report all the significant genes. 
```
padj <- p.adjust (res$table$PValue, "BH")
touse <- padj < 0.05
table (touse)
res[touse,]$table
```

Convert BAM files to SAM format
--------------------------------------------------------------------------------

Use [samtools] to convert the BAM files to a SAM (text file) format: 

    samtools view f021_case_tophat_out/accepted_hits.bam > f031_case.sam
	samtools view f022_case_tophat_out/accepted_hits.bam > f032_case.sam
	samtools view f023_case_tophat_out/accepted_hits.bam > f033_case.sam

    samtools view f024_cont_tophat_out/accepted_hits.bam > f034_cont.sam
	samtools view f025_cont_tophat_out/accepted_hits.bam > f035_cont.sam
	samtools view f026_cont_tophat_out/accepted_hits.bam > f036_cont.sam

<!--
this step does not seem necessary any more
-->

As the alignment files are now in text format, 
we can use the Linux shell command `wc` to estimate the number of aligned reads in each sample.

    wc -l *.sam

- Why does it seem that the control samples do have more aligned reads? 
  Count also the number of reads in each sample (fastq files)
  
<!-- 
    wc -l *.fastq
-->


Differential expression using Cuffdiff
--------------------------------------------------------------------------------

Now that the alignments are done we can use `cufdiff` to perform a differential expression analysis.

In this step the software will make use of the __GTF file__ `f005_chr21_genome_annotation.gtf`. 
This file contains the annotation of the features (genes, transcripts, ...) of interest in our study. 

Compare 2 samples:
	
    cuffdiff -o f040_dif_exp_two f005_chr21_genome_annotation.gtf   f031_case.sam   f034_cont.sam

Compare several samples:

    cuffdiff -o f040_dif_exp_several f005_chr21_genome_annotation.gtf   f031_case.sam,f032_case.sam,f033_case.sam   f034_cont.sam,f035_cont.sam,f036_cont.sam

