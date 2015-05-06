# Quality control of RNA-Seq reads

## Common problems and their sources

## Identifying the problems (FastQC)
FastQC provides a way to look at the quality of the dataset

run FastQC to look at the quality of the data:
```
fastqc t21rep1_1.fastq t21rep1_2.fastq t21rep2_1.fastq t21rep2_2.fastq t21rep3_1.fastq t21rep3_2.fastq t7rep1_1.fastq t7rep1_2.fastq t7rep2_1.fastq t7rep2_2.fastq t7rep3_1.fastq t7rep3_2.fastq   -outdir fastQCreports
```

FastQC was designed for DNA sequence data, not RNA.  Thus, not all the plots produced by FastQC are particularly useful for RNA-Seq datasets.  The plots I find most useful are:
* Per base sequence quality
* Per sequence quality scores
* Overrepresented sequences

Additional Tools to identify issues in RNA-Seq data:
* FASTX-Toolkit (http://hannonlab.cshl.edu/fastx_toolkit/)
* RSeQC (http://code.google.com/p/rseqc/)
* htSeqTools (http://www.bioconductor.org/packages/2.9/bioc/html/htSeqTools.html)
* RNA-SeQC (http://www.broadinstitute.org/cancer/cga/rna-seqc)

## Fixing problems (Trimmomatic)