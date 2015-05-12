# Expression Quantification

In this section we will use the aligned reads in the sorted *bam* format from [previous module](../Alignment-of-RNA-reads-to-the-reference-genome) and count the number of reads that are mapped to annotated genomic features. These counts are affected by a number of factors that need to be taken care of before reporting an absolute expression value. Reads per kilobase per million mapped reads (RPKM), or FPKM for paired-end reads, is one such method which corrects for the two most obvious factors affecting the raw number of reads per gene, transcript:
   1. The total number of reads produced (library size)
   2. Length of genomic features

However, it does not account for other sources of bias, such as:
   1. Between sample normalization issue
   2. Variations in transcript length distribution in the sample
   3. Coverage dependence on local sequence due to GC content
   4. Priming and other experimental biases
   5. Variability in mappability of different regions

Another key challenge is the repetitive regions of the genome. It is also noteworthy that when the final goal is to perform differential analysis, raw counts should **not** be transformed into RPKM/FPKM values as this will decrease the power of statistical methods.

Finally, we will cover a new method called **SCAN/UPC** which in addition to the factors considered in RPKM, it also corrects for the biases due to GC content. Moreover, it fits a Gaussian mixture model and transforms expression values into expression probabilities in each sample, which are more appropriate for further analysis.


## Count reads overlapping with annotation features of interest


There are three main ways to count the overlap of reads with genomic features:

1. Write simple bash scripts to use **htseq-count** in the [HTSeq](http://www-huber.embl.de/HTSeq/doc/overview.html) Python package.
2. Use the [cufflinks](http://cole-trapnell-lab.github.io/cufflinks/) within the Tuxedo pipeline
3. Write and R script using the **summarizeOverlaps** function in the [GenomicRanges](http://www.bioconductor.org/packages/release/bioc/html/GenomicRanges.html) Bioconductor package.

### Counting reads with HTSeq
---------------------------------------------------------------------------

#### Copied From the NGS workshop

    htseq-count --format=bam --stranded=no --type=gene g031_case_sorted_n.bam f005_chr21_genome_annotation.gtf > h041_case.count
	htseq-count --format=bam --stranded=no --type=gene g032_case_sorted_n.bam f005_chr21_genome_annotation.gtf > h042_case.count
    htseq-count --format=bam --stranded=no --type=gene g033_case_sorted_n.bam f005_chr21_genome_annotation.gtf > h043_case.count

    htseq-count --format=bam --stranded=no --type=gene g034_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > h044_cont.count
    htseq-count --format=bam --stranded=no --type=gene g035_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > h045_cont.count
    htseq-count --format=bam --stranded=no --type=gene g036_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > h046_cont.count

or at __exon__ level (the default setting)

    htseq-count --format=bam --stranded=no --type=exon g031_case_sorted_n.bam f005_chr21_genome_annotation.gtf > g041_case.count
	htseq-count --format=bam --stranded=no --type=exon g032_case_sorted_n.bam f005_chr21_genome_annotation.gtf > g042_case.count
    htseq-count --format=bam --stranded=no --type=exon g033_case_sorted_n.bam f005_chr21_genome_annotation.gtf > g043_case.count

    htseq-count --format=bam --stranded=no --type=exon g034_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > g044_cont.count
    htseq-count --format=bam --stranded=no --type=exon g035_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > g045_cont.count
    htseq-count --format=bam --stranded=no --type=exon g036_cont_sorted_n.bam f005_chr21_genome_annotation.gtf > g046_cont.count


Observe the structure of the "count" files. 

    head h041_case.count 
    tail h041_case.count 

Compare the __gene__ and the __exon__ level computations.

    head h041_case.count
    head g041_case.count 


Can you find a way to report counts at _exon_ level? (read the help of `htseq-count`)
  <!-- htseq-count --format=bam --stranded=no --type=exon --idattr=exon_id g031_case_sorted_n.bam f005_chr21_genome_annotation.gtf | head -->


After sorting bam files by name, you can count using HTSeq:

```
htseq-count -q -m union -s no -t exon -i gene_id t21rep1.sam Mus_chr19.gtf > t21rep1.counts
```

Show to make sure it's okay:

```
head –n 30 t21rep1.counts
tail –n 10 t21rep1.counts
```

The following commands generate the combined matrix

```
echo -e "Genes\tt7r1\tt7r2\tt7r3\tt21r1\tt21r2\tt21r3" > matrix.part1
paste t7rep*.counts t21rep*.counts > matrix.part2 cut -f 1,2,4,6,8,10,12 matrix.part2 > matrix.part3 cat matrix.part1 matrix.part3 > counts_matrix.txt
```

The complete matrix is counts_matrix.txt 

```
head counts_matrix.txt // View the top of the matrix wc –l counts_matrix.txt
```

Count number of lines in file.971 lines are present

Remove last 5 lines of HTSeq statistics information from the file

```
sed ‘967,971d’ < counts_matrix.txt > counts_matrix_final.txt
```


### Counting reads using Tuxedo pipeline (CuffQuant/CuffNorm)
-------------------------------------------------------------

![Tuxedo pipeline](http://cole-trapnell-lab.github.io/cufflinks/images/tuxedo_workflow.png)

Output table format:

Column | Column name | Example | Description
--- | --- | --- | --- 
1 | Tested id |  XLOC_000001 | A unique identifier describing the transcipt, gene, primary transcript, or CDS being tested
2 | gene id |  XLOC_000001 | A unique identifier describing the transcipt, gene, primary transcript, or CDS being tested
3 | gene | Lypla1 | The gene_name(s) or gene_id(s) being tested
4 | locus | chr1:4797771-4835363 | Genomic coordinates for easy browsing to the genes or transcripts being tested.
5 | sample 1 | Liver | Label (or number if no labels provided) of the first sample being tested 
6 | sample 2 | Brain | Label (or number if no labels provided) of the second sample being tested
7 | Test status | NOTEST | Can be one of OK (test successful), NOTEST (not enough alignments for testing), LOWDATA (too complex or shallowly sequenced), HIDATA (too many fragments in locus), or FAIL, when an ill-conditioned covariance matrix or other numerical exception prevents testing. 
8 | FPKMx | 8.01089 | FPKM of the gene in sample x
9 | FPKMy | 8.551545 | FPKM of the gene in sample y 
10 | log2(y/x) | 0.06531 | The (base 2) log of the fold change y/x
11 | test stat | 0.860902 |The value of the test statistic used to compute significance of the observed change in FPKM 
12 | p value | 0.389292 | The uncorrected p-value of the test statistic
13 | q value | 0.985216 | The FDR-adjusted p-value of the test statistic 14 significant no Can be either "yes" or "no", depending on whether p is greater then the FDR after Benjamini-Hochberg correction for multiple-testing



### Counting reads with summarizeOverlaps
---------------------------------------------------------------------------
#### Counting modes

** Should we move this to a higher-level? Does it apply to all methods and helps in assessing their differences? **

Three "modes" of counting are provided to resolve reads that overlap multiple features:
* "Union"
* "IntersectionStrict"
* "IntersectionNotEmpty"

The following figure illustrates the effect of these three modes.

![](http://www-huber.embl.de/users/anders/HTSeq/doc/_images/count_modes.png)

http://www.bioconductor.org/packages/release/bioc/vignettes/GenomicAlignments/inst/doc/summarizeOverlaps.pdf
[Reference](http://www.bioconductor.org/packages/release/bioc/vignettes/GenomicAlignments/inst/doc/summarizeOverlaps.pdf)

Reads mapped to a genome can be counted with `summarizeOverlaps` function in the GenomicRanges R package. Reads are counted only once; there is no double-counting. 


#### Workflow

Load `GenomicFeatures` package, which contains genomic locations of desired features (transcripts, exons, genes, etc.). Extract transcript database information from GTF file. 
```
source("http://bioconductor.org/biocLite.R")
biocLite("GenomicFeatures")
library(GenomicFeatures)
txdb <- makeTxDbFromGFF(file="file.gtf", format="gtf")
```

Another way to extract the transcript database information, using a TxDb package specific to the organism. 
```
source("http://bioconductor.org/biocLite.R")
biocLite("TxDb.Mmusculus.UCSC.mm9.knownGene")
library(TxDb.Mmusculus.UCSC.mm9.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
```

Load `GenomicRanges` package for read-counting using the `summarizeOverlaps` function. 
```
source("http://bioconductor.org/biocLite.R")
biocLite("GenomicRanges")
library(GenomicRanges)
```

Define the features, which can be exons, transcripts, genes or any region of interest. In this case, our features are genes.  
```
eByg <- exonsBy(txdb, by="gene")
```

Create list of .bam files to work with. 
```
bamdir <- "pathToBAMFiles"
bamfiles  <- list.files(bamdir, ".bam$", full=TRUE)
names(bamfiles) <- sub("\\..*", "", basename(bamfiles)) 
fl = bamfiles[1]
aln <- readGappedAlignments(fl)   
```

Count reads mapping to genes. 
```
genehits <- summarizeOverlaps(features=eByg, reads=aln, mode="Union")
counts <- assays(genehits)$counts
```

----




## Going on step further: assigning probability of expression in a given sample 
-------------------------------------------------------------------------------

UPC_RNASeq can correct for the GC content and length of each genomic region. Users
who wish to perform this correction must provide an annotation file. This tab-separated
file should contain a row for each genomic region. The first column should contain
a unique identifier that corresponds to identifiers from the read-count input file. The
second column should indicate the length of the genomic region. And the third column
should specify the number of G or C bases in the region.

```
AAB 1767 640
AAC 654 333
AAD 4644 2039
AAE 2629 1011
```

Alternatively, annotation files can be generated via the ParseMetaFromGtfFile function.
This function parses gene length and GC information from GTF files (see http:
//uswest.ensembl.org/info/website/upload/gff.html), which are used commonly
for RNA-Seq analyses.

``` R
source("http://bioconductor.org/biocLite.R")
biocLite("SCAN.UPC")
library(SCAN.UPC)
p_vec = UPC_RNASeq("ReadCounts.txt", "Annotation.txt") 
```