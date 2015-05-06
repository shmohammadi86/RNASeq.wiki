# Expression quantification/ count normalization

> In terms of normalization, read coverage generally provides a rather robust measure for comparing different genomic regions within the same sample. Exceptions to this are generally a result of alignment problems in repetitive or duplicative regions.

## Counting reads 

## Making a counts matrix using HTSeq

### Copied From the NGS workshop

Sort BAM files
--------------------------------------------------------------------------------

Use [SAMtools] to sort the BAM files __by read names__ 

    samtools sort -n f021_case_tophat_out/accepted_hits.bam g031_case_sorted_n
    samtools sort -n f022_case_tophat_out/accepted_hits.bam g032_case_sorted_n
    samtools sort -n f023_case_tophat_out/accepted_hits.bam g033_case_sorted_n

    samtools sort -n f024_cont_tophat_out/accepted_hits.bam g034_cont_sorted_n
    samtools sort -n f025_cont_tophat_out/accepted_hits.bam g035_cont_sorted_n
    samtools sort -n f026_cont_tophat_out/accepted_hits.bam g036_cont_sorted_n

This arrangement mode is required by [htseq-count].

You can see how the reads are sorted by name (ie. by pairs) in the BAM file.

    samtools view g031_case_sorted_n.bam | head 

an find the original reads in the fastq file

    grep -A 1 ENST00000270112_43591_43135_1_0_0_0_2:0:0_1:0:0_10 f011_case_read1.fastq
    grep -A 1 ENST00000270112_43591_43135_1_0_0_0_2:0:0_1:0:0_10 f011_case_read2.fastq

- What does the `-A 1` option does?
- Where the two reads named exactly the same in the original files?


This arrangement of the BAM files by names is needed to use [htseq-count] but
is not suitable to use other tools like [IGV] for instance.
Thus sometimes we will need to use two different BAM files per sample, with a different arrangement each.

Use [SAMtools] to sort the BAM files __by chromosome position__ (standard/default sorting)

    samtools sort f021_case_tophat_out/accepted_hits.bam g031_case_sorted
    samtools sort f022_case_tophat_out/accepted_hits.bam g032_case_sorted
    samtools sort f023_case_tophat_out/accepted_hits.bam g033_case_sorted

    samtools sort f024_cont_tophat_out/accepted_hits.bam g034_cont_sorted
    samtools sort f025_cont_tophat_out/accepted_hits.bam g035_cont_sorted
    samtools sort f026_cont_tophat_out/accepted_hits.bam g036_cont_sorted

And index them (this step is needed by the IGV)

    samtools index g031_case_sorted.bam
    samtools index g032_case_sorted.bam
    samtools index g033_case_sorted.bam

    samtools index g034_cont_sorted.bam
    samtools index g035_cont_sorted.bam
    samtools index g036_cont_sorted.bam


Now we can use [htseq-count] to compute read counts for each sample at __gene_ level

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

Use [IGV] to visualize the alignments and explore how the the number of counts is computed.
(remember to load the BAM files sorted by chromosome position in the IGV)

Explore the gene "ENSG00000141959" in sample "1_case" for instance.

- Which is the count number assigned to this gene by `htseq-count` at a _gene_ level?
- And at a _exon_ level?
- Why are there this differences? (expand the GTF track to see the different transcripts and exons)
- How are paired reads accounted for?
- in both cases, _gene_ or _exon_ level, counts are reported at __gene__ level.
  Can you find a way to report counts at _exon_ level? (read the help of `htseq-count`)
  <!-- htseq-count --format=bam --stranded=no --type=exon --idattr=exon_id g031_case_sorted_n.bam f005_chr21_genome_annotation.gtf | head -->

### Sort the bam files

```
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t21rep1/t21rep1.bam t21rep1_sorted
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t21rep2/t21rep2.bam t21rep2_sorted
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t21rep3/t21rep3.bam t21rep3_sorted
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t7rep1/t7rep1.bam t7rep1_sorted
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t7rep2/t7rep2.bam t7rep2_sorted
./tools/samtools/samtools-1.2/samtools sort -n ./datasets/intermediateFiles/tophat/t7rep3/t7rep3.bam t7rep3_sorted
```
Now count using HTSeq:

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

## Normalizing counts to report FPKM/ RPKM

> The popular reads per kilobase per million mapped reads (RPKM)
measure takes care of normalizing for the two most obvious
factors affecting the raw number of reads per gene, transcript,
or exon: the total number of reads produced and
their length [39]. The RPKM measure is simple and
straightforward, but does not fully solve the betweensample
normalization issue. More subtle biases, resulting
from variations in transcript length distribution in the
sample, coverage dependence on local sequence due to
GC content, priming and other biases, and variability in
mappability of different regions were detected

http://www.cell.com/trends/genetics/pdf/S0168-9525(13)00089-9.pdf


## Computing probability of expression in a given sample 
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