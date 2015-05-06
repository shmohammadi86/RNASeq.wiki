# Expression quantification/ count normalization

> In terms of normalization, read coverage generally provides a rather robust measure for comparing different genomic regions within the same sample. Exceptions to this are generally a result of alignment problems in repetitive or duplicative regions.

## Counting reads 

## Making a counts matrix using HTSeq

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