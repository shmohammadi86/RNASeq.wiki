# Read alignment

## Overview of available methods 

There are various methods for aligning short reads to a reference genome, depending on the experimental setting, speed, and required sensitivity. The following table summarizes the most widely used tools and their pros/cons:


Method | Read type | Pros | Cons
--- | --- | --- | ---
[BWA](http://bio-bwa.sourceforge.net/) | DNA | Sensitivity | Slower than bowtie, no big INDELS
[Bowtie& Bowtie 2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) | DNA  | Speed | Less sensitive than BWA, no big INDELS
[TopHat](http://tophat.cbcb.umd.edu) | RNA | Standard method | 1. It uses Bowtie2 to align reads, so it is not very sensitive, usually maps 75% of reads 2. Not ready for long reads (>150bp), mapping decrease to below 50% Poor performance, can take several hours to map 3. Big memory footprint and a lot of disk used 4. Mapping fall down with mismatches, INDELS and longer reads
[HPG-Aligner](http://wiki.opencb.org/projects/hpg/doku.php?id=aligner:downloads ) | RNA/DNA | Better sensitivity, longer reads, various HPC implementations (multicore, SSE, GPUs), only one execution is needed to generate the BAM output file (saves disk) | Still under development (unstable code)

Among these tools, TopHat/Bowtie has been used extensively and been chosen for the rest of this workshop. However, it is worth mentioning that HGP-Aligner, which is part of the Open-source software for Computational Biology (OpenCB) movement shows promising results, both in terms of speed and alignment quality, but is still in heavy development phase and thus has been not used here.


## Preparing an indexed reference genome
The first step in using any alignment method is to prepare an *index* for the reference genome under study. While traditional sequence alignment methods such as the **Smith-Waterman (SW) algorithm** and **BLAST** have been traditionally used to align DNA/protein sequences to find functional orthologs, they are poor choices for aligning large number of short reads to a reference genome, both due to memory requirements as well as the alignment speed. As such, new data structures have been specifically developed for this task. **Burrows-Wheeler Transform (BWT)** algorithm is one such alternative which has much faster speed than BLAST, but has lower sensitivity. **Suffix Arrays (SA) algorithm** is another alternative which has higher performance than BWT, but has higher memory requirements. When we *index* a reference genome, depending on the aligner, it typically constructs one of these two datastructures and store it in a format that is proper for its internal use. Here, we focus on preparing an indexed genome to be use by TopHat/Bowtie. There are two main options in this case: (i) if we are studying a widely used species, we can directly download a pre-built index and use it, (ii) if we are studying a new species, or if we are only interested in a subset of its genome, we can build an indexed genome from scratch. Both of these methods are describe here.
 
### Installing a pre-built index
All pre-built package directly from the [Bowtie FTP website](ftp://ftp.ccb.jhu.edu/pub/data/bowtie_indexes/). These packages are in compressed and available in *.zip format. You can choose which reference genome (Ensembl, NCBI, or UCSC) we are interested in. For example, you can download the indexed human genome based on Ensembl from ftp://ftp.ccb.jhu.edu/pub/data/bowtie_indexes/GRCh38_no_alt.zip, while the index using USCS genome is available for download from: ftp://ftp.ccb.jhu.edu/pub/data/bowtie_indexes/hg19.ebwt.zip.

Alternatively, you can download the set of genome sequence indexes provided by Illumina for the RNA-Seq user community. A short list of these indices for Bowtie is summarized in [iGenomes](http://ccb.jhu.edu/software/tophat/igenomes.shtml).


### Building a new index from scratch
To build an indexed reference genome from scratch, we need two steps: (i) to download the genome in FASTA format, and (ii) to use bowtie-build command to index the genome. Here are more details to follow.

#### Downloading the reference genome
There are three main sources which you can download reference genomes from: (i) Ensembl, (ii) NCBI, and (iii) UCSC. The choice of which is yours, but here we focus on the genomes downloaded from Ensembl. All different releases for various species are accessible from the [Ensembl FTP website](ftp://ftp.ensembl.org/pub). For the latest FASTA version of the human genome (DNA), you can directly access it from [latest human genome](ftp://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/). For  working with the **whole** reference genome based on the GRCh38, you can download [whole human genome](ftp://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz). However, the datasets we will analyze in this workshop are sampled from chromosome 21, and we can directly download it from [human chromosome 21](ftp://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz). For simplicity of use, we have also provided the ready for use FASTA file in the [dataset/ngscourse.org/f000_chr21_ref_genome_sequence.fa](https://github.com/shmohammadi86/RNASeq/blob/master/datasets/ngscourse.org/f000_chr21_ref_genome_sequence.fa) directory of this repository.


#### Indexing the reference genome (bowtie)
To index a reference genome in FASTA format, we will use the *bowtie2-build* command. Make sure you have bowtie binary files in your search paths before running any of the commands here. Then, go to the folder containing the genome to index the genome as follows (assuming you are already in the root folder of this repository):

```
cd dataset/ngscouse.org 
mkdir index
bowtie2-build f000_chr21_ref_genome_sequence.fa index/f000_chr21_ref_genome_sequence
```

Or if you want to directly index the genome from Ensembl, use the following commands in bash:

```
cd dataset/ngscouse.org 
mkdir index
wget ftp://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz
gunzip Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz
bowtie2-build Homo_sapiens.GRCh38.dna.chromosome.21.fa index/Homo_sapiens.GRCh37.75.dna.chromosome.21
```
The bowtie2-build command will read the FASTA file(s) given as the first argument (separated by comma if more than one), create some *.bt2 files and store them in the index folder that we just created, and prefix them according to the parameter passed to it after the output folder path.

**NOTE:** The index must created only once, it will be used for all the different alignments with Bowtie2.



## Aligning reads (tophat)

### Inspecting FastQ files

All FastQ files for this dataset are stored in the *reads* sub-folder. The overall structure of FastQ file is as follows:

```
# Counts the number of lines
echo Count of lines: `wc -l reads/f011_case_read1.fastq`

# show first 3 reads and their quality scores
head -n 12 reads/f011_case_read1.fastq

# show only the first 3 reads (no meta-data)
head -n 12 reads/f011_case_read1.fastq | awk ' NR % 4 == 2 { print; }'
 
# compute the average length of the reads
awk ' NR % 4 == 2 { thislen=length($0); totlen+=thislen } END { printf("average read length: %d bases \n", 4*totlen/NR); }' reads/f011_case_read1.fastq
```

Output of 1st command:
> Count of lines: 40000 reads/f011_case_read1.fastq

Output of 2nd command:
>@ENST00000286800_14324_14637_0_1_0_0_1:0:0_1:0:0_0/1
AGGAAAAAAAAAAGGTCCATGCATGATTTTCATGCTATCTGCCACCGCCGATGAAACAAAACAGTCCTCTCGTTCAAAGGGATGGACACGTCTTACGTAG
+
2222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222
@ENST00000286800_45430_45069_1_0_0_0_1:0:0_5:0:0_1/1
CATATACTCTCAAGGGGAAGGCCAACTTGCTTCAGACTTGTTCATACACAGTGGGTGGTGGCTGCCCACATTAGCTAGACAAGCCCTGCACTAGGCTCAG
+
2222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222
@ENST00000286800_1282_901_1_0_0_0_3:0:0_0:1:0_2/1
CACTTGACAGAAACATAGGTTACACAACAATACAAGAATCACTACGCCAAACTCACCCTGCTCCAAGCTGACTCACCGGGAGCCTTTCTTCCCTAAGCTT
+
2222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222

Output of 3rd command:
> AGGAAAAAAAAAAGGTCCATGCATGATTTTCATGCTATCTGCCACCGCCGATGAAACAAAACAGTCCTCTCGTTCAAAGGGATGGACACGTCTTACGTAG
CATATACTCTCAAGGGGAAGGCCAACTTGCTTCAGACTTGTTCATACACAGTGGGTGGTGGCTGCCCACATTAGCTAGACAAGCCCTGCACTAGGCTCAG
CACTTGACAGAAACATAGGTTACACAACAATACAAGAATCACTACGCCAAACTCACCCTGCTCCAAGCTGACTCACCGGGAGCCTTTCTTCCCTAAGCTT

Output of 4th command:
> awk ' NR % 4 == 2 { thislen=length($0); totlen+=thislen } END { printf("average read length: %d bases \n", 4*totlen/NR); }' reads/f011_case_read1.fastq


### Aligning paired-end reads

```
mkdir tophat

# Align case reads
tophat2 -r 300 -o tophat/f021_case_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f011_case_read1.fastq reads/f011_case_read2.fastq
tophat2 -r 300 -o tophat/f022_case_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f012_case_read1.fastq reads/f012_case_read2.fastq
tophat2 -r 300 -o tophat/f023_case_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f013_case_read1.fastq reads/f013_case_read2.fastq

# Align control reads
tophat2 -r 300 -o tophat/f024_cont_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f014_cont_read1.fastq reads/f014_cont_read2.fastq
tophat2 -r 300 -o tophat/f025_cont_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f015_cont_read1.fastq reads/f015_cont_read2.fastq
tophat2 -r 300 -o tophat/f026_cont_tophat_out   index/f000_chr21_ref_genome_sequence   reads/f016_cont_read1.fastq reads/f016_cont_read2.fastq
```

__REMARK:__ For __paired end__ samples the left and the right files have to be separated using an __space__. If separated by a __coma__, tophat understands the two files contain reads form the same sample sequenced in a __single end__ protocol.

Among different provided options, *-r* option defines the mate-inner-dist and is used for pair-end reads. It is set based on the experimental setting provided. *-o* option provides the output path for the TopHat results. There are additional parameters that could be passed to the TopHat to optimize its performance:

> * -G: supply GFF with transcript model info (preferred!)

> * -g: ignore all alginments with >g matches

> * -p: number of threads to use for alignment step

> * -i/-I: min/max intron lengths

> * --segment-length: length of split reads (25 is default)



## Check mapping logs and metrics
See all the mapping logs created:

    ls –la ./tophatResults/t21rep1/logs


look at R1 mapping metrics
    cat ./tophatResults/t21rep1/logs/bowtie.left_kept_reads.log 

look at R2 mapping metrics
    cat ./tophatResults/t21rep1/logs/bowtie.right_kept_reads.log  


## Sorting BAM files
--------------------------------------------------------------------------------

Here is a good reference: http://davetang.org/wiki/tiki-index.php?page=SAMTools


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