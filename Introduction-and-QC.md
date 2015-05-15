
***
#Introduction

##The Central Dogma of Molecular Biology
![](http://www.biology.arizona.edu/molecular_bio/problem_sets/mol_genetics_of_eukaryotes/graphics/13t.gif)

http://www.biology.arizona.edu/
##RNA-Seq
-High-throughput sequencing of RNA

-Objectives:
* _de novo_ transcriptome assembly
* differential gene expression analysis
* characterize alternative splicing


###Protocol
1. Isolate and purify RNA
1. Assess the purity and yield of RNA
1. Enrich target RNAs (such as through polyA selection, size selection, or removal or non-target sequences through hybridization to probes)
2. Fragmentation and cDNA synthesis (it is also possible to fragment cDNA instead of RNA, though most protocols call for fragmentation of RNA)
3. Amplification and ligation of adapters
4. Sequencing
5. Data Analysis (such as quality control, read alignment to a reference genome, transcript quantification, differential expression analysis, etc.)
                                   

***
Generic protocol to sequence mRNAs:

<p align="center">
  <img src="http://cmb.molgen.mpg.de/2ndGenerationSequencing/Solas/images/RNA-Seq.gif" />
</p>


http://cmb.molgen.mpg.de/2ndGenerationSequencing/Solas/RNA-seq.html
***

# Quality control of RNA-Seq reads

##FastQ Format
* A text-based format used for storing sequence data along with quality scores.
* Consists of 4 lines per sequence:

1. '@' character, followed by sequence ID and possibly a sequence description

2. Nucleotide sequence

3. '+' character, sometimes followed by sequence ID and description

4. Quality values corresponding to each nucleotide in line 2, encoded in ASCII format

FastQ format example:

```
@Seq_ID
GGGGAATCCGACTGTTTAATTAAAACAAAGCATTGCGATGGTCCCTGCGGATGCTAACGCAATGTGATTTCTGCC
+
HHGHHHHHGHEGGGFBHHHFFGD>BGEGGGHBHHHHHHHDBBB>>@3@@ABBCBEBABFBB@B@>=@########
```


###Quality Scores
The Illumina sequencer records a quality score for the fluorescence of each base.  Quality (Phred) scores give the base-calling error probabilities

![](http://upload.wikimedia.org/math/5/7/4/57446e5cfc3efb3788ec8fb7cc4f9f16.png)

![](http://upload.wikimedia.org/math/9/b/8/9b81bbe1abc9e35158072bbe82130b9c.png)

p = the probability of an erroneous base call

http://en.wikipedia.org/wiki/FASTQ_format

## Common problems and their sources

###Technical Variation 
Technical variation in RNA-Seq experiments can come from many different sources, such as differences in RNA yield and quality, flow cell/lane effects, and library preparation batch effects.  To minimize effects of technical error, samples should be randomized, RNA carefully checked to determine quality, and samples should be diluted to equivalent concentrations.  Samples should be multiplexed and pooled in lanes, thus either all samples should be present in each lane.  If the experiment involves too many samples to do this, a blocked design should be used [(Auer and Doerge, 2010)](http://www.ncbi.nlm.nih.gov/pubmed/20439781).

###Adapter Contamination
Adapters are used in NGS to allow for indexing/barcoding (allows for multiplexing), for PCR amplification of adapter-ligated DNA, and to allow DNA fragments to bind to the flow cell for sequencing.  Shorter DNA inserts can lead to sequencing of adapters.  This is especially common when sequencing small RNAs, in which the reads sequenced are longer than the RNAs, leading to the sequencing of parts of the adapters.
To identify adapter contamination:
* Look at the overrepresented sequences in FastQC
* Use the command grep to search for adapters: search for adapters sequences as well as the reverse complements, complements, and reverse sequences.  Adapters may not be complete, so also search for the beginning as well as the end of these sequences.  TruSeq2 adapter sequences are generally used in GAII machines and TruSeq3 adapter sequences are used by HiSeq and
MiSeq machines, however some researchers specify their own adapters.  

Example using the TruSeq Universal Adapter:
```
grep AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq | wc -l
```

To address adapter contamination issues:
* [cutadapt](http://journal.embnet.org/index.php/embnetjournal/article/view/200/479) - a tool developed for removal of adapter contamination from NGS data.  Can also remove low quality ends of reads.
* [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) - Trimmomatic performs a number of trimming and data pre-processing tasks.  Trimmomatic will be briefly covered below.

Trimmomatic and cutadapt perform nearly identically in terms of sensitivity, however Trimmomatic is much faster.  For colorspace data, one must use cutadapt.

###Poor Read Quality
Before alignment of reads to a reference and quantification of reads can begin, we must remove poorly identified bases from our reads.  The base quality often drops towards the end of reads.  This is due to errors accumulating as sequencing by synthesis is performed along the length of the reads.  In sequencing by synthesis, many identical molecules are sequenced at the same time in a step-wise, synchronous manner, and the 'average' signal is obtained for each cluster of identical molecules.    At each step in the process, error is possible and by the time one gets to the end of the reads desynchronization many times occurs, leading greater difficulty in identifying bases at the ends of the reads [(Fuller el al, 2009)](http://arep.med.harvard.edu/pdf/Fuller_09.pdf).


#### Identifying problems (FastQC)
[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) provides a way to look at the quality of the dataset.

FastQC was designed for DNA sequence data, not RNA.  Thus, not all the plots produced by FastQC are particularly useful for RNA-Seq datasets.  The plots I find most useful are:
* Per base sequence quality - allows you to determine whether data should be trimmed

Good Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodPerBaseSeqQuality.png)

Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadPerBaseSeqQuality.png)

* Per sequence quality scores - allows you to look at overall quality of the reads

Good Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodPerSequenceQualityScores.png)

Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadPerSequenceQualityScores.png)

* Overrepresented sequences - allows you to look for adapter contamination

Good Quality Data:

![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodOverrepresentedSeqs.png)

Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadOverrepresentedSeqs.png)

[Example of FastQC report from good data](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/good_sequence_short_fastqc.html#M1)

[Example of FastQC report from bad data](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/bad_sequence_fastqc.html)

Run this from scripts/QC folder: 

```
cd /"Temporary Files"/RNASeq/scripts/QC
mkdir f020_res_fastqc
fastqc -o f020_res_fastqc /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_2.fastq
````

This dataset does not appear to need trimming, however it is still not a bad idea to perform trimming and to remove short sequences.  There are some overrepresented sequences, however these do not match to the known adapter sequences.  


Additional Tools to identify issues in RNA-Seq data:

* [FastX-Toolkit](http://hannonlab.cshl.edu/fastx_toolkit/) - A collection of tools for pre-processing and summarizing FASTA/FASTQ files; very fast.  Tools include a FASTQ to FASTA converter, tools to summarize quality data and nucleotide distribution, trimming capabilities, and a barcode splitter.
* [RSeQC](http://code.google.com/p/rseqc/) - Tools to analyze RNA-Seq experiments in various ways: sequence quality, sequencing depth, strand specificity, GC bias, read distribution over the genome structure and coverage uniformity.  With the use of R, visualization of results can be performed by genome browsers like UCSC, IGB and IGV. 
* [htSeqTools](http://www.bioconductor.org/packages/2.9/bioc/html/htSeqTools.html) - Bioconductor package for preprocessing data. Allows for visualization of sample correlations, removal of over-amplification artifacts, visualization of coverage profiles, and to identify genomic regions with a large accumulation of reads.
* [RNA-SeQC](http://www.broadinstitute.org/cancer/cga/rna-seqc) - Different from the other tools in that it provides a few kinds of quality control: read counts (such as duplicate reads, mapped reads and mapped unique reads, rRNA reads, transcript-annotated reads, strand specificity), coverage (like mean coverage, mean coefficient of variation, 5’/3’ coverage, gaps in coverage, GC bias) and expression correlation (the tool provides RPKM-based estimation of expression levels). 

#### Fixing problems (Trimmomatic)

[Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) is a program that performs a variety of trimming and filtering procedures for single-end and paried-end data.  It requires Java to run, but is fast and user-friendly.  Trimming occurs in the order which the steps are specified on the command line. Therefore, if trimming Illumina adapter sequences, put this at the front of the command (before LEADING).

Run this from scripts/QC folder::
```
mkdir TrimmomaticReads

java -jar ../../tools/Trimmomatic/trimmomatic-0.33/trimmomatic-0.33.jar PE /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_2.fastq ./TrimmomaticReads/adrenal_1_paired.fq.gz ./TrimmomaticReads/adrenal_1_unpaired.fq.gz ./TrimmomaticReads/adrenal_2_paired.fq.gz ./TrimmomaticReads/adrenal_2_unpaired.fq.gz ILLUMINACLIP:../../tools/Trimmomatic/trimmomatic-0.33/adapters/TruSeq2-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:30

gunzip TrimmomaticReads/*
```
This will perform several operations on paired-end reads:
* LEADING:3 will remove leading low quality or N bases (below quality 3)
* TRAILING:3 will remove trailing low quality or N bases (below quality 3)
* SLIDINGWINDOW:4:20 will scan the read with a 4-base wide sliding window, cutting when the average quality per base drops below 20
* MINLEN:30 will drop reads below the 30 bases long

Additional options:
* ILLUMINACLIP: \<fastaWithAdaptersEtc\>:\<seed mismatches\>:\<palindrome clip threshold\>:\<simple clip threshold\>
fastaWithAdaptersEtc: specifies the path to a fasta file containing all the adapters, PCR sequences etc.  
seedMismatches: specifies the maximum mismatch count which will still allow a full match to be performed
palindromeClipThreshold: specifies how accurate the match between the two 'adapter ligated' reads must be for PE palindrome read alignment.
simpleClipThreshold: specifies how accurate the match between any adapter etc. sequence must be against a read.
* CROP:\<length\>
length: The number of bases to keep, from the start of the read.
* HEADCROP:\<length\>
length: The number of bases to remove from the start of the read.