In this section, we will perform quality control on *fastq* files containing raw sequence data; this is the starting point for any RNA-seq data analysis. Examples are demonstrated using truncated adrenal and brain tissue samples. The datasets are paired-end 50bp reads from a region on chromosome 19 (chr19:3000000:3500000) ([more info on dataset](https://usegalaxy.org/u/jeremy/p/galaxy-rna-seq-analysis-exercise)). 

* [FastQ format](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#fastq-format)
  * [Quality scores](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#quality-scores)
* [Common problems and their sources](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#common-problems-and-their-sources)
  * [Technical variation](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#technical-variation)
  * [Adapter contamination](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#adapter-contamination)
  * [Poor read quality](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#poor-read-quality)
* [FastQC for identifying problems](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#fastqc-for-identifying-problems)
* [Trimmomatic for fixing problems](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads#trimmomatic-for-fixing-problems)

##FastQ Format

FastQ is a text-based format used for storing sequence data along with quality scores. Files consist of 4 lines per sequence:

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

#### Quality scores
The Illumina sequencer records a quality score for the fluorescence of each base.  Quality (Phred) scores give the base-calling error probabilities:

![](http://upload.wikimedia.org/math/5/7/4/57446e5cfc3efb3788ec8fb7cc4f9f16.png)

![](http://upload.wikimedia.org/math/9/b/8/9b81bbe1abc9e35158072bbe82130b9c.png)

where *p* is the probability of an erroneous base call.

http://en.wikipedia.org/wiki/FASTQ_format

## Common Problems and Their Sources

####Technical variation 
Technical variation in RNA-Seq experiments can come from many different sources, such as 
* differences in RNA yield and quality
* flow cell/lane effects
* library preparation batch effects.

To minimize effects of technical error, samples should be randomized, RNA carefully checked to determine quality, and samples diluted to equivalent concentrations.  

Samples should be multiplexed and pooled in lanes, so that all samples are present in each lane.  If the experiment involves too many samples to do this, a blocked design should be used [(Auer and Doerge, 2010)](http://www.ncbi.nlm.nih.gov/pubmed/20439781).

####Adapter contamination

Adapters are used in NGS to allow for 
* indexing/barcoding (i.e. multiplexing)
* PCR amplification of adapter-ligated DNA
* binding of DNA fragments to the flow cell for sequencing.

One potential problem is the accidental sequencing of parts of the adapters. This is especially common when sequencing small RNAs, in which the reads sequenced are longer than the RNAs.

To identify whether adapter contamination has occurred:
* Look at the overrepresented sequences in FastQC
* Use the command `grep` to search for adapters sequences as well as the reverse complements, complements, and reverse sequences.  
* Adapters may not be complete, so also search for the beginning as well as the end of these sequences.  

TruSeq2 adapter sequences are generally used in GAII machines and TruSeq3 adapter sequences are used by HiSeq and MiSeq machines, however some researchers specify their own adapters.  

Example of how to identify adapter contamination using the TruSeq universal adapter sequence:
```
grep AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq | wc -l
```

There are a few tools that address adapter contamination issues:
* [cutadapt](http://journal.embnet.org/index.php/embnetjournal/article/view/200/479) - a tool developed for removal of adapter contamination from NGS data.  It can also remove low quality ends of reads.
* [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) - performs a number of trimming and data pre-processing tasks.  The use of Trimmomatic will be briefly demonstrated below.

Trimmomatic and cutadapt perform nearly identically in terms of sensitivity, however Trimmomatic is much faster.  For colorspace data, one must use cutadapt.

####Poor read quality
Before alignment of reads to a reference and quantification of reads can begin, we must remove poorly identified bases from our reads.  The base quality often drops towards the end of reads.  This is due to errors accumulating as sequencing by synthesis is performed along the length of the reads.  

In sequencing by synthesis, many identical molecules are sequenced at the same time in a step-wise, synchronous manner, and the 'average' signal is obtained for each cluster of identical molecules.  Error is possible at each step in the process and by the time end of the reads is reached, desynchronization has potentially occurred many times. This leads to greater difficulty in identifying bases at the ends of the reads, prompting the need to trim the ends of reads as a means of quality control [(Fuller el al, 2009)](http://arep.med.harvard.edu/pdf/Fuller_09.pdf).

## FASTQC for Identifying Problems

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) is a tool that allows the user to look at the quality of the dataset.

[Example of FastQC report from good data](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/good_sequence_short_fastqc.html#M1)

[Example of FastQC report from bad data](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/bad_sequence_fastqc.html)

FastQC was designed for DNA sequence data, not RNA.  Thus, not all the plots produced in a FastQC report are particularly useful for RNA-Seq datasets.  The plots that many find most useful are shown below. 

#### Per-base sequence quality plots

These plots allow the user to determine whether data should be trimmed.

* Good Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodPerBaseSeqQuality.png)

* Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadPerBaseSeqQuality.png)

#### Per-sequence quality scores

These plots allow the user to look at overall quality of the reads.

* Good Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodPerSequenceQualityScores.png)

* Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadPerSequenceQualityScores.png)

#### Overrepresented sequence tables

These tables allow the user to look for adapter contamination.

* Good Quality Data:

![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/GoodOverrepresentedSeqs.png)

* Bad Quality Data:
![Pic description](https://github.com/shmohammadi86/RNASeq/blob/master/slides/QC/figures/BadOverrepresentedSeqs.png)

#### FastQC example 

To run FastQC on the paired-end adrenal sample, run these commands from the `scripts/QC` directory: 

```
cd /"Temporary Files"/RNASeq/scripts/QC
mkdir f020_res_fastqc
fastqc -o f020_res_fastqc /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_2.fastq
````

This dataset does not appear to need trimming, however it is still not a bad idea to perform trimming and to remove short sequences.  There are some overrepresented sequences, however these do not match to the known adapter sequences.  

## Trimmomatic for Fixing Problems

[Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) is a program that performs a variety of trimming and filtering procedures for single-end and paired-end data.  It requires Java to run, but is fast and user-friendly.  

To run Trimmomatic on the paired-end adrenal sample, run these commands from the `scripts/QC` directory:
```
mkdir TrimmomaticReads

java -jar ../../tools/Trimmomatic/trimmomatic-0.33/trimmomatic-0.33.jar PE /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_1.fastq /"Temporary Files"/RNASeq/datasets/BodyMap/adrenal_2.fastq ./TrimmomaticReads/adrenal_1_paired.fq.gz ./TrimmomaticReads/adrenal_1_unpaired.fq.gz ./TrimmomaticReads/adrenal_2_paired.fq.gz ./TrimmomaticReads/adrenal_2_unpaired.fq.gz ILLUMINACLIP:../../tools/Trimmomatic/trimmomatic-0.33/adapters/TruSeq2-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:30

gunzip TrimmomaticReads/*
```

The following options within the command perform various operations on the paired-end reads:
* `LEADING:3` will remove leading low quality or N bases (below quality 3)
* `TRAILING:3` will remove trailing low quality or N bases (below quality 3)
* `SLIDINGWINDOW:4:20` will scan the read with a 4-base wide sliding window, cutting when the average quality per base drops below 20
* `MINLEN:30` will drop reads below the 30 bases long

ILLUMINACLIP options:
ILLUMINACLIP:\<fastaWithAdaptersEtc\>:\<seed mismatches\>:\<palindrome clip
threshold\>:\<simple clip threshold\> 
* `fastaWithAdaptersEtc`: specifies the path to TruSeq2-PE.fa, a fasta file containing all the adapters, PCR sequences etc.  
* `seedMismatches`: specifies the maximum mismatch count which will still allow a full match to be performed (here we allow 2 mismatches in the 'seed' of 16 bases)
* `palindromeClipThreshold`: specifies how accurate the match between the two 'adapter ligated' reads must be for PE palindrome read alignment
* `simpleClipThreshold`: specifies how accurate the match between any adapter sequence must be against a read

Initially, short sections of each adapter ('seeds')  are tested in each possible position within the
reads. If there is a perfect or a close match,determined by the seedMismatch parameter , the entire alignment between the read and adapter is scored.  

With 'simple' trimming, each adapter sequence is tested against the reads, and if a sufficiently accurate match is detected, the read is clipped appropriately.'Palindrome' trimming is specifically designed for the case of 'reading through' a short fragment into the adapter sequence on the other end. In this approach, the appropriate adapter sequences are 'in silico ligated' onto the start of the reads, and the combined adapter+read sequences, forward and reverse are aligned. If they align in a manner which indicates 'read-through', the forward read is clipped and the reverse read dropped (since it contains no new data).

The thresholds used are a simplified log-likelihood approach. Each matching base adds just over 0.6, while each mismatch reduces the alignment score by Q/10. Therefore, a perfect match of a 12 base sequence will score just over 7, while 25 bases are needed to score 15. As such recommended values are between 7 - 15 for the simpleClipThreshold. For palindromic matches, a longer alignment is possible - therefore this threshold can be higher, in the range of 30. The 'seed mismatch' parameter is used to make alignments more efficient, specifying the maximum base mismatch count in the 'seed' (16 bases). Typical values here are 1 or 2.

Trimming occurs in the order which the steps are specified on the command line. Therefore, if trimming Illumina adapter sequences, specify that at the front of the command before the options begin (i.e. before `LEADING`).

Additional options:
* `CROP:\<length\>
length`: the number of bases to keep, from the start of the read
* `HEADCROP:\<length\>
length`: the number of bases to remove from the start of the read

## Additional Quality Control Tools

* [FastX-Toolkit](http://hannonlab.cshl.edu/fastx_toolkit/) - A collection of tools for pre-processing and summarizing FASTA/FASTQ files; very fast.  Tools include a FASTQ to FASTA converter, tools to summarize quality data and nucleotide distribution, trimming capabilities, and a barcode splitter.
* [RSeQC](http://code.google.com/p/rseqc/) - Tools to analyze RNA-Seq experiments in various ways: sequence quality, sequencing depth, strand specificity, GC bias, read distribution over the genome structure and coverage uniformity.  With the use of R, visualization of results can be performed by genome browsers like UCSC, IGB and IGV. 
* [htSeqTools](http://www.bioconductor.org/packages/2.9/bioc/html/htSeqTools.html) - Bioconductor package for preprocessing data. Allows for visualization of sample correlations, removal of over-amplification artifacts, visualization of coverage profiles, and to identify genomic regions with a large accumulation of reads.
* [RNA-SeQC](http://www.broadinstitute.org/cancer/cga/rna-seqc) - Different from the other tools in that it provides a few kinds of quality control: read counts (such as duplicate reads, mapped reads and mapped unique reads, rRNA reads, transcript-annotated reads, strand specificity), coverage (like mean coverage, mean coefficient of variation, 5’/3’ coverage, gaps in coverage, GC bias) and expression correlation (the tool provides RPKM-based estimation of expression levels). 