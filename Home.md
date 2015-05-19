## Workshop Outline

In this workshop, we will be working through the following sections, which can also be accessed via the sidebar.

* [Getting Started](https://github.com/shmohammadi86/RNASeq/wiki/Getting-Started)
  * Download materials and get working space ready

* [Introduction to RNA-Seq](https://github.com/shmohammadi86/RNASeq/wiki/Introduction-to-RNA-Seq)

* [Quality Control of RNA-Seq Reads](https://github.com/shmohammadi86/RNASeq/wiki/Quality-Control-of-RNA-Seq-Reads)
  * Procedures for diagnosing and fixing problems in the raw sequence data
  * _Tools_: FastQC, Trimmomatic

* [Alignment of RNA-Seq Reads to Reference Genome](https://github.com/shmohammadi86/RNASeq/wiki/Alignment-of-RNA-Reads-to-Reference-Genome)
  * Map the cleaned-up sequencing reads to appropriate regions on the reference genome
  * _Tools_: Bowtie/Tophat, Samtools

* [Expression Quantification](https://github.com/shmohammadi86/RNASeq/wiki/Expression-Quantification)
  * Count the number of reads that are mapped to annotated genomic features
  * _Tools_: summarizeOverlaps() R function

* [Differential Expression Analysis](https://github.com/shmohammadi86/RNASeq/wiki/Differential-Expression-Analysis)
  * Given two groups of interest, perform statistical tests of differential expression for each genomic feature
  * _Tools_: edgeR