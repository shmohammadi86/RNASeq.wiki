# Read alignment

## Methods overview

Method | Read type | Pros | Cons
--- | --- | --- | ---
[BWA](http://bio-bwa.sourceforge.net/) | DNA | Sensitivity | Slower than bowtie, no big INDELS
[Bowtie& Bowtie 2](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) | DNA  | Speed | Less sensitive than BWA, no big INDELS
[TopHat](http://tophat.cbcb.umd.edu) | RNA | Standard method | 1. It uses Bowtie2 to align reads, so it is not very sensitive, usually maps 75% of reads 2. Not ready for long reads (>150bp), mapping decrease to below 50% Poor performance, can take several hours to map 3. Big memory footprint and a lot of disk used 4. Mapping fall down with mismatches, INDELS and longer reads
[HPG-Aligner](http://wiki.opencb.org/projects/hpg/doku.php?id=aligner:downloads ) | RNA/DNA | Better sensitivity, longer reads, various HPC implementations (multicore, SSE, GPUs), only one execution is needed to generate the BAM output file (saves disk) | Still under development (unstable code)

## Preparing an indexed reference genome 
From: http://bowtie-bio.sourceforge.net/tutorial.shtml#newi

### Installing a pre-built index
[Bowtie FTP website](ftp://ftp.ccb.jhu.edu/pub/data/bowtie_indexes/)

NOTE: For working with the whole reference genome in Ensembl, the file to be downloaded is 
ftp://ftp.ensembl.org/pub/release-XXX/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.XXX.dna.primary_assembly.fa.gz


### Building a new index from scratch
#### Downloading the reference genome
From: http://ccb.jhu.edu/software/tophat/igenomes.shtml

#### Indexing the reference genome (bowtie)
Create a folder inside Bowtie2 program called ```index``` to store the Bowtie2 index and copy the reference genome into it:
    
    cd bowtie   (_inside aligners folder_)
    mkdir index
    cp data/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa aligners/bowtie/index/
    
Now you can create the index by executing:

    bowtie2-build aligners/bowtie/index/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa aligners/bowtie/index/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa

Some files will be created in the ```index``` folder, those files constitute the index that Bowtie2 uses.

**NOTE:** The index must created only once, it will be used for all the different alignments with Bowtie2.



## Aligning reads (tophat)

To align in SE mode:

    tophat2 -o alignments/tophat/rna_chr21_100_hq_se aligners/bowtie/index/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa data/rna_chr21_100_hq_read1.fastq

And for PE:

    tophat2 -o alignments/tophat/rna_chr21_100_hq_pe/ aligners/bowtie/index/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa data/rna_chr21_100_hq_read1.fastq data/rna_chr21_100_hq_read2.fastq

__REMARK:__ For __paired end__ samples the left and the right files have to be separated using an __space__.  
If separated by a __coma__, tophat understands the two files contain reads form the same sample sequenced in a __single end__ protocol.

## Check mapping logs and metrics
See all the mapping logs created:

    ls –la ./tophatResults/t21rep1/logs


look at R1 mapping metrics
    cat ./tophatResults/t21rep1/logs/bowtie.left_kept_reads.log 

look at R2 mapping metrics
    cat ./tophatResults/t21rep1/logs/bowtie.right_kept_reads.log  


## Sorting and indexing alignments (samtools) (done automatically by TopHat???)

And create the BAM file using SAMtools;

    cd alignments/bowtie
    samtools view -b dna_chr21_100_hq_se.sam -o dna_chr21_100_hq_se.bam
