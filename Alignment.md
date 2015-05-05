# Read alignment

## Methods overview

Method | Read type | Download Link | Pros | Cons
--- | --- | --- | --- | ---
BWA | DNA | http://bio-bwa.sourceforge.net/ | Sensitivity | Slower than bowtie, no big INDELS
Bowtie& Bowtie 2 | DNA | http://bowtie-bio.sourceforge.net/bowtie2/index.shtml | Speed | Less sensitive than BWA, no big INDELS
TopHat | RNA | http://tophat.cbcb.umd.edu | Standard method | 1. It uses Bowtie2 to align reads, so it is not very sensitive, usually maps 75% of reads 2. Not ready for long reads (>150bp), mapping decrease to below 50% Poor performance, can take several hours to map 3. Big memory footprint and a lot of disk used 4. Mapping fall down with mismatches, INDELS and longer reads
HPG-Aligner | RNA/DNA | http://wiki.opencb.org/projects/hpg/doku.php?id=aligner:downloads | Better sensitivity, longer reads, various HPC implementations (multicore, SSE, GPUs), only one execution is needed to generate the BAM output file (saves disk) | Still under development (unstable code)


## Preparing/ downloading index (bowtie)

## Align to reference genome (tophat)

## Sort, index, pile-up (samtools)

## Check mapping logs and metrics


