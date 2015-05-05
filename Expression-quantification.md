# Expression quantification/ count normalization

## Making a counts matrix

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
