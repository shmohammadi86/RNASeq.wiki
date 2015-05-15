In this section, we will perform differential expression analysis of RNA-seq expression profiles. 

_Input:_ count matrix
_Output:_ 

## edgeR

Clean the working space, and load the library.
``` 
rm (list = ls ())
library(edgeR)
```

Read in the count matrix file.
```
data <- read.delim("pnas_expression.txt", row.names=1, stringsAsFactors=FALSE)
head(data)
```

Specify the groups.
```
grps <- c("A","A","B","B")
```

Put the counts and other information into a DGEList object to be passed to the `edgeR` functions.
```
data <- DGEList(counts=data, group=grps)
dim(data)
```

Filter out very lowly expressed tags, keeping genes that are expressed at a reasonable
level in at least one treatment condition. Since the smallest group size is three, we keep
genes that achieve at least one count per million (cpm) in at least three samples.
```
keep <- rowSums(cpm(data)>1) >= 3
data <- data[keep,]
dim(data)
```

Recompute the library sizes.
```
data$samples$lib.size <- colSums(data$counts)
```

Compute effective library sizes using TMM normalization.
```
data <-  calcNormFactors(data)
data$samples
```

An MDS plots shows "distances" between the samples, in terms of biological coefficient of variation (BCV).
```
plotMDS(data)
```

The common dispersion estimates the overall BCV of the dataset, averaged over all genes.
```
data <- estimateCommonDisp(data, verbose=TRUE)
```

Now estimate gene-specific dispersions.
```
data <- estimateTagwiseDisp(data)
```

Compute exact genewise tests for differential expression between groups.
```
res <- exactTest (data)
```

Report the most significant genes. 
```
topTags (res)
```

Report all the significant genes. 
```
padj <- p.adjust (res$table$PValue, "BH")
touse <- padj < 0.05
table (touse)
res[touse,]$table
```

