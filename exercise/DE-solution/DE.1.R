# differential expression analysis of Bicyclus anynana (a butterfly) RNA-Seq data
# Mario Stanke, 17.6.2019

library(limma) # required by edgeR
library(edgeR) # a DE package for count data
# install edgeR by running this in an R shell:
# source("http://bioconductor.org/biocLite.R")
# biocLite("edgeR")
options(width = 200, max.print=10^5) # to print big tables and wide lines without line break

x <- read.delim("counts.tbl.gz", row.names=1, header=TRUE)
G <- dim(x)[1] # number of genes

# Info: The columns of counts.tbl and the rows of factors.tbl are in the same order.
f <- read.delim("../factors.tbl", row.names=1, header=TRUE)
temperature <- factor(f[,1])

# create a DGEList object from the table (from package edgeR)
y <- DGEList(counts=x)

# GLM with temperature only
design1 <- model.matrix(~temperature, data=y$samples)
print(design1)

# estimate dispersion parameters
y <- estimateDisp(y,design1)

# calculate normalization factors (trimmed-mean of M-values)
y <- calcNormFactors(y, method = "TMM")

# estimate the model parameters
fit1 <- glmFit(y, design1)

### make likelihood-ratio tests
lrt1 <- glmLRT(fit1, coef=1)

# sort genes by P-value
DE1 <- topTags(lrt1, n=G, adjust.method="none")

# export to tab-separated table file
write.table(DE1$table, "DE1.txt", quote=FALSE, sep = "\t")

