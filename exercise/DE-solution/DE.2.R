# differential expression analysis of Bicyclus anynana (a butterfly) RNA-Seq data
# Mario Stanke, 17.6.2019

library(limma) # required by edgeR
library(edgeR) # a DE package for count data
# install edgeR by running this in an R shell:
# source("http://bioconductor.org/biocLite.R")
# biocLite("edgeR")
options(width = 200, max.print=10^5) # to print big tables and wide lines without line break

x <- read.delim("../../blatt9/solution/counts.tbl.gz", row.names=1, header=TRUE)
G <- dim(x)[1] # number of genes

# Info: The columns of counts.tbl and the rows of factors.tbl are in the same order.
f <- read.delim("../../blatt9/factors.tbl", row.names=1, header=TRUE)
temperature <- factor(f[,1])
food <- factor(f[,2])
sex <- factor(f[,3])

# create a DGEList object from the table (from package edgeR)
y <- DGEList(counts=x)

# GLM with temperature only
design1 <- model.matrix(~temperature, data=y$samples)
print(design1)

# GLM with full interaction
design2 <- model.matrix(~sex*temperature*food, data=y$samples)
print(design2)

# estimate dispersion parameters
y1 <- estimateDisp(y, design1)
y2 <- estimateDisp(y, design2)

# calculate normalization factors (trimmed-mean of M-values)
y1 <- calcNormFactors(y1, method = "TMM")
y2 <- calcNormFactors(y2, method = "TMM")

# estimate the model parameters
fit1 <- glmFit(y1, design1)
fit2 <- glmFit(y2, design2)

## null hypothesis preparations
contrast_temp1 = t(matrix(c(0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0), ncol=8, byrow=1))
print(contrast_temp1)
# alternative to make contast matrix:
colnames(design2) <- make.names(colnames(design2))
contrast_temp2 = makeContrasts("temperature27",
               "sex1.temperature27",
                "temperature27.food1",
                "sex1.temperature27.food1", levels = design2)
print(contrast_temp2)

### make likelihood-ratio tests
lrt1 <- glmLRT(fit1, coef=2)
lrt2 <- glmLRT(fit2, coef=3)
lrt3 <- glmLRT(fit2, contrast=contrast_temp1) # alternative to contrast: coef=c(3,5,7,8)

# report discoveries
alpha = 0.05
T1 = "no adjustment of P-values"
DE1 <- topTags(lrt1, n=G, adjust.method="none", p.value=alpha)

# export to tab-separated table file
write.table(DE1$table, "DE1.txt", quote=FALSE, sep = "\t")

T2 = "Bonferroni correction (FWER)"
DE2 <- topTags(lrt1, n=G, adjust.method="bonferroni", p.value=alpha)

# export to tab-separated table file
write.table(DE2$table, "DE2.txt", quote=FALSE, sep = "\t")

T3 = "Benjamini Hochberg (FDR)"
DE3 <- topTags(lrt1, n=G, adjust.method="BH", p.value=alpha)

# export to tab-separated table file
write.table(DE3$table, "DE3.txt", quote=FALSE, sep = "\t")

T4 = "Benjamini Hochberg (FDR), with interaction, H0: alpha3=0"
DE4 <- topTags(lrt2, n=G, adjust.method="BH", p.value=alpha)

# export to tab-separated table file
write.table(DE4$table, "DE4.txt", quote=FALSE, sep = "\t")

T5 = "Benjamini Hochberg (FDR), with interaction, no temp. influence"
DE5 <- topTags(lrt3, n=G, adjust.method="BH", p.value=alpha)

# export to tab-separated table file
write.table(DE5$table, "DE5.txt", quote=FALSE, sep = "\t")

cat("number of significant genes",
      sprintf("\n%-66s", T1), dim(DE1$table)[1],
      sprintf("\n%-66s", T2), dim(DE2$table)[1],
      sprintf("\n%-66s", T3), dim(DE3$table)[1],
      sprintf("\n%-66s", T4), dim(DE4$table)[1],
      sprintf("\n%-66s", T5), dim(DE5$table)[1],
      sprintf("\n%-66s", "total number of genes"), G, "\n")

pdf("volcano.pdf")
plot(DE4$table$logFC, -log(DE4$table$PValue, base=10), xlab="logFC", ylab="-log10(p-value)",
     main="volcano plot, significant genes (alpha=5%)", sub=T4)
abline(h=-log(0.05,base=10), col="red")
dev.off()

