# differential expression analysis of Bicyclus anynana (a butterfly) RNA-Seq data
# Mario Stanke, 10.6.2018

library(limma) # required by edgeR
library(edgeR) # a DE package for count data
# install edgeR by running this in an R shell:
# source("http://bioconductor.org/biocLite.R")
# biocLite("edgeR")
options(width = 200) # to print wide lines without line break

x <- read.delim("../counts.tbl.gz", row.names=1, header=TRUE)
# take subset of transcripts for which the expression count is above 50 in at least 5 samples
keep <- rowSums(x>50) >= 5
x <- x[keep,]

# Info: The columns of counts.tbl and the rows of factors.tbl are in the same order.
f <- read.delim("../factors.tbl", row.names=1, header=TRUE)
tempvec <- f[,1]
foodvec <- f[,2]
sexvec <- f[,3]
temperature <- factor(tempvec)
food <- factor(foodvec)
food <- relevel(food, ref="1") # 1=ad libitum becomes standard level
sex <- factor(sexvec)

# create a DGEList object from the table (from package edgeR)
y <- DGEList(counts=x)

# GLM with full interaction
design <- model.matrix(~sex*temperature*food,
                       data=y$samples)
print(design)

# estimate dispersion parameters
y <- estimateDisp(y,design)
y <- calcNormFactors(y)

# estimate the model parameters
fit <- glmFit(y, design)

analyzeLRT <- function(lrt, label, doVolcano=0){
   DE <- topTags(lrt, n=1000000, adjust.method="BH")
   DEsignif <- DE$table[DE$table[,"FDR"]<=0.05,]
   if (doVolcano){
      volcano = cbind(DEsignif[,"logFC"],-log(DEsignif[,"PValue"],10))
      pdf(paste("volcano.", label, ".pdf", sep=""))
      plot(volcano, main=paste("Volcano plot for", label), xlab="logFC", ylab=expression(-'log'[10]*'(P)'))
      dev.off()
   }
   # output significantly differentially expressed genes
   sink(paste("H0.", label, ".lst", sep=""))
   print(DEsignif)
   sink()
}


### make likelihood-ratio tests

# a) H_0: coefficient of "temperature27" vanishes
lrt_a <- glmLRT(fit, coef=3)
analyzeLRT(lrt_a, "a", doVolcano=1)

# b) H_0: temperature has no effect at all in full GLM, i.e. all 4 coefficients of temperature are 0
# H_0: beta * contrast = 0
contrast_temp1 = t(matrix(c(0,0,1,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,1,0), ncol=8, byrow=1))
print(contrast_temp1)
# equivalent alternative to make contast matrix:
colnames(design) <- make.names(colnames(design))
contrast_temp2 = makeContrasts("temperature27",
	       "sex1.temperature27",
		"temperature27.food0",
		"sex1.temperature27.food0", levels = design)
print(contrast_temp2)
lrt_b <- glmLRT(fit, contrast=contrast_temp1)
analyzeLRT(lrt_b, "b")
