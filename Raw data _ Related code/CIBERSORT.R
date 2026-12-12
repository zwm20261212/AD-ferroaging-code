library(IOBR)
library(limma)
library(tidyr)
expFile="normalize.txt"     
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
mat=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
mat=avereps(mat)
mat=normalizeBetweenArrays(mat)
mat=mat[rowMeans(mat)>0,]
cibersort<-deconvo_tme(mat, method = "cibersort",perm = 1000 )
write.table(cibersort,"CIBERSORT.txt",sep="\t",quote = F,row.names = F)
cibersort$ID=seq(1,ncol(mat),1)
res<-cell_bar_plot(input = cibersort, title = "CIBERSORT Cell Fraction",coord_filp = F)
pdf(file="CIBERSORT.pdf",  width=10, height=7)
print(res)
dev.off()

