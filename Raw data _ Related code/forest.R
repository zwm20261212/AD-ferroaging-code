library(glmnet)
expFile="merge.normalize.txt"         
geneFile="important.genes.txt"     
data=read.table(expFile, header=T, sep="\t", check.names=F, row.names=1)
geneRT=read.table(geneFile, header=F, sep="\t", check.names=F)
data=data[as.vector(geneRT[,1]),]
data=t(data)
group=gsub("(.*)\\_(.*)\\_(.*)", "\\3", row.names(data))
rt=as.data.frame(data)
rt$Type=ifelse(group=="Control", 0, 1)
bioForest=function(logisticFile=null, forestFile=null, forestCol=null){
	rt <- read.table(logisticFile, header=T, sep="\t", check.names=F, row.names=1)
	gene <- rownames(rt)
	or <- sprintf("%.3f",rt$"OR")
	orLow  <- sprintf("%.3f",rt$"OR.95L")
	orHigh <- sprintf("%.3f",rt$"OR.95H")
	Hazard.ratio <- paste0(or,"(",orLow,"-",orHigh,")")
	pVal <- ifelse(rt$pvalue<0.001, "<0.001", sprintf("%.3f", rt$pvalue))
	pdf(file=forestFile, width=6.5, height=4.5)
	n <- nrow(rt)
	nRow <- n+1
	ylim <- c(1,nRow)
	layout(matrix(c(1,2),nc=2),width=c(3,2.5))
	xlim = c(0,3)
	par(mar=c(4,2.5,2,1))
	plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,xlab="",ylab="")
	text.cex=0.8
	text(0,n:1,gene,adj=0,cex=text.cex)
	text(1.5-0.5*0.2,n:1,pVal,adj=1,cex=text.cex);text(1.5-0.5*0.2,n+1,'pvalue',cex=text.cex,font=2,adj=1)
	text(3.1,n:1,Hazard.ratio,adj=1,cex=text.cex);text(3.1,n+1,'Odds ratio',cex=text.cex,font=2,adj=1)
	par(mar=c(4,1,2,1),mgp=c(2,0.5,0))
	xlim = c(0,max(as.numeric(orLow),as.numeric(orHigh),1.1))
	plot(1,xlim=xlim,ylim=ylim,type="n",axes=F,ylab="",xaxs="i",xlab="Odds ratio")
	arrows(as.numeric(orLow),n:1,as.numeric(orHigh),n:1,angle=90,code=3,length=0.05,col="#FB8072",lwd=3)
	abline(v=1, col="#FB8072", lty=2, lwd=2)
	boxcolor = ifelse(as.numeric(or) > 1, forestCol, forestCol)
	points(as.numeric(or), n:1, pch = 15, col = boxcolor, cex=2)
	axis(1)
	dev.off()
}
outTab=data.frame()
for(i in colnames(rt)[1:(ncol(rt)-1)]){
	rt2=rt[,c(i, "Type")]
	colnames(rt2)=c("Gene", "Type")
	fit=glm(Type ~ Gene, family="binomial", data=rt2)
	summ2=summary(fit)
	conf=confint(fit, level=0.95)
	geneTab=cbind(Gene=i,
	               OR=exp(summ2$coefficients[,"Estimate"])[2],
	               OR.95L=exp(conf[,1])[2],
	               OR.95H=exp(conf[,2])[2],
	               pvalue=summ2$coefficients[,"Pr(>|z|)"][2])
	outTab=rbind(outTab, geneTab)
}
write.table(outTab, file="uni.logistic.txt", sep="\t", quote=F, row.names=F)
bioForest(logisticFile="uni.logistic.txt", forestFile="uni.forest.pdf", forestCol="#8DD3C7")
fit=glm(Type ~ ., family="binomial", data=rt)
summ2=summary(fit)
conf=confint(fit, level=0.95)
multiTab=cbind(
	         OR=exp(summ2$coefficients[,"Estimate"])[-1],
	         OR.95L=exp(conf[,1])[-1],
	         OR.95H=exp(conf[,2])[-1],
	         pvalue=summ2$coefficients[,"Pr(>|z|)"][-1])
multiTab=cbind(id=row.names(multiTab),multiTab)
write.table(multiTab, file="multi.logistic.txt", sep="\t", quote=F, row.names=F)
bioForest(logisticFile="multi.logistic.txt", forestFile="multi.forest.pdf", forestCol="#FB8072")




