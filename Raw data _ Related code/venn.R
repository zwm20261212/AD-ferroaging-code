library(ggvenn)
diffFile="FerroAging.txt"      
wgcnaFile="WGCNA_Gene.txt"      
geneList=list()
rt=read.table(diffFile, header=T, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])      
geneList[["DEG"]]=geneNames
rt=read.table(wgcnaFile, header=F, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])      
geneList[["WGCNA"]]=geneNames
pdf(file="venn.pdf", width=6, height=6)
ggvenn(geneList,show_percentage = T,
	stroke_color = "white", stroke_size = 0.5,
	fill_color =  c("#E41A1C","#1E90FF"),
	set_name_color =  c("#E41A1C","#1E90FF"),
	set_name_size=6, text_size=4.5)
dev.off()
interGenes=Reduce(intersect, geneList)
write.table(file="interGenes.txt", interGenes, sep="\t", quote=F, col.names=F, row.names=F)

