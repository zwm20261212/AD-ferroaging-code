library(limma)
library(Seurat)
library(dplyr)
library(magrittr)
library(celldex)
library(SingleR)
library(monocle)
library(clustree)
library(harmony)
library(assertthat)
library(SCpubr)
library(gridExtra)
logFCfilter=1   
adjPvalFilter=0.05
workDir="C:\\Users\\Serendipity\\Desktop\\AD.FerroAging\\12.Seurat"
setwd(workDir)
dirs=list.dirs(workDir)
dirs_sample=dirs[-1]
names(dirs_sample)=gsub(".+\\/(.+)", "\\1", dirs_sample)
counts <- Read10X(data.dir = dirs_sample)
pbmc = CreateSeuratObject(counts, min.cells=5, min.features=100)
pbmc[["percent.mt"]] <- PercentageFeatureSet(object = pbmc, pattern = "^MT-")
pdf(file="01.featureViolin.pdf", width=10, height=6.5)
p1 <- VlnPlot(pbmc, features = "nFeature_RNA", raster = FALSE) + theme(legend.position = "none")
p2 <- VlnPlot(pbmc, features = "nCount_RNA", raster = FALSE) + theme(legend.position = "none")
p3 <- VlnPlot(pbmc, features = "percent.mt", raster = FALSE) + theme(legend.position = "none")
grid.arrange(p1, p2, p3, ncol = 3)
dev.off()
pbmc=subset(x = pbmc, subset = nFeature_RNA > 100 & percent.mt < 10)
pdf(file="01.featureCor.pdf", width=13, height=7)
plot1 <- FeatureScatter(object = pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",pt.size=1.5)
plot2 <- FeatureScatter(object = pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt",,pt.size=1.5)
CombinePlots(plots = list(plot1, plot2))
dev.off()
pbmc <- NormalizeData(object=pbmc, normalization.method="LogNormalize", scale.factor=10000)
pbmc <- FindVariableFeatures(object=pbmc, selection.method="vst", nfeatures=1500)
top10 <- head(x = VariableFeatures(object = pbmc), 10)
pdf(file="01.featureVar.pdf", width=10, height=6)
plot1 <- VariableFeaturePlot(object = pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
CombinePlots(plots = list(plot1, plot2))
dev.off()
pbmc=ScaleData(pbmc)               
pbmc=RunPCA(object= pbmc, npcs=20, pc.genes=VariableFeatures(object=pbmc))     
pbmc=RunHarmony(pbmc, "orig.ident")
pdf(file="02.pcaGene.pdf", width=10, height=8)
VizDimLoadings(object = pbmc, dims = 1:4, reduction = "pca", nfeatures=20)
dev.off()
pdf(file="02.PCA.pdf", width=7.5, height=5)
DimPlot(object=pbmc, reduction="pca")
dev.off()
pdf(file="02.pcaHeatmap.pdf", width=10, height=8)
DimHeatmap(object=pbmc, dims=1:4, cells=500, balanced=TRUE, nfeatures=30, ncol=2)
dev.off()
pbmc <- JackStraw(object=pbmc, num.replicate=100)
pbmc <- ScoreJackStraw(object = pbmc, dims = 1:20)
pdf(file="02.pcaJackStraw.pdf",width=8,height=6)
JackStrawPlot(object=pbmc, dims=1:20)
dev.off()
pcSelect=20
pbmc <- FindNeighbors(object = pbmc, dims = 1:pcSelect, reduction = "harmony")

pbmc <- FindClusters(pbmc, resolution=seq(0.5, 1.2, by=0.1))
pbmc <- FindClusters(object = pbmc, resolution=0.6)

pdf(file="03.cluster.pdf", width=7.5, height=6)
pbmc <- RunTSNE(object = pbmc, dims = 1:pcSelect, reduction = "harmony")  
TSNEPlot(object = pbmc, pt.size = 2, label = TRUE)
dev.off()
write.table(pbmc$seurat_clusters,file="03.Cluster.txt",quote=F,sep="\t",col.names=F)
pbmc.markers <- FindAllMarkers(object = pbmc,
                               only.pos = FALSE,
                               min.pct = 0.25,
                               logfc.threshold = logFCfilter)
sig.markers=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
write.table(sig.markers,file="03.clusterMarkers.txt",sep="\t",row.names=F,quote=F)
top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
pdf(file="03.clusterHeatmap.pdf",width=15, height=15)
DoHeatmap(object = pbmc, features = top10$gene) + NoLegend()
dev.off()
pbmc_for_SingleR <- GetAssayData(pbmc, layer="data")
clusters<-pbmc@meta.data$seurat_clusters
ref1=get(load("ref_Human_all.RData"))
ref2=get(load("ref_Hematopoietic.RData"))
ref3=get(load("DatabaseImmuneCellExpressionData.Rdata"))
ref4=get(load("BlueprintEncode_bpe.se_human.RData"))
ref5=get(load("HumanPrimaryCellAtlas_hpca.se_human.RData"))
ref6=get(load("MonacoImmuneData.Rdata"))
ref7=get(load("NovershternHematopoieticData.Rdata"))
singler=SingleR(test=pbmc_for_SingleR, ref =list(ref1, ref2, ref3, ref4, ref5, ref6, ref7),
              labels=list(ref1$label.main,ref2$label.main,ref3$label.main,ref4$label.main,ref5$label.main,ref6$label.main,ref7$label.main), clusters = clusters)
singler$labels=gsub("_|-", " ", singler$labels)
singler$labels[singler$labels == "T cells, CD4+"] <- "CD4+ T cells"
singler$labels[singler$labels == "T cells, CD8+"] <- "CD8+ T cells"
singler$labels[singler$labels == "Macrophage"] <- "Macrophages"
singler$labels[singler$labels == "B cell"] <- "B cells"
clusterAnn=as.data.frame(singler)
clusterAnn=cbind(id=row.names(clusterAnn), clusterAnn)
clusterAnn=clusterAnn[,c("id", "labels")]
write.table(clusterAnn,file="04.clusterAnn.txt",quote=F,sep="\t", row.names=F)
cellAnn <- clusterAnn[match(pbmc$seurat_clusters, clusterAnn[,1]), 2]
cellAnnOut=cbind(names(pbmc$seurat_clusters), cellAnn)
colnames(cellAnnOut)=c("id", "labels")
write.table(cellAnnOut, file="04.cellAnn.txt", quote=F, sep="\t", row.names=F)
newLabels=singler$labels
names(newLabels)=levels(pbmc)
pbmc=RenameIdents(pbmc, newLabels)
pbmc$cellType=Idents(pbmc)
pdf(file="04.cellAnn.pdf", width=8, height=6)
TSNEPlot(object = pbmc, pt.size = 2, label = TRUE)
dev.off()
Type=gsub("(.*?)\\..*", "\\1", colnames(pbmc))
names(Type)=colnames(pbmc)
pbmc=AddMetaData(object=pbmc, metadata=Type, col.name="Type")
pbmc$Sample=pbmc$Type
pdf(file="04.group.cellAnn.pdf", width=12, height=6)
TSNEPlot(object = pbmc, pt.size = 1, label = TRUE, split.by="Type")
dev.off()
pbmc.markers=FindAllMarkers(object = pbmc,
                            only.pos = FALSE,
                            min.pct = 0.25,
                            logfc.threshold = logFCfilter)
sig.cellMarkers=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
write.table(sig.cellMarkers,file="04.cellMarkers.txt",sep="\t",row.names=F,quote=F)
groups=gsub("(.*?)\\..*", "\\1", colnames(pbmc))
groups=paste0(groups, "_", cellAnn)
names(groups)=colnames(pbmc)
pbmc=AddMetaData(object=pbmc, metadata=groups, col.name="group")
allGroupMarkers=data.frame()
for(cellName in unique(cellAnn)){
	conName=paste0("Control_", cellName)
	treatName=paste0("Disease_", cellName)
	if( (length(groups[groups==conName])>5) & (length(groups[groups==treatName])>5) ){
		pbmc.markers=FindMarkers(pbmc, ident.1=treatName, ident.2=conName, group.by='group', logfc.threshold=0.1)
		pbmc.markers$gene=row.names(pbmc.markers)
		pbmc.markers$cluster=cellName
		allGroupMarkers=rbind(allGroupMarkers, pbmc.markers)
		sig.markersGroup=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
		sig.markersGroup=cbind(Gene=row.names(sig.markersGroup), sig.markersGroup)
		write.table(sig.markersGroup,file=paste0("05.",cellName,".diffGene.txt"),sep="\t",row.names=F,quote=F)
	}
}
save(pbmc, cellAnn, clusterAnn, sig.markers, sig.cellMarkers, allGroupMarkers, file="Seurat.Rdata")

