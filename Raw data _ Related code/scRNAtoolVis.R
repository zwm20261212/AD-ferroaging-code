
library(dplyr)
library(ggplot2)
library(Seurat)
library(ggunchull)
library(scRNAtoolVis)
logFCfilter=1           
adjPvalFilter=0.05   
load("Seurat.Rdata")
pdf(file="01.cellType.pdf", width=8, height=6)
clusterCornerAxes(object = pbmc,
                  reduction = 'tsne',      
                  clusterCol = "cellType",      
                  noSplit = T, cellLabel = T,   
			    addCircle = T, cicDelta = 0.2, cicAlpha=0.2, cicLineSize=1.5,cicLineColor="grey50",
				themebg = 'bwCorner',nbin=200,
                  cellLabelSize = 5,
                  show.legend = F)
dev.off()
pdf(file="02.barplot.pdf", width=6, height=6)
cellRatioPlot(
  object = pbmc,
  sample.name = "Sample",
  celltype.name = "cellType",
  col.width = 0.7
)
dev.off()
pdf(file="03.markerVolcano.pdf", width=10, height=6)
markerVolcano(markers = allGroupMarkers, topn = 5, labelCol = ggsci::pal_npg()(9), log2FC=logFCfilter)
dev.off()
pdf(file="04.jjVolcano1.pdf", width=12, height=6)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.08,0.95), log2FC.cutoff=logFCfilter, adjustP.cutoff=adjPvalFilter)+labs(x = "Cell type")
dev.off()
pdf(file="04.jjVolcano2.pdf", width=9, height=7)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.05,0.95), flip = T, log2FC.cutoff=logFCfilter, adjustP.cutoff=adjPvalFilter)+labs(x = "Cell type")
dev.off()
pdf(file="04.jjVolcano3.pdf", width=8, height=7)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.1,0.85), polar = T, size=3,fontface='italic', log2FC.cutoff=logFCfilter, adjustP.cutoff=adjPvalFilter)+labs(x = "Cell type")
dev.off()


