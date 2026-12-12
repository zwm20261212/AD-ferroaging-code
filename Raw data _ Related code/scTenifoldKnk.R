library(scTenifoldKnk)
library(Seurat)
library(ggplot2)
library(dplyr)
library(igraph)
library(ggrepel)
set.seed(123)
target_gene=""    
load("Seurat.Rdata")
pbmc <- subset(pbmc, subset = Type == "Disease")
countMat = GetAssayData(pbmc, layer = "counts")
pbmc <- FindVariableFeatures(object=pbmc, selection.method="vst", nfeatures=5000)
hvgs <- VariableFeatures(pbmc)
data=as.data.frame(countMat[unique(c(target_gene,hvgs)),])
rm(pbmc, countMat);gc()
result <- scTenifoldKnk(countMatrix = data, 
                        gKO = target_gene,          
                        qc_mtThreshold = 0.1,     
                        qc_minLSize = 1000,         
                        nc_nNet = 10,         
                        nc_nCells = 500            
                        )
df=result$diffRegulation
df <- df[df$gene != target_gene, ]
outTab=df[df$p.adj<0.05,]
write.table(outTab, file="sigDiff.txt", sep="\t", quote=F, row.names=F)
top_genes <- head(df[order(-df$FC), ], 20)
p1=ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='#5A9BD4') +
  coord_flip() + 
  labs(title="Top 20 Differentially Regulated Genes", x="Gene", y="FC") +
  theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
pdf(file="barplot.pdf", width=6, height=5)
print(p1)
dev.off()
df$log_p.adj <- -log10(df$p.adj)
df$significant <- ifelse(df$p.adj < 0.05, "Significant", "Not significant")
label_genes <- subset(df, p.adj < 0.05)
y_upper <- quantile(df$log_p.adj, 0.999, na.rm = TRUE)
p2=ggplot(df, aes(x=Z, y=log_p.adj, color=significant)) +
  geom_point(alpha=0.7, size=1) +  
  scale_color_manual(values = c("Significant" = "red", "Not significant" = "gray50")) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  geom_text_repel(data=label_genes, aes(label=gene), size=3, max.overlaps=50) +
  labs(title="", x="Z-score", y="-log10(p.adj)") +
  theme_classic() + 
  coord_cartesian(ylim = c(0, y_upper)) + theme(legend.position = "none")
pdf(file="vol.pdf", width=6, height=5)
print(p2)
dev.off()
sig_count <- table(df$significant)
sig_df <- as.data.frame(sig_count)
colnames(sig_df) <- c("category", "count")
sig_df$percentage <- paste0(round(sig_df$count / sum(sig_df$count) * 100, 1), "%")
p3 <- ggplot(sig_df, aes(x="", y=count, fill=category)) +
  geom_bar(stat="identity", width=1) +
  geom_text(aes(label=percentage), position=position_stack(vjust=0.5), size=4) + 
  coord_polar("y", start=0) + 
  scale_fill_manual(values=c("Significant"="red", "Not significant"="lightgray")) + 
  labs(title="Proportion of Significant Genes", fill="") +
  theme_minimal() + 
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text = element_blank(),
    panel.grid = element_blank(), legend.position = "right", plot.title = element_text(hjust = 0.5))
pdf(file="pie.pdf", width=6, height=5)
print(p3)
dev.off()


