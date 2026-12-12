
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
library(ggplot2)
library(patchwork)
col_green = "#8DD3C7" 
col_red   = "#FB8072"
col_gray  = "#E0E0E0"  
load("Seurat_manualAnnotation.Rdata")
geneRT = read.table(
  "important.genes.txt",
  header = FALSE,
  sep = "\t",
  check.names = FALSE
)
hubGenes = unique(as.vector(geneRT[, 1]))
hubGenes = hubGenes[hubGenes %in% rownames(pbmc)]
if (length(hubGenes) == 0) {
  stop("")
}
p_bubble = DotPlot(
  object = pbmc,
  features = hubGenes
) +
  scale_color_gradient(
    low = col_green,
    high = col_red,
    name = "Average Expression"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 10
    )
  )
pdf(file = "Bubble.pdf", width = 7.5, height = 5)
print(p_bubble)
dev.off()
tsne_df = as.data.frame(
  Embeddings(pbmc, reduction = "tsne")
)
colnames(tsne_df)[1:2] = c("tSNE_1", "tSNE_2")
expr_matrix = GetAssayData(pbmc, layer = "data")
plot_list = list()
for (g in hubGenes) {
  tsne_df$expr = as.numeric(
    expr_matrix[g, rownames(tsne_df)]
  )
  p = ggplot(
    tsne_df,
    aes(x = tSNE_1, y = tSNE_2)
  ) +
    geom_point(
      aes(color = expr, size = expr),
      alpha = 0.7
    ) +
    scale_color_gradientn(
      colours = c(
        col_gray,
        col_green,
        col_red
      ),
      name = "Expression"
    ) +
    scale_size_continuous(
      range = c(0.01, 0.25)
    ) +
    labs(
      title = g,
      x = "tSNE 1",
      y = "tSNE 2"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5)
    ) +
    guides(size = "none")

  plot_list[[g]] = p
}
p_scatter = wrap_plots(plot_list, ncol = 5)
pdf(file = "Scatter.pdf", width = 18, height = 3)
print(p_scatter)
dev.off()
