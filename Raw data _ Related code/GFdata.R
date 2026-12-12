library(Seurat)
library(Matrix)
library(biomaRt)
load("Seurat.Rdata")
seu_obj = pbmc
DefaultAssay(seu_obj) = "RNA"
cnt_mat <- GetAssayData(seu_obj, layer = "counts", assay = "RNA")
gene_symbols <- rownames(cnt_mat)
mart <- useMart(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl"
)
gene_mapping <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"),
  filters = "hgnc_symbol",
  values = gene_symbols,
  mart = mart
)
gene_mapping <- subset(gene_mapping, ensembl_gene_id != "")
gene_mapping <- gene_mapping[!duplicated(gene_mapping$hgnc_symbol), ]
keep_genes <- intersect(gene_symbols, gene_mapping$hgnc_symbol)
seu_filtered <- seu_obj[keep_genes, ]
cnt_filter <- GetAssayData(seu_filtered, layer = "counts", assay = "RNA")
sparse_df <- as.data.frame(summary(cnt_filter))
sparse_df$gene_symbol <- rownames(cnt_filter)[sparse_df$i]
sparse_df$cell_id <- colnames(cnt_filter)[sparse_df$j]
sparse_df <- sparse_df[, c("gene_symbol", "cell_id", "x")]
colnames(sparse_df) <- c("gene_symbol", "cell_id", "count")
write.csv(sparse_df, file="sparse_counts.csv", row.names = FALSE)
gene_df <- data.frame(gene_symbol = rownames(cnt_filter))
gene_df <- merge(gene_df, gene_mapping, by.x = "gene_symbol", by.y = "hgnc_symbol", all.x = TRUE)
write.csv(gene_df, file="gene_anno.csv", row.names = FALSE)
write.csv(seu_filtered@meta.data, file="cell_meta.csv", row.names = TRUE)




