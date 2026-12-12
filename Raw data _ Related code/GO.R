library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(ggpubr)
library(tidyverse)
library(ggalluvial)
library(patchwork)
library(scales)
pvalueFilter=0.05      
p.adjustFilter=1       
rt=read.table("interGenes.txt", header=F, sep="\t", check.names=F)
genes=unique(as.vector(rt[,1]))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
rt=data.frame(genes, entrezID=entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]
kk <- enrichGO(gene=gene, OrgDb=org.Hs.eg.db, pvalueCutoff=1, qvalueCutoff=1, ont="all", readable=T)
GO=as.data.frame(kk)
GO=GO[(GO$pvalue<pvalueFilter & GO$p.adjust<p.adjustFilter),]
write.table(GO, file="GO.txt", sep="\t", quote=F, row.names = F)
plot_GO_category <- function(df_cat, category_name) {
  if(nrow(df_cat) == 0) return(NULL)
  dfPlot <- df_cat %>%
    dplyr::mutate(
      TermID = ID,
      Term = Description,
      Count = Count,
      Ratio = GeneRatio,
      pvalue = pvalue,
      IDs = gsub("/", ",", geneID)
    ) %>%
    dplyr::select(TermID, Term, Count, Ratio, pvalue, IDs)  
  sorted_terms <- dfPlot %>% dplyr::arrange(pvalue) %>% dplyr::pull(Term) %>% unique()  
  dfLong <- dfPlot %>%
    tidyr::separate_rows(IDs, sep = ",") %>%
    dplyr::group_by(Term) %>% 
    dplyr::slice_head(n = 10) %>%  
    dplyr::ungroup() %>%  
    dplyr::mutate(Term = factor(Term, levels = sorted_terms)) %>%
    dplyr::mutate(IDs = factor(IDs))  
  dfSankey <- to_lodes_form(dfLong %>% dplyr::select(c("IDs","Term")),
                            key = "x", axes = c(1,2)) %>%
    dplyr::mutate(flowColor = rep(dfLong$Term, 2))
  all_term_vec <- unique(dfLong$Term)
  all_gene_vec <- unique(dfLong$IDs)
  if (length(all_term_vec) <= 12) {
    term_color_all <- brewer.pal(length(all_term_vec), "Set3")
  } else {
    term_color_all <- colorRampPalette(brewer.pal(12, "Set3"))(length(all_term_vec))
  }
  names(term_color_all) <- all_term_vec
  if (length(all_gene_vec) <= 9) {
    gene_color_all <- brewer.pal(length(all_gene_vec), "Pastel1")
  } else {
    gene_color_all <- colorRampPalette(brewer.pal(9, "Pastel1"))(length(all_gene_vec))
  }
  names(gene_color_all) <- all_gene_vec
  all_node_color <- c(gene_color_all, term_color_all)
  dfSankey <- dfSankey %>%
    dplyr::mutate(font_size = dplyr::case_when(
      x == "Term" ~ 3,      
      x == "IDs"  ~ 2      
    ))
  sankeyPlot <- ggplot(data = dfSankey,
                       aes(x = x, stratum = stratum, alluvium = alluvium, y = 1, label = stratum)) +
    scale_y_discrete(expand = c(0, 0)) +
    geom_flow(aes(fill = flowColor), alpha = 0.3, width = 0, knot.pos = 0.1) +
    geom_stratum(aes(fill = stratum), width = 0.05, color = "white") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum), size = font_size),
              hjust = 1, nudge_x = -0.03) +
    scale_size_identity() +
    scale_fill_manual(values = all_node_color, guide = "none") +
    guides(fill = "none", color = "none") +
    theme_minimal() +
    labs(title = category_name, x = "", y = "") +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          plot.margin = unit(c(0, 0, 0, 0), "cm"),
          panel.grid = element_blank(),
          plot.title = element_text(size = 15, face = "bold", hjust = 0.5)) +
    scale_x_discrete(expand = c(0.2, 0, 0, 0))
  base_3color <- c("#E41A1C","#1E90FF","#FF8C00")
  bubbleDf <- dfPlot %>%
    dplyr::mutate(logP = -log10(pvalue)) %>%
    dplyr::arrange(logP) %>%
    dplyr::mutate(Term = factor(Term, levels = unique(Term))) %>%
    dplyr::mutate(Term_num = cumsum(Count) - Count / 2)
  dot_plot <- ggplot(bubbleDf, aes(x = logP, y = Term_num, color = -log10(pvalue))) +
    geom_point(aes(size = Count)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, sum(bubbleDf$Count, na.rm = T))) +
    scale_color_gradient(low = base_3color[2], high = base_3color[1]) +
    scale_radius(range = c(5, 8), name = "Count") +
    guides(color = guide_colorbar(order = 2), size = guide_legend(order = 1)) +
    theme_bw() +
    labs(size = "Count", color = "-log10(pvalue)", y = "", x = "-log10(pvalue)") +
    theme(text = element_text(size = 12 * 1.5),
          axis.title.x = element_text(size = 12),
          axis.text.x = element_text(size = 12),
          legend.title = element_text(size = 12),
          legend.text = element_text(size = 12),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          plot.margin = unit(c(0, 0, 0, 0), "inches"),
          panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
          panel.grid.minor = element_line(color = "grey95", linewidth = 0.2))
  combined_plot <- sankeyPlot + dot_plot + plot_layout(widths = c(2, 1))
  return(combined_plot)
}
categories <- c("BP", "CC", "MF")
for (cat in categories) {
  df_cat <- GO %>% dplyr::filter(ONTOLOGY == cat) %>%
    dplyr::group_by(ONTOLOGY) %>%
    dplyr::arrange(pvalue, .by_group = TRUE) %>%
    dplyr::slice_head(n = 10) %>% 
    dplyr::ungroup()
  if (nrow(df_cat) > 0) {
    p <- plot_GO_category(df_cat, cat)
    if (!is.null(p)) {
      pdf(file = paste0("GO_", cat, ".pdf"), width = 9, height = 6)
      print(p)
      dev.off()
    }
  } 
}
