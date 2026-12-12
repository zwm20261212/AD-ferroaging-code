library(ggplot2)
library(dplyr)
library(ggrepel)
library(cowplot)
library(tidyr)
library(CMplot)
library(scales)
library(RColorBrewer)
library(viridis)
gfFile = "all_genes_delete_stats.csv"  
posFile = "geneREF.txt"             
featureFile = "important.genes.txt"   
col_green  = "#8DD3C7"
col_red    = "#FB8072" 
col_blue   = "#80B1D3" 
col_purple = "#BEBADA"  
col_gray   = "#CCCCCC"  
col_line   = "#999999"  
base_colors = c(
  col_green,
  col_red,
  col_blue,
  col_purple
)
df <- read.csv(
  gfFile,
  check.names = FALSE,
  row.names = 1
)
posRT <- read.table(
  posFile,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)
df$Gene_name_clean <- ifelse(
  is.na(df$Gene_name) | df$Gene_name == "",
  df$Ensembl_ID,
  df$Gene_name
)
df$neg_log10_fdr <- -log10(pmax(df$Goal_end_FDR, 1e-300))
df$is_significant <- df$Goal_end_FDR < 0.05
df$index <- seq_len(nrow(df))
rt <- merge(
  x = df,
  y = posRT,
  by.x = "Gene_name",
  by.y = "Gene",
  all.x = TRUE,
  sort = FALSE
)
cm_data <- rt[, c("Gene_name", "Chr", "Start", "Goal_end_FDR")]
colnames(cm_data) <- c("Gene", "CHR", "BP", "FDR")
cm_data$CHR <- gsub("chr", "", cm_data$CHR)
cm_data <- cm_data[cm_data$Gene != "", ]
sigRT <- cm_data[cm_data$FDR < 0.05, ]
interGene <- sigRT$Gene
CMplot(
  cm_data,
  plot.type = "m",
  LOG10 = TRUE,
  col = c(col_green, col_blue, col_purple),
  chr.den.col = NULL,
  threshold = 0.05,
  threshold.lwd = 2,
  threshold.col = col_red,
  signal.col = col_red,
  ylab = "-log10(FDR)",
  highlight = interGene,
  highlight.col = col_red,
  highlight.text = interGene,
  highlight.text.col = col_red,
  highlight.cex = 1,
  highlight.text.cex = 0.8,
  file = "pdf",
  file.output = TRUE,
  width = 13,
  height = 8,
  verbose = TRUE
)
file.rename("Rect_Manhtn.FDR.pdf", "01.manhattan.pdf")
df$Signif_group <- ifelse(
  df$is_significant & df$Shift_to_goal_end > 0,
  "Signif+",
  ifelse(
    df$is_significant & df$Shift_to_goal_end < 0,
    "Signif-",
    "Not signif"
  )
)
p_volcano <- ggplot(
  df,
  aes(
    x = Shift_to_goal_end,
    y = neg_log10_fdr,
    color = Signif_group
  )
) +
  geom_point(alpha = 0.6, size = 1.5) +
  xlim(-0.0015, 0.0015) +
  scale_color_manual(
    values = c(
      "Signif+" = col_red,
      "Signif-" = col_blue,
      "Not signif" = col_gray
    )
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = col_purple,
    alpha = 0.8
  ) +
  geom_vline(
    xintercept = 0,
    color = col_line,
    alpha = 0.5
  ) +
  labs(
    x = "Shift",
    y = "-log10(FDR)"
  )
sig_genes <- df %>% filter(is_significant)
p_volcano <- p_volcano +
  geom_text_repel(
    data = sig_genes,
    aes(label = Gene_name_clean),
    size = 2,
    max.overlaps = 50,
    segment.size = 0.2,
    segment.color = col_line,
    box.padding = 0.5
  ) +
  theme_bw()
ggsave(
  "02.vol.pdf",
  p_volcano,
  width = 6.5,
  height = 5
)
top <- df %>%
  slice_max(neg_log10_fdr, n = 20) %>%
  arrange(desc(neg_log10_fdr)) %>%
  mutate(
    Gene = ifelse(
      nchar(Gene_name_clean) > 20,
      paste0(substr(Gene_name_clean, 1, 20), "..."),
      Gene_name_clean
    ),
    Gene = factor(Gene, levels = rev(Gene))
  )
p_top1 <- ggplot(top, aes(x = neg_log10_fdr, y = Gene)) +
  geom_bar(
    stat = "identity",
    fill = col_green
  ) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = "dashed",
    color = col_red
  ) +
  labs(x = "-log10(FDR)", y = "") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.1))
  )
p_top2 <- ggplot(top, aes(x = Shift_to_goal_end, y = Gene)) +
  geom_bar(
    stat = "identity",
    fill = col_red
  ) +
  labs(x = "Shift", y = "") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.1))
  )
p_top3 <- ggplot(top, aes(x = N_Detections, y = Gene)) +
  geom_bar(
    stat = "identity",
    fill = col_blue
  ) +
  labs(x = "Detections", y = "") +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.1))
  )
p_top <- plot_grid(
  p_top1,
  p_top2,
  p_top3,
  nrow = 1,
  rel_widths = c(1.2, 1.2, 1.2)
)
ggsave(
  "03.barplot.pdf",
  p_top,
  width = 10,
  height = 6
)
geneRT <- read.table(
  featureFile,
  header = FALSE,
  sep = "\t",
  check.names = FALSE
)
data <- df[df$Gene_name %in% as.vector(geneRT[, 1]), ]
plot_data <- data %>%
  arrange(desc(neg_log10_fdr)) %>%
  mutate(
    Gene_name = factor(Gene_name, levels = Gene_name)
  )
fdr_threshold <- 0.05
hline_y <- -log10(fdr_threshold)
n_genes <- nrow(plot_data)
if (n_genes == 0) {
  stop("")
}
if (n_genes <= length(base_colors)) {
  my_colors <- base_colors[seq_len(n_genes)]
} else {
  my_colors <- colorRampPalette(base_colors)(n_genes)
}
names(my_colors) <- as.character(plot_data$Gene_name)
p <- ggplot(
  plot_data,
  aes(
    x = Gene_name,
    y = neg_log10_fdr,
    fill = Gene_name
  )
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = hline_y,
    linetype = "dashed",
    color = col_red,
    linewidth = 0.8
  ) +
  scale_fill_manual(
    values = my_colors,
    guide = "none"
  ) +
  geom_text(
    aes(
      x = Gene_name,
      y = -0.1,
      label = Gene_name
    ),
    vjust = 1,
    hjust = 0.5,
    size = 3.5,
    angle = 0,
    colour = ifelse(
      plot_data$Goal_end_FDR < 0.05,
      col_red,
      "black"
    )
  ) +
  labs(
    x = NULL,
    y = "-log10(FDR)",
    title = "Gene Significance"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.15, 0.05))
  )
ggsave(
  "04.featureBar.pdf",
  p,
  width = 7,
  height = 5
)