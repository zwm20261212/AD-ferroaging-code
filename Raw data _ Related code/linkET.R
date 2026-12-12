library(limma)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(linkET)
expFile = "merge.normalize.txt"       
geneFile = "important.genes.txt"      
immFile = "CIBERSORT-Results.txt"      
col_red  = "#FB8072"  
col_blue = "#80B1D3"  
col_gray = "#CCCCCC"  
link_colors = c(
  "Negative" = col_blue,
  "Not" = col_gray,
  "Positive" = col_red
)
rt = read.table(
  expFile,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)
rt = as.matrix(rt)
rownames(rt) = rt[, 1]
exp = rt[, 2:ncol(rt), drop = FALSE]
data = matrix(
  as.numeric(as.matrix(exp)),
  nrow = nrow(exp),
  dimnames = list(rownames(exp), colnames(exp))
)
data = avereps(data)
geneRT = read.table(
  geneFile,
  header = FALSE,
  sep = "\t",
  check.names = FALSE
)
data = data[as.vector(geneRT[, 1]), , drop = FALSE]
group = gsub("(.*)\\_(.*)\\_(.*)", "\\3", colnames(data))
data = data[, group == "Treat", drop = FALSE]
data = t(data)
immune = read.table(
  immFile,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)
sameSample = intersect(rownames(data), rownames(immune))
data = data[sameSample, , drop = FALSE]
immune = immune[sameSample, , drop = FALSE]
immune = immune[, apply(immune, 2, sd) > 0, drop = FALSE]
geneLists = list()
for (i in seq_len(ncol(data))) {
  geneLists[[colnames(data)[i]]] = i
}
geneCor = data.frame()
for (cell in colnames(immune)) {
  if (sd(immune[, cell]) == 0) {
    next
  }
  for (gene in colnames(data)) {
    x = as.numeric(immune[, cell])
    y = as.numeric(data[, gene])
    corT = cor.test(x, y, method = "spearman")
    geneCor = rbind(
      geneCor,
      data.frame(
        spec = gene,
        env = cell,
        r = as.numeric(corT$estimate),
        p = corT$p.value
      )
    )
  }
}
geneCor$pd = ifelse(
  geneCor$p < 0.05,
  ifelse(geneCor$r > 0, "Positive", "Negative"),
  "Not"
)
geneCor$pd = factor(
  geneCor$pd,
  levels = c("Negative", "Not", "Positive")
)
geneCor$r = abs(geneCor$r)
geneCor = geneCor %>%
  mutate(
    rd = cut(
      r,
      breaks = c(-Inf, 0.2, 0.4, 0.6, Inf),
      labels = c("< 0.2", "0.2 - 0.4", "0.4 - 0.6", ">= 0.6")
    )
  )
qcorPlot = qcorrplot(
  correlate(immune, method = "spearman"),
  type = "lower",
  diag = FALSE
) +
  geom_tile() +
  geom_couple(
    aes(colour = pd, size = rd),
    data = geneCor,
    curvature = nice_curvature()
  ) +
  scale_fill_gradient2(
    low = col_blue,
    mid = "#FFFFFF",
    high = col_red,
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1)
  ) +
  scale_size_manual(
    values = c(
      "< 0.2" = 1,
      "0.2 - 0.4" = 2,
      "0.4 - 0.6" = 3,
      ">= 0.6" = 4
    )
  ) +
  scale_colour_manual(
    values = link_colors,
    breaks = c("Negative", "Not", "Positive"),
    labels = c(
      "Negative (p < 0.05)",
      "Not significant (p >= 0.05)",
      "Positive (p < 0.05)"
    ),
    drop = FALSE
  ) +
  guides(
    size = guide_legend(
      title = "abs(Cor)",
      override.aes = list(colour = col_blue),
      order = 2
    ),
    colour = guide_legend(
      title = "Gene-cell correlation",
      override.aes = list(size = 3, linewidth = 2),
      order = 1
    ),
    fill = guide_colorbar(
      title = "Cell-cell cor",
      order = 3
    )
  )
pdf(file = "linkET.pdf", width = 9, height = 7)
print(qcorPlot)
dev.off()