
library(limma)
library(reshape2)
library(ggpubr)
library(glmnet)
library(pROC)
library(PerformanceAnalytics)
expFile = "merge.normalize.txt"     
geneFile = "important.genes.txt"     
diseaseName = "Alzheimer's disease"  
col_green  = "#8DD3C7"  # 青绿色：RGB(141, 211, 199)
col_red    = "#FB8072"  # 珊瑚红：RGB(251, 128, 114)
col_blue   = "#80B1D3"  # 蓝色：RGB(128, 177, 211)
col_purple = "#BEBADA"  # 淡紫色：RGB(190, 186, 218)
groupColors = setNames(
  c(col_green, col_red),
  c("Control", diseaseName)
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
geneVec = as.vector(geneRT[, 1])
sameGene = intersect(geneVec, rownames(data))

if (length(sameGene) == 0) {
  stop("")
}
sampleName = colnames(data)
TypeChar = gsub(
  "(.*)\\_(.*)\\_(.*)",
  "\\3",
  sampleName
)
TypeChar = ifelse(
  TypeChar == "Control",
  "Control",
  diseaseName
)
TypeChar = factor(
  TypeChar,
  levels = c("Control", diseaseName)
)
y = ifelse(TypeChar == "Control", 0, 1)
boxData = t(data[sameGene, , drop = FALSE])
boxRt = cbind(
  as.data.frame(boxData),
  Type = TypeChar
)
boxMelt = melt(boxRt, id.vars = "Type")
colnames(boxMelt) = c("Type", "Gene", "Expression")
p = ggboxplot(
  boxMelt,
  x = "Gene",
  y = "Expression",
  fill = "Type",
  xlab = "",
  ylab = "Gene expression",
  legend.title = "Type",
  palette = groupColors,
  width = 0.6
)
p = p + rotate_x_text(45)
p1 = p + stat_compare_means(
  aes(group = Type),
  method = "wilcox.test",
  symnum.args = list(
    cutpoints = c(0, 0.001, 0.01, 0.05, 1),
    symbols = c("***", "**", "*", " ")
  ),
  label = "p.signif"
)
pdf(file = "boxplot.pdf", width = 8, height = 4.5)
print(p1)
dev.off()
baseColors = c(
  col_green,
  col_red,
  col_blue,
  col_purple,
  "#FDB462",  
  "#B3DE69",  
  "#FCCDE5",  
  "#BC80BD",  
  "#CCEBC5",  
  "#D9D9D9"   
)
if (length(sameGene) <= length(baseColors)) {
  bioCol = baseColors[seq_along(sameGene)]
} else {
  bioCol = c(
    baseColors,
    grDevices::hcl.colors(
      length(sameGene) - length(baseColors),
      palette = "Dark 3"
    )
  )
}
names(bioCol) = sameGene
aucText = character(0)
pdf(file = "ROC.pdf", width = 5.25, height = 5)
for (k in seq_along(sameGene)) {
  x = sameGene[k]
  geneExpr = as.numeric(data[x, ])
  roc1 = roc(y, geneExpr)
  if (k == 1) {
    plot(
      roc1,
      print.auc = FALSE,
      col = bioCol[x],
      legacy.axes = TRUE,
      main = "",
      lwd = 3
    )
  } else {
    plot(
      roc1,
      print.auc = FALSE,
      col = bioCol[x],
      legacy.axes = TRUE,
      main = "",
      add = TRUE,
      lwd = 3
    )
  }
  aucText = c(
    aucText,
    paste0(x, ", AUC=", sprintf("%.3f", as.numeric(roc1$auc)))
  )
}
legend(
  0.5,
  0.55,
  legend = aucText,
  lwd = 3,
  bty = "n",
  cex = 0.8,
  col = unname(bioCol)
)
dev.off()
diseaseSample = sampleName[TypeChar == diseaseName]
corData = t(
  data[sameGene, diseaseSample, drop = FALSE]
)
if (ncol(corData) >= 2) {
  pdf(file = "correlation.pdf", width = 10, height = 10)
  chart.Correlation(
    corData,
    histogram = TRUE,
    pch = 16,
    col = col_blue
  )
  dev.off()
} else {
  message("")
}