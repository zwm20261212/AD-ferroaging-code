library(limma)
library(reshape2)
library(ggpubr)
library(ggExtra)
expFile = "merge.normalize.txt"      
geneFile = "important.genes.txt"      
immFile = "CIBERSORT-Results.txt"      
col_green  = "#8DD3C7"  
col_red    = "#FB8072"  
col_blue   = "#80B1D3"  
col_purple = "#BEBADA"  
p.col = colorRampPalette(
  c(col_blue, col_purple, col_red)
)(5)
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
Type = gsub("(.*)\\_(.*)\\_(.*)", "\\3", colnames(data))
allData = data[, Type == "Treat", drop = FALSE]
geneRT = read.table(
  geneFile,
  header = FALSE,
  sep = "\t",
  check.names = FALSE
)
for (gene in as.vector(geneRT[, 1])) {
  data = t(allData[gene, , drop = FALSE])
  data = as.data.frame(data)
  immune = read.table(
    immFile,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    row.names = 1
  )
  sameSample = intersect(rownames(immune), rownames(data))
  rt = cbind(
    immune[sameSample, , drop = FALSE],
    data[sameSample, , drop = FALSE]
  )
  outTab = data.frame()
  for (i in colnames(rt)[1:(ncol(rt) - 1)]) {
    x = as.numeric(rt[, gene])
    y = as.numeric(rt[, i])
    if (sd(y) == 0) {
      y[1] = 0.00001
    }
    cor = cor.test(x, y, method = "spearman")

    outVector = cbind(
      Gene = gene,
      Cell = i,
      cor = cor$estimate,
      pvalue = cor$p.value
    )
    outTab = rbind(outTab, outVector)
  }
  write.table(
    outTab,
    file = paste0("corr.", gene, ".result.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  data = read.table(
    paste0("corr.", gene, ".result.txt"),
    header = TRUE,
    sep = "\t",
    check.names = FALSE
  )
  fcolor = function(x, p.col) {
    ifelse(
      x > 0.8, p.col[1],
      ifelse(
        x > 0.6, p.col[2],
        ifelse(
          x > 0.4, p.col[3],
          ifelse(x > 0.2, p.col[4], p.col[5])
        )
      )
    )
  }
  p.cex = seq(2.5, 5.5, length.out = 5)
  fcex = function(x) {
    x = abs(x)
    ifelse(
      x < 0.1, p.cex[1],
      ifelse(
        x < 0.2, p.cex[2],
        ifelse(
          x < 0.3, p.cex[3],
          ifelse(x < 0.4, p.cex[4], p.cex[5])
        )
      )
    )
  }
  data$points.color = fcolor(data$pvalue, p.col)
  data$points.cex = fcex(data$cor)
  data = data[order(data$cor), ]
  pdf(
    file = paste0("Lollipop.", gene, ".pdf"),
    width = 9.5,
    height = 7
  )
  xlim = ceiling(max(abs(data$cor)) * 10) / 10
  layout(
    mat = matrix(c(1, 1, 1, 1, 1, 0, 2, 0, 3, 0), ncol = 2),
    widths = c(8, 2.2),
    heights = c(1, 2, 1, 2, 1)
  )
  par(
    bg = "white",
    las = 1,
    mar = c(5, 18, 3.5, 4),
    cex.axis = 1.5,
    cex.lab = 2
  )
  plot(
    1,
    type = "n",
    xlim = c(-xlim, xlim),
    ylim = c(0.5, nrow(data) + 0.5),
    main = gene,
    xlab = "Correlation Coefficient",
    ylab = "",
    yaxt = "n",
    yaxs = "i",
    axes = FALSE,
    cex.main = 3
  )
  rect(
    par("usr")[1],
    par("usr")[3],
    par("usr")[2],
    par("usr")[4],
    col = "#F5F5F5",
    border = "#F5F5F5"
  )
  grid(
    ny = nrow(data),
    col = "white",
    lty = 1,
    lwd = 2
  )
  segments(
    x0 = data$cor,
    y0 = seq_len(nrow(data)),
    x1 = 0,
    y1 = seq_len(nrow(data)),
    col = col_green,
    lwd = 4
  )
  points(
    x = data$cor,
    y = seq_len(nrow(data)),
    col = data$points.color,
    pch = 16,
    cex = data$points.cex
  )
  text(
    par("usr")[1],
    seq_len(nrow(data)),
    data$Cell,
    adj = 1,
    xpd = TRUE,
    cex = 1.5
  )
  pvalue.text = ifelse(
    data$pvalue < 0.001,
    "<0.001",
    sprintf("%.03f", data$pvalue)
  )
  redcutoff_cor = 0
  redcutoff_pvalue = 0.05
  text(
    par("usr")[2],
    seq_len(nrow(data)),
    pvalue.text,
    adj = 0,
    xpd = TRUE,
    col = ifelse(
      abs(data$cor) > redcutoff_cor &
        data$pvalue < redcutoff_pvalue,
      col_red,
      "black"
    ),
    cex = 1.5
  )
  axis(1, tick = FALSE)
  par(mar = c(0, 4, 3, 4))
  plot(
    1,
    type = "n",
    axes = FALSE,
    xlab = "",
    ylab = ""
  )
  legend(
    "left",
    legend = c("<0.1", "0.1¨C<0.2", "0.2¨C<0.3", "0.3¨C<0.4", "¡Ý0.4"),
    col = col_blue,
    pt.cex = p.cex,
    pch = 16,
    bty = "n",
    cex = 1.3,
    title = "abs(cor)"
  )
  par(
    mar = c(0, 6, 4, 6),
    cex.axis = 1.5,
    cex.main = 2
  )
  barplot(
    rep(1, 5),
    horiz = TRUE,
    space = 0,
    border = NA,
    col = p.col,
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = "pvalue"
  )
  axis(
    4,
    at = 0:5,
    labels = c(1, 0.8, 0.6, 0.4, 0.2, 0),
    tick = FALSE
  )
  dev.off()
}