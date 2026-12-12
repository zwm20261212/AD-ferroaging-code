
library(ggplot2)
library(ggpubr)
getProjects <- function(inputFile) {
  rt <- read.table(
    inputFile,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    row.names = 1
  )
  unique(gsub("(.*?)\\_.*", "\\1", colnames(rt)))
}
projects <- sort(unique(c(
  getProjects("merge.preNorm.txt"),
  getProjects("merge.normalize.txt")
)))

if (length(projects) != 3) {
  stop("")
}
project_colors <- setNames(
  c(
    "#8DD3C7",  # ÇàÂÌÉ«£ºRGB(141, 211, 199)
    "#FB8072",  # Éºº÷ºì£ºRGB(251, 128, 114)
    "#80B1D3"   # Ç³À¶É«£ºRGB(128, 177, 211)
  ),
  projects
)
project_shapes <- setNames(c(16, 17, 15), projects)
print(project_colors)
bioPCA <- function(
  inputFile = NULL,
  outFile = NULL,
  titleName = NULL
) {
  rt <- read.table(
    inputFile,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    row.names = 1
  )
  data <- t(rt)
  Project <- gsub("(.*?)\\_.*", "\\1", rownames(data))
  data.pca <- prcomp(data)
  pcaPredict <- predict(data.pca)

  PCA <- data.frame(
    PC1 = pcaPredict[, 1],
    PC2 = pcaPredict[, 2],
    Type = factor(Project, levels = projects)
  )
  p1 <- ggscatter(
    data = PCA,
    x = "PC1",
    y = "PC2",
    color = "Type",
    shape = "Type",
    palette = project_colors,
    ellipse = TRUE,
    ellipse.type = "norm",
    ellipse.border.remove = FALSE,
    ellipse.alpha = 0.1,
    size = 2,
    main = titleName,
    legend = "right"
  ) +
    scale_shape_manual(
      values = project_shapes,
      breaks = projects,
      drop = FALSE
    ) +
    theme(
      plot.margin = grid::unit(rep(1.5, 4), "lines"),
      plot.title = element_text(hjust = 0.5)
    )
  pdf(file = outFile, width = 5.5, height = 4.25)
  print(p1)
  dev.off()
}
bioPCA(
  inputFile = "merge.preNorm.txt",
  outFile = "PCA.preNorm.pdf",
  titleName = "Before batch correction"
)
bioPCA(
  inputFile = "merge.normalize.txt",
  outFile = "PCA.normalzie.pdf",
  titleName = "After batch correction"
)
