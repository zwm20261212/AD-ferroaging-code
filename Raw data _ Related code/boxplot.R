library(reshape2)
library(ggplot2)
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
    "#8DD3C7",  # 青绿色：RGB(141, 211, 199)
    "#FB8072",  # 珊瑚红：RGB(251, 128, 114)
    "#80B1D3"   # 浅蓝色：RGB(128, 177, 211)
  ),
  projects
)
print(project_colors)
bioBoxplot <- function(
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
  Sample <- gsub("(.+)\\_(.+)\\_(.+)", "\\2", rownames(data))
  data <- cbind(as.data.frame(data), Sample, Project)
  rt1 <- melt(data, id.vars = c("Project", "Sample"))
  colnames(rt1) <- c("Project", "Sample", "Gene", "Expression")
  rt1$Project <- factor(rt1$Project, levels = projects)
  p <- ggplot(rt1, mapping = aes(x = Sample, y = Expression)) +
    geom_boxplot(
      aes(fill = Project),
      notch = TRUE,
      outlier.shape = NA
    ) +
    scale_fill_manual(
      values = project_colors,
      breaks = projects,
      drop = FALSE
    ) +
    ggtitle(titleName) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 45,
        vjust = 0.5,
        hjust = 0.5,
        size = 2
      ),
      plot.title = element_text(hjust = 0.5)
    )
  pdf(file = outFile, width = 10, height = 5)
  print(p)
  dev.off()
}
bioBoxplot(
  inputFile = "merge.preNorm.txt",
  outFile = "boxplot.preNorm.pdf",
  titleName = "Before batch correction"
)
bioBoxplot(
  inputFile = "merge.normalize.txt",
  outFile = "boxplot.normalzie.pdf",
  titleName = "After batch correction"
)