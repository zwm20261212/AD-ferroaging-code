library(caret)
library(DALEX)
library(ggplot2)
library(randomForest)
library(kernlab)
library(kernelshap)
library(pROC)
library(shapviz)
library(xgboost)
library(klaR)
set.seed(12345)
shapMethod = "rf"
inputFile = "data.train.txt"
geneFile = "optimalModelGenes.txt"
col_green = "#8DD3C7"  # 青绿色：RGB(141, 211, 199)
col_red   = "#FB8072"  # 珊瑚红：RGB(251, 128, 114)
col_blue  = "#80B1D3"  # 蓝色：RGB(128, 177, 211)
data = read.table(
  inputFile,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)
geneRT = read.table(
  geneFile,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)
data = data[, c(as.vector(geneRT[, 1]), "Type")]
colnames(data) = gsub("-", "_", colnames(data))
control = trainControl(
  method = "repeatedcv",
  number = 5,
  savePredictions = TRUE
)
model = train(
  Type ~ .,
  data = data,
  method = shapMethod,
  trControl = control
)
fit = permshap(model, data[, -ncol(data)])
shp = shapviz(
  fit,
  X_pred = data[, -ncol(data)],
  X = data[, -ncol(data)],
  interactions = TRUE
)
important = sort(colMeans(abs(shp$S)), decreasing = TRUE)
showVars = names(important)
outNum = min(length(showVars), 10)
write.table(
  important[1:outNum],
  file = "important.genes.txt",
  sep = "\t",
  quote = FALSE,
  col.names = FALSE
)
pdf(file = "barplot.pdf", width = 6, height = 6)
p_bar = sv_importance(
  shp,
  kind = "bar",
  show_numbers = TRUE,
  fill = col_green
) +
  theme_bw()
print(p_bar)
dev.off()
pdf(file = "bee.pdf", width = 7, height = 6)
p_bee = sv_importance(
  shp,
  kind = "beeswarm",
  show_numbers = TRUE
) +
  scale_color_gradient(
    low = col_blue,
    high = col_red,
    name = "Feature value",
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("Low", "High")
  ) +
  theme_bw()
print(p_bee)
dev.off()
pdf(file = "waterfall.pdf", width = 7, height = 5)
p_waterfall = sv_waterfall(
  shp,
  row_id = 1,
  fill_colors = c(col_red, col_blue)
)
print(p_waterfall)
dev.off()
pdf(file = "force.pdf", width = 9, height = 5)
p_force = sv_force(
  shp,
  row_id = 1,
  fill_colors = c(col_red, col_blue)
)
print(p_force)
dev.off()
