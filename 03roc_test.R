library(reshape2)
library(ggplot2)
library(gghalves)
library(tidyverse)
library(ggsignif)
library(rstatix)
library(limma)
library(pROC)

setwd("xx")

exp_file <- "xx"
exp_data <- read.delim(exp_file, row.names = 1)
exp_data <- log2(exp_data + 1)

exp_data_t <- t(exp_data)
exp_data_t <- as.data.frame(exp_data_t)
exp_data_t$Sample <- rownames(exp_data_t)

group_file <- "xx"
group <- read.table(group_file, sep = '\t', header = TRUE)
group$Group <- factor(group$Group, levels = c("Normal", "Tumor"))
df <- merge(exp_data_t, group, by = "Sample")
rownames(df) <- df$Sample
df$Sample <- NULL

genes <- c("BCL2", "CASP3", "CASP9", "CYCS", "MAPK1", "MAPK3", "TNF")

bioCol <- if(length(genes) > 10) rainbow(length(genes)) else c("#ED6356", "#41A98E", "#00B4D7", "#EFA73B", "#AC3282", "#F4EE72", "#625D9F", "#A99A59")

roc_pdf <- "xx"
pdf(file = roc_pdf, width = 3.5, height = 3.5)
roc1 <- roc(df[,"Group"], df[[genes[1]]], smooth = FALSE)
aucText <- c(paste0(genes[1], ": ", sprintf("%0.3f", auc(roc1))))
plot(roc1, col = bioCol[1], main = "", lwd = 2)

for (i in 2:length(genes)) {
  roc1 <- roc(df[,"Group"], df[[genes[i]]], smooth = FALSE)
  lines(roc1, col = bioCol[i], lwd = 2)
  aucText <- c(aucText, paste0(genes[i], ": ", sprintf("%0.3f", auc(roc1))))
}

legend("bottomright", aucText, lwd = 2, bty = "n", col = bioCol, cex = 0.56)
dev.off()

data_file <- "xx"
data <- read.table(data_file, sep = '\t', header = TRUE, row.names = 1)
data1 <- as.data.frame(t(log2(data + 1)))
data1 <- rownames_to_column(data1, var = "Sample")

group_val_file <- "xx"
group_val <- read.table(group_val_file, sep = '\t', header = TRUE)
group_val$Group <- as.factor(group_val$Group)

df_val <- merge(data1, group_val, by = "Sample")
rownames(df_val) <- df_val$Sample
df_val$Sample <- NULL

genes_val <- c("DUSP2", "NCF1", "IGF2R", "SCARF1", "GATA2", "MPO", "ANXA1", "NLRP3")

bioCol_val <- if(length(genes_val) > 4) rainbow(length(genes_val)) else c("red", "blue", "green", "yellow")

roc_val_pdf <- "xx"
pdf(file = roc_val_pdf, width = 5, height = 5)
roc1_val <- roc(df_val[,"Group"], df_val[[genes_val[1]]], smooth = TRUE)
aucText_val <- c(paste0(genes_val[1], ": ", sprintf("%0.3f", auc(roc1_val))))
plot(roc1_val, col = bioCol_val[1], main = "Key Gene ROC for GSE124272", lwd = 2)

for (i in 2:length(genes_val)) {
  roc1_val <- roc(df_val[,"Group"], df_val[[genes_val[i]]], smooth = TRUE)
  lines(roc1_val, col = bioCol_val[i], lwd = 2)
  aucText_val <- c(aucText_val, paste0(genes_val[i], ": ", sprintf("%0.3f", auc(roc1_val))))
}

legend("bottomright", aucText_val, lwd = 2, bty = "n", col = bioCol_val)
dev.off()