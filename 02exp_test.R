library(reshape2)
library(ggplot2)
library(gghalves)
library(tidyverse)
library(ggpubr)
library(ggsignif)
library(rstatix)
library(limma)
library(dplyr)

setwd("xx")
library(ggpubr)
library(reshape2)
library(dplyr)

exp_file <- "xx"
exp_data <- read.delim(exp_file, row.names = 1)

gene_list <- c("BCL2", "CASP3", "CASP9", "CYCS", "MAPK1", "MAPK3", "TNF")

exp_data <- exp_data[rownames(exp_data) %in% gene_list, ]
exp_data <- log2(exp_data + 1)

exp_data_t <- t(exp_data)
exp_data_t <- as.data.frame(exp_data_t)
exp_data_t$Sample <- rownames(exp_data_t)

group_file <- "xx"
group_data <- read.table(group_file, sep = '\t', header = TRUE)

merged_data <- merge(exp_data_t, group_data, by.x = "Sample", by.y = "Sample")

merged_data$Group <- factor(
  merged_data$Group,
  levels = c("Tumor", "Normal")
)

long_data <- melt(
  merged_data,
  id.vars = c("Sample", "Group"),
  variable.name = "Gene",
  value.name = "Expression"
)

long_data$Gene <- factor(long_data$Gene, levels = gene_list)

plot_data <- long_data

pdf_file <- "xx"
pdf(pdf_file, width = 8, height = 5)
ggviolin(
  plot_data,
  x = "Gene",
  y = "Expression",
  fill = "Group",
  add = "boxplot",
  palette = c("Normal" = "#194E7A", "Tumor" = "#CA2C2C"),
  position = position_dodge(width = 1),
  scale = "width"
) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
    axis.text.y = element_text(size = 16),
    axis.title = element_text(face = "bold", size = 18),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 18),
    plot.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  ) + stat_compare_means(
    aes(group = Group),
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    size = 7,
    label.y = 8.8
  )
dev.off()