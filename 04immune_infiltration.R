library(bseqsc)
library(CIBERSORT)
library(limma)
library(ggplot2)
library(pheatmap)
library(ComplexHeatmap)
library(reshape)
library(tidyr)
library(RColorBrewer)
library(dplyr)
library(ggpubr)

setwd("xx")

results_file <- "xx"
results <- read.table(results_file, sep = ',', row.names = 1, header = TRUE, check.names = FALSE)

group_file <- "xx"
group <- read.table(group_file, sep = '\t', header = TRUE)

result_data <- as.data.frame(results[, 1:22])
result_data$Sample <- rownames(result_data)
result_data <- merge(group[, c("Sample", "Group")], result_data, by = "Sample")

plot_data <- melt(result_data)
colnames(plot_data) <- c("Sample", "Group", "Celltype", "Composition")

manual_colors <- c(
  "B cells naive"                 = "#2775AC",
  "B cells memory"                = "#41A98E",
  "Plasma cells"                  = "#20B7C6",
  "T cells CD8"                   = "#CA2C2C",
  "T cells CD4 naive"             = "#D35400",
  "T cells CD4 memory resting"    = "#EC8663",
  "T cells CD4 memory activated"  = "#C0392B",
  "T cells follicular helper"     = "#847CAB",
  "T cells regulatory (Tregs)"    = "#AA3183",
  "T cells gamma delta"           = "#8E44AD",
  "NK cells resting"              = "#2A9D8F",
  "NK cells activated"            = "#16A085",
  "Monocytes"                     = "#B6B832",
  "Macrophages M0"                = "#2F9A46",
  "Macrophages M1"                = "#27AE60",
  "Macrophages M2"                = "#41A98E",
  "Dendritic cells resting"       = "#2980B9",
  "Dendritic cells activated"     = "#674F81",
  "Mast cells resting"            = "#F7B1AA",
  "Mast cells activated"          = "#EEA63A",
  "Eosinophils"                   = "#79443C",
  "Neutrophils"                   = "#F2692F"
)

group_colors <- c("Tumor" = "#ED6356", "Normal" = "#41A98E")

result_data$Group <- factor(result_data$Group, levels = c("Tumor", "Normal"))
sample_order <- result_data %>% arrange(Group) %>% pull(Sample)
plot_data$Sample <- factor(plot_data$Sample, levels = unique(sample_order))

barplot_pdf <- "xx"
pdf(barplot_pdf, width = 10, height = 6)
ggplot(plot_data, aes(x = Sample, y = Composition, fill = Celltype)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.1) +
  geom_tile(
    data = distinct(plot_data, Sample, Group),
    aes(x = Sample, y = -0.05, fill = Group),
    height = 0.05, inherit.aes = FALSE
  ) +
  scale_fill_manual(
    values = c(manual_colors, group_colors),
    breaks = c(names(manual_colors), names(group_colors))
  ) +
  labs(fill = "Celltype / Group", x = "", y = "Estimated Proportion") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    axis.text = element_text(size = 13),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 10)
  ) +
  scale_y_continuous(expand = c(0.01, 0))
dev.off()

plot_data$Group <- factor(plot_data$Group, levels = c("Tumor", "Normal"))

boxplot_pdf <- "xx"
pdf(boxplot_pdf, height = 6, width = 8)
ggplot(plot_data, aes(x = Celltype, y = Composition)) +
  labs(y = "Cell Proportion", x = NULL) +
  geom_boxplot(aes(fill = Group), position = position_dodge(0.5), width = 0.5, outlier.alpha = 0) +
  scale_fill_manual(values = c("#CA2C2C", "#194E7A")) +
  theme_bw() +
  coord_cartesian(ylim = c(0, 0.75)) +
  theme(
    plot.title = element_text(size = 12, color = "black", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 13),
    axis.title.y = element_text(size = 13),
    axis.text.y = element_text(size = 13),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15)
  ) +
  stat_compare_means(
    aes(group = Group),
    label = "p.signif",
    method = "wilcox.test",
    hide.ns = TRUE,
    label.y = 0.7,
    size = 6
  )
dev.off()