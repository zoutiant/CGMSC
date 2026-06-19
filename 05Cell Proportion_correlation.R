library(limma)
library(psych)
library(reshape2)
library(pheatmap)

setwd("xx")

expr1 <- read.delim("xx", row.names = 1)
expr1 <- t(as.matrix(log2(expr1 + 1)))
expr1 <- expr1[, c("CASP3", "CYCS", "MAPK1", "MAPK3", "TNF")]

expr2 <- read.table("xx", sep = ',', header = TRUE, row.names = 1, check.names = FALSE)
expr2 <- as.matrix(expr2[, c("B cells naive", "T cells follicular helper", "NK cells resting", "NK cells activated", "Macrophages M2", "Mast cells activated", "Neutrophils")])

expr1 <- expr1[rownames(expr2), ]

cor <- corr.test(expr1, expr2, method = "spearman", adjust = "fdr")
cmt <- cor$r
pmt <- cor$p
cmt.out <- cbind(rownames(cmt), cmt)
pmt.out <- cbind(rownames(pmt), pmt)
df <- melt(cmt, value.name = "cor")
df$pvalue <- as.vector(pmt)
colnames(df) <- c("Gene", "Cell", "corr", "pvalue")
write.table(df, "xx", sep = '\t', row.names = FALSE)

sig_levels <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  else if (p < 0.01) return("**")
  else if (p < 0.05) return("*")
  else return("")
}

sig_matrix <- matrix("", nrow = length(rownames(pmt)), ncol = length(colnames(pmt)))
rownames(sig_matrix) <- rownames(pmt)
colnames(sig_matrix) <- colnames(pmt)

for (i in 1:length(rownames(pmt))) {
  for (j in 1:length(colnames(pmt))) {
    sig_matrix[i, j] <- sig_levels(pmt[i, j])
  }
}

heatmap_data <- melt(cmt)
heatmap_data$p_value <- melt(pmt)$value
heatmap_data$sig <- melt(sig_matrix)$value

pdf("xx")
pheatmap(t(cmt),
         display_numbers = t(sig_matrix),
         number_color = "black",
         color = colorRampPalette(c("#194E7A", "#F2F2F2", "#CA2C2C"))(20),
         fontsize_number = 16,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         main = "Correlation Heatmap",
         angle_col = 45,
         cellwidth = 32,
         cellheight = 32,
         border_color = "black"
)
dev.off()