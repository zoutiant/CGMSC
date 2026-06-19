library(TwoSampleMR)
library(snpsettest)
library(survival)
library(survminer)
library(forestplot)
library(org.Hs.eg.db)
library(clusterProfiler)
library(dplyr)
library(ggplot2)

exposure_id <- "xx"
outcome_id <- "xx"
p1_threshold <- 5e-06

exposure_dat <- extract_instruments(exposure_id, p1 = p1_threshold)
outcome_dat <- extract_outcome_data(snps = exposure_dat$SNP, outcomes = outcome_id)

exposure_file <- "xx"
outcome_file <- "xx"
write.csv(exposure_dat, exposure_file, row.names = FALSE)
write.csv(outcome_dat, outcome_file, row.names = FALSE)

dat <- harmonise_data(exposure_dat = exposure_dat, outcome_dat = outcome_dat)

res <- mr(dat, method_list = c("mr_egger_regression", "mr_weighted_median", "mr_ivw_fe", "mr_simple_mode", "mr_weighted_mode"))
res <- generate_odds_ratios(res)

mr_results_file <- "xx"
write.table(res, mr_results_file, sep = "\t", quote = TRUE, col.names = TRUE)

dat2 <- dat

p1 <- mr_scatter_plot(res, dat2)
scatter_pdf <- "xx"
pdf(file = scatter_pdf, width = 6, height = 6)
p1
dev.off()

res_single <- mr_singlesnp(dat2)
single_snp_file <- "xx"
write.csv(res_single, single_snp_file, row.names = FALSE)

forest_pdf <- "xx"
pdf(file = forest_pdf, width = 6, height = 6)
mr_forest_plot(res_single)
dev.off()

funnel_pdf <- "xx"
pdf(file = funnel_pdf, width = 6, height = 6)
mr_funnel_plot(res_single)
dev.off()

res_hete <- mr_heterogeneity(dat)
res_pleio <- mr_pleiotropy_test(dat)

hetero_file <- "xx"
pleio_file <- "xx"
write.table(res_hete, hetero_file, sep = "\t", quote = TRUE, col.names = TRUE)
write.table(res_pleio, pleio_file, sep = "\t", quote = TRUE, col.names = TRUE)

res_loo <- mr_leaveoneout(dat2)
loo_pdf <- "xx"
pdf(file = loo_pdf, width = 4, height = 5)
mr_leaveoneout_plot(res_loo)
dev.off()

head(gene.curated.GRCh38)
SNP_id <- exposure_dat[, c(8, 2, 5)]
colnames(SNP_id) <- c("id", "chr", "pos")
SNP_id <- unique(SNP_id)

snp_sets <- map_snp_to_gene(SNP_id, gene.curated.GRCh38)
snp_sets$sets
snp_sets$map

snp2gene_file <- "xx"
write.table(snp_sets$sets, file = snp2gene_file, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

cox_file <- "xx"
rt <- read.table(cox_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
data <- as.matrix(rt)
HR <- data[, 1:3]
hr <- sprintf("%.3f", HR[, "HR"])
hrLow <- sprintf("%.3f", HR[, "HR.95L"])
hrHigh <- sprintf("%.3f", HR[, "HR.95H"])
pVal <- data[, "pvalue"]
pVal <- ifelse(pVal < 0.001, "<0.001", sprintf("%.3f", pVal))

forestCol <- "red"
clrs <- fpColors(box = forestCol, line = "darkblue", summary = "royalblue")
tabletext <- list(
  c(NA, rownames(HR)),
  append("pvalue", pVal),
  append("Hazard ratio", paste0(hr, "(", hrLow, "-", hrHigh, ")"))
)

forest_out_pdf <- "xx"
pdf(forest_out_pdf, width = 9, height = 4, onefile = FALSE)
forestplot(tabletext,
           rbind(rep(NA, 3), HR),
           col = clrs,
           graphwidth = unit(50, "mm"),
           xlog = TRUE,
           lwd.ci = 4,
           boxsize = 0.2,
           title = "Overall Survival",
           xlab = "Hazard ratio",
           txt_gp = fpTxtGp(ticks = gpar(cex = 1.1), xlab = gpar(cex = 1.25))
)
dev.off()

bioForest <- function(coxFile = "xx", forestFile = "xx", forestCol = "xx") {
  rt <- read.table(coxFile, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  data <- as.matrix(rt)
  HR <- data[, 1:3]
  hr <- sprintf("%.3f", HR[, "HR"])
  hrLow <- sprintf("%.3f", HR[, "HR.95L"])
  hrHigh <- sprintf("%.3f", HR[, "HR.95H"])
  pVal <- data[, "pvalue"]
  pVal <- ifelse(pVal < 0.001, "<0.001", sprintf("%.3f", pVal))
  clrs <- fpColors(box = forestCol, line = "darkblue", summary = "royalblue")
  tabletext <- list(
    c(NA, rownames(HR)),
    append("pvalue", pVal),
    append("Hazard ratio", paste0(hr, "(", hrLow, "-", hrHigh, ")"))
  )
  pdf(file = forestFile, width = 9, height = 6, onefile = FALSE)
  forestplot(tabletext,
             rbind(rep(NA, 3), HR),
             col = clrs,
             graphwidth = unit(50, "mm"),
             xlog = TRUE,
             lwd.ci = 4,
             boxsize = 0.6,
             title = "Overall survival",
             xlab = "Hazard ratio",
             txt_gp = fpTxtGp(ticks = gpar(cex = 1.1), xlab = gpar(cex = 1.25))
  )
  dev.off()
}

bioForest(coxFile = "xx", forestFile = "xx", forestCol = "xx")

gene_file <- "xx"
gene <- read.table(gene_file, sep = "\t", check.names = FALSE, header = TRUE)
gene <- gene[, 1]

hg <- bitr(gene, fromType = "SYMBOL", toType = c("ENTREZID", "ENSEMBL", "SYMBOL"), OrgDb = "org.Hs.eg.db")
id <- hg[, 2]

go1 <- enrichGO(gene, OrgDb = org.Hs.eg.db, ont = 'ALL', pAdjustMethod = 'BH', pvalueCutoff = 1, qvalueCutoff = 1, keyType = 'SYMBOL')
dim(go1)
go_csv <- "xx"
write.csv(go1, file = go_csv)

barplot(go1, showCategory = 20, drop = TRUE)
dotplot(go1, showCategory = 20)

ego <- enrichKEGG(
  gene = id,
  keyType = "kegg",
  organism = 'hsa',
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  qvalueCutoff = 1,
  use_internal_data = TRUE
)

kegg_csv <- "xx"
write.csv(ego, file = kegg_csv)
dim(ego)

kegg_pdf <- "xx"
pdf(file = kegg_pdf, width = 8, height = 6)
barplot(ego, font.size = 15, showCategory = 6, color = "pvalue")
barplot(ego, font.size = 15, showCategory = 8)
dev.off()