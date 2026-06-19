library(org.Hs.eg.db)
library(stringr)
library(BiocGenerics)
library(clusterProfiler)
library(enrichplot)
library(future)
library(future.apply)
library(ggplot2)
library(GseaVis)
library(jjAnno)
library(dplyr)

setwd("xx")

exprSet <- read.delim("xx", row.names = 1)
exprSet <- log2(exprSet + 1)

KEGGgmt <- read.gmt("xx")

batch_cor <- function(gene) {
  y <- as.numeric(exprSet[gene, ])
  rownames <- rownames(exprSet)
  do.call(rbind, future_lapply(rownames, function(x) {
    dd <- cor.test(as.numeric(exprSet[x, ]), y, type = "spearman")
    data.frame(gene = gene, mRNAs = x, cor = dd$estimate, p.value = dd$p.value)
  }))
}

run_keygene_GSEA <- function(gene_symbol, KEGGgmt, OrgDb = "org.Hs.eg.db", outdir = "xx") {
  message("Running GSEA for: ", gene_symbol)
  cor_results <- batch_cor(gene_symbol)
  gene <- cor_results$mRNAs
  gene_df <- data.frame(cor = cor_results$cor, SYMBOL = cor_results$mRNAs)
  geneList <- gene_df$cor
  names(geneList) <- gene_df$SYMBOL
  geneList <- sort(geneList, decreasing = TRUE)
  KEGG_result <- GSEA(geneList, TERM2GENE = KEGGgmt, pvalueCutoff = 1, pAdjustMethod = "BH")
  significant_results <- subset(KEGG_result@result, pvalue < 0.05 & qvalue < 0.25)
  write.table(significant_results, paste0(outdir, gene_symbol, "_GSEA_results.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  res_df <- as.data.frame(KEGG_result@result)
  res_df <- res_df %>% filter(pvalue < 0.05)
  res_df <- res_df %>% arrange(desc(abs(NES))) %>% head(10)
  res_df$Description <- str_replace(res_df$Description, "^HALLMARK_", "")
  wrap_fun <- label_wrap_gen(width = 25)
  res_df$Description_wrapped <- res_df$Description %>%
    str_replace_all("_", " ") %>%
    wrap_fun() %>%
    as.character()
  xmin <- min(res_df$enrichmentScore, na.rm = TRUE) * 0.95
  xmax <- max(res_df$enrichmentScore, na.rm = TRUE) * 1.05
  pdf(paste0(outdir, gene_symbol, "_GSEA_bubble_custom.pdf"), width = 6.5, height = 5.5)
  print(
    ggplot(res_df, aes(x = enrichmentScore, y = reorder(Description_wrapped, setSize))) +
      geom_point(aes(size = setSize, color = p.adjust)) +
      scale_color_gradient(low = "#2775AC", high = "#EC6356") +
      scale_size(range = c(5, 13)) +
      coord_cartesian(xlim = c(xmin, xmax)) +
      labs(
        title = paste0("GSEA of ", gene_symbol),
        x = "enrichmentScore",
        y = NULL,
        color = "p.adjust",
        size = "setSize"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        axis.text = element_text(size = 13),
        axis.title = element_text(size = 16),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16)
      )
  )
  dev.off()
  return(KEGG_result)
}

plot_GSEA_gseaNb <- function(KEGG_result, gene_symbol, outdir = "xx",
                             topN = 5, legend.position = c(0.3, 0.2),
                             curveCol = jjAnno::useMyCol('paired', 3)) {
  df <- KEGG_result@result
  geneSetID <- df %>%
    dplyr::filter(pvalue < 0.05) %>%
    dplyr::arrange(desc(abs(NES))) %>%
    dplyr::slice_head(n = topN) %>%
    dplyr::pull(ID)
  p <- gseaNb(object = KEGG_result,
              geneSetID = geneSetID,
              subPlot = 3,
              rmHt = TRUE,
              legend.position = legend.position,
              curveCol = curveCol)
  pdf(paste0(outdir, gene_symbol, "_GseaVis.pdf"), width = 7, height = 7)
  print(p)
  dev.off()
  message("Plotted GSEA curve for: ", gene_symbol)
}

kegg_res <- run_keygene_GSEA("CASP3", KEGGgmt)
plot_GSEA_gseaNb(kegg_res, "CASP3", legend.position = c(0.42, 0.32), curveCol = c("#EC6353", "#41A98E", "#00B4D7", "#EEA63A", "#AA3183"))

kegg_res <- run_keygene_GSEA("CYCS", KEGGgmt)
plot_GSEA_gseaNb(kegg_res, "CYCS", legend.position = c(0.42, 0.35), curveCol = c("#EC6353", "#41A990", "#00B4D7", "#EEA63A", "#AA3183"))

kegg_res <- run_keygene_GSEA("MAPK3", KEGGgmt)
plot_GSEA_gseaNb(kegg_res, "MAPK3", legend.position = c(0.43, 0.38), curveCol = c("#EC6353", "#41A990", "#00B4D7", "#EEA63A", "#AA3183"))

kegg_res <- run_keygene_GSEA("MAPK1", KEGGgmt)
plot_GSEA_gseaNb(kegg_res, "MAPK1", legend.position = c(0.53, 0.38), curveCol = c("#EC6353", "#41A990", "#00B4D7", "#EEA63A", "#AA3183"))

kegg_res <- run_keygene_GSEA("TNF", KEGGgmt)
plot_GSEA_gseaNb(kegg_res, "TNF", legend.position = c(0.43, 0.35), curveCol = c("#EC6353", "#41A990", "#00B4D7", "#EEA63A", "#AA3183"))

dev.off()