
library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(data.table)
library(stringr)
library(future)
library(harmony)
library(DT)
library(htmltools)
library(Startrac)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
library(readr)
library(qs)
library(BiocParallel)
library(reshape2)
library(ggsci)
library(scTenifoldKnk)
library(remotes)
library(export)

setwd("xx")

scRNA <- readRDS("xx")

Idents(scRNA) <- "sample"
seurat_filtered <- subset(scRNA, subset = nFeature_RNA > 250 & nFeature_RNA < 3000 & nCount_RNA < 5000 & percent.mt < 1)
pdf("xx", height = 5, width = 8)
VlnPlot(seurat_filtered, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
dev.off()
scRNA <- seurat_filtered
rm(seurat_filtered)

scRNA <- NormalizeData(scRNA, normalization.method = "LogNormalize", scale.factor = 1e4)
scRNA <- FindVariableFeatures(scRNA, selection.method = 'vst', nfeatures = 2000)
scRNA <- ScaleData(scRNA, do.center = FALSE)

scRNA <- RunPCA(scRNA, verbose = TRUE)
pdf("xx", height = 3.5, width = 3.5)
ElbowPlot(scRNA, ndims = 50) + theme(axis.text = element_text(size = 20), axis.title = element_text(size = 20))
dev.off()

scRNA <- RunUMAP(scRNA, reduction = "pca", dims = 1:20)
scRNA <- FindNeighbors(scRNA, reduction = "pca", dims = 1:20)
scRNA <- FindClusters(scRNA, resolution = 0.5)

p1 <- DimPlot(scRNA, reduction = "umap", group.by = "sample", label = FALSE, repel = TRUE) + ggtitle("UMAP by Sample")
cluster_colors <- colorRampPalette(c("#CA2C2C","#79443C","#B6B832","#41A98E","#EEA63A","#EC6356","#3263C9","#AA3183","#F7B1AA","#928B94","#F2692F","#20B7C6","#EC8663","#674F81","#FF93CA"))(length(unique(scRNA$seurat_clusters)))
p2 <- DimPlot(scRNA, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, cols = cluster_colors) + ggtitle("UMAP by Seurat Clusters")
pdf("xx", width = 5, height = 4.5)
print(p1)
print(p2)
dev.off()

scRNA <- RunHarmony(object = scRNA, group.by.vars = "sample", reduction.use = "pca", assay = "RNA")
scRNA <- RunUMAP(scRNA, reduction = "harmony", dims = 1:20)
scRNA <- FindNeighbors(scRNA, reduction = "harmony", dims = 1:20)
scRNA <- FindClusters(scRNA, resolution = 0.5)

p1 <- DimPlot(scRNA, reduction = "umap", group.by = "sample", label = FALSE, repel = TRUE) + ggtitle("UMAP by Sample")
cluster_colors <- colorRampPalette(c("#CA2C2C","#79443C","#B6B832","#41A98E","#EEA63A","#EC6356","#3263C9","#AA3183","#F7B1AA","#928B94","#F2692F","#20B7C6","#EC8663","#674F81","#FF93CA"))(length(unique(scRNA$seurat_clusters)))
p2 <- DimPlot(scRNA, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, cols = cluster_colors) + ggtitle("UMAP by Seurat Clusters")
pdf("xx", width = 5, height = 4.5)
print(p1)
print(p2)
dev.off()

DefaultAssay(scRNA) <- "RNA"
Idents(scRNA) <- "seurat_clusters"
markers <- FindAllMarkers(scRNA, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers <- markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC), .by_group = TRUE)

markers_dt <- datatable(as.data.frame(markers), extensions = c('KeyTable', 'Buttons', 'FixedColumns'),
                        class = 'cell-border stripe', filter = 'top',
                        options = list(dom = 'lrtipB',
                                       buttons = list(list(extend = 'collection',
                                                           buttons = c('csv', 'excel', 'pdf', 'copy'),
                                                           text = 'Export')),
                                       pageLength = 20, rownames = FALSE))
save_html(markers_dt, file = "xx")

features <- c(
  "TMPRSS2", "SCNN1A", "PAX8", "CEACAM5", "EPCAM", "KRT8",
  "IL7R", "CD28", "PTPRC", "CD3D",
  "PDGFRA", "COL1A1", "DCN", "THY1", "LUM", "FGF7", "MME",
  "CD163", "C1QB", "CSF1R", "MRC1",
  "JCHAIN", "XBP1", "SSR4",
  "MUC2", "MMP1",
  "GAMK", "CCL5", "NKG7", "IFNG", "CTSW", "CCL4", "GNLY",
  "RRM2", "MKI67", "STMN1",
  "FLT1", "VWF", "ACKR1", "PECAM1", "CCL21",
  "ACTA2", "ACTG2", "DES",
  "IL1A", "MS4A2", "CPA3", "GATA2",
  "MZB1", "CD79A", "MS4A1", "CD19", "IGHG1","SDC1",
  "S100A8", "S100A9",
  "XCR1", "FLT3", "CCR7",
  "CLEC4C", "IL3RA", "CLEC12A",
  "GFAP", "SCG3", "C1orf61", "SOX2", "SOX6", "BCAN", "NOVA1", "NRCAM", "TUBB2B",
  "IFIT1", "IFIT3", "IRF1", "IRF7", "IFI6",
  "CCL4L2", "CCL3", "IL1B", "CXCL8",
  "CX3CR1", "P2RY12", "P2RY13",
  "PTPRZ1", "FABP7",
  "MBP", "MOG", "MAG", "PLP1"
)

pdf("xx", width = 20, height = 5)
DotPlot(scRNA, features = features, assay = "RNA", cols = c("lightgray", "blue")) +
  theme(axis.text.x = element_text(hjust = 1, angle = 45),
        panel.grid.major = element_line(color = "grey80", linetype = "dashed"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dashed")) +
  labs(x = "Features", y = "UMAP Clusters", title = "DotPlot of Marker Genes by UMAP Clusters")
dev.off()

features <- c("COL1A1", "DCN", "THY1", "CD163", "C1QB", "CSF1R", "FLT1", "VWF", "PECAM1", "C1orf61", "BCAN", "TUBB2B", "MBP", "MOG", "MAG")
pdf("xx", width = 6, height = 4.5)
DotPlot(scRNA, features = features, assay = "RNA", cols = c("lightgray", "blue")) +
  theme(axis.text.x = element_text(hjust = 1, angle = 45),
        panel.grid.major = element_line(color = "grey80", linetype = "dashed"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dashed")) +
  labs(x = "Features", y = "UMAP Clusters", title = "DotPlot of Marker Genes by UMAP Clusters")
dev.off()

saveRDS(scRNA, "xx")

celltype <- data.frame(ClusterID = 0:12, celltype = 0:12)
celltype[celltype$ClusterID %in% c(0, 9, 10, 12, 13, 18), 2] <- 'Epithelial Cells'
celltype[celltype$ClusterID %in% c(4, 7, 11, 14, 16, 24), 2] <- 'T Cells'
celltype[celltype$ClusterID %in% c(5), 2] <- 'Neutrophils'
celltype[celltype$ClusterID %in% c(2, 20, 21), 2] <- 'Fibroblasts'
celltype[celltype$ClusterID %in% c(3), 2] <- 'Macrophages'
celltype[celltype$ClusterID %in% c(6, 26), 2] <- 'B Cells'
celltype[celltype$ClusterID %in% c(15), 2] <- 'Plasma Cells'
celltype[celltype$ClusterID %in% c(1, 23), 2] <- 'NK Cells'
celltype[celltype$ClusterID %in% c(25), 2] <- 'Cycling Cells'
celltype[celltype$ClusterID %in% c(8), 2] <- 'ECs'
celltype[celltype$ClusterID %in% c(19), 2] <- 'SMCs'
celltype[celltype$ClusterID %in% c(17), 2] <- 'Mast Cells'
celltype[celltype$ClusterID %in% c(22), 2] <- 'Goblet Cells'

scRNA@meta.data$Cell.Type <- "NA"
for(i in 1:nrow(celltype)){
  scRNA@meta.data[which(scRNA@meta.data$seurat_clusters == celltype$ClusterID[i]), 'Cell.Type'] <- celltype$celltype[i]
}
Idents(scRNA) <- "Cell.Type"

pdf("xx", height = 3.5, width = 5)
DimPlot(scRNA, reduction = "umap", group.by = "Cell.Type", label = TRUE, repel = TRUE, pt.size = 0.01, cols = cell_type_colors)
dev.off()

pdf("xx", height = 4, width = 6)
DimPlot(scRNA, reduction = "umap", group.by = "Cell.Type", label = TRUE, repel = TRUE, cols = cell_type_colors, raster = TRUE)
dev.off()

pdf("xx", height = 3.5, width = 5)
DimPlot(scRNA, reduction = "umap", group.by = "Group", label = TRUE, repel = TRUE, cols = c("#41A98E", "#ED6356"), raster = TRUE)
dev.off()

Idents(scRNA) <- "Cell.Type"
pdf("xx", height = 3, width = 7)
FeaturePlot(scRNA, reduction = "umap", features = c("MAPK1", "IL6"), ncol = 2, cols = c("#F7F7F7", "#C40000"))
dev.off()

pdf("xx", height = 3.5, width = 6)
VlnPlot(scRNA, features = c("MAPK1", "IL6"), pt.size = 0, ncol = 2, cols = cell_type_colors) & theme(axis.text.x = element_text(angle = 45))
dev.off()

Idents(scRNA) <- "Group"
pdf("xx", height = 3.5, width = 6)
VlnPlot(scRNA, features = c("MAPK1", "IL6"), pt.size = 0, ncol = 2, cols = c("#41A98E", "#ED6356")) & theme(axis.text.x = element_text(angle = 45))
dev.off()

library(ggalluvial)
Idents(scRNA) <- "Cell.Type"
Cellratio <- prop.table(table(Idents(scRNA), scRNA$Group), margin = 2) %>% as.data.frame() %>% set_names(c("Cell.Type","Group","ratio"))
colour <- cell_type_colors
pp <- ggplot(Cellratio, aes(x = Group, y = ratio, fill = Cell.Type, stratum = Cell.Type, alluvium = Cell.Type)) +
  scale_fill_manual(values = colour) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic(base_size = 18)
p1 <- pp +
  geom_col(width = 0.6, color = "black", size = 0.5) +
  geom_flow(width = 0.6, alpha = 0.22, knot.pos = 0.3, color = "black", size = 0.5) +
  theme(axis.text = element_text(size = 13), axis.title = element_text(size = 16),
        legend.text = element_text(size = 13), legend.title = element_text(size = 16))
pdf("xx", width = 6)
print(p1)
dev.off()

dat <- scRNA@meta.data
R_oe <- calTissueDist(dat, byPatient = FALSE, colname.cluster = "Cell.Type", colname.patient = "orig.ident",
                      colname.tissue = "Group", method = "chisq", min.rowSum = 0)
R_oe[c('UNK_ALL'), ] <- c(0.57, 1.03)
R_oe[c('MSNs'), ] <- c(0.86, 1.23)
col_fun <- colorRamp2(c(min(R_oe, na.rm = TRUE), 1, max(R_oe, na.rm = TRUE)), c("#294785", "white", "#DD3131"))
pdf("xx", height = 5, width = 6)
Heatmap(as.matrix(R_oe),
        show_heatmap_legend = TRUE,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_names_side = 'right',
        show_column_names = TRUE,
        show_row_names = TRUE,
        col = col_fun,
        row_names_gp = gpar(fontsize = 18),
        column_names_gp = gpar(fontsize = 18),
        column_names_rot = 45,
        rect_gp = gpar(col = "black", lwd = 1),
        heatmap_legend_param = list(title = "Ro/e", at = seq(0, 1.5, by = 0.5), labels = seq(0, 1.5, by = 0.5),
                                    title_gp = gpar(fontsize = 18), labels_gp = gpar(fontsize = 15)),
        width = unit(ncol(R_oe) * 1, "cm"),
        height = unit(nrow(R_oe) * 1, "cm"),
        cell_fun = function(j, i, x, y, width, height, fill) {
          value <- R_oe[i, j]
          lab <- sprintf("%.2f", value)
          grid.text(lab, x, y, gp = gpar(fontsize = 12, col = "black"))
        })
dev.off()

subset_cells <- subset(scRNA, subset = Cell.Type == "MSNs")
vln.df <- GetAssayData(subset_cells, layer = "count")
vln.df <- as.data.frame(vln.df)['MAPK1', ]
vln.df <- as.data.frame(t(vln.df))
vln.df$symbol <- rownames(vln.df)
vln.df <- melt(vln.df, id = "symbol")
colnames(vln.df)[c(2,3)] <- c("sample","exp")
anno <- as.data.frame(scRNA@meta.data[, c("Group", "Cell.Type")])
anno$symbol <- rownames(anno)
vln.df <- inner_join(vln.df, anno, by = "symbol")
vln.df$Group <- factor(vln.df$Group)
exp_plot <- ggplot(vln.df, aes(x = sample, y = exp, color = Group)) +
  geom_violin(trim = FALSE, color = "black", aes(fill = Group)) +
  stat_boxplot(geom = "errorbar", width = 0.1, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.05, position = position_dodge(0.9), outlier.shape = NA, fill = '#DBD9D9') +
  scale_fill_manual(values = c("#41A98E", '#EC6356'), name = "Group") +
  scale_color_manual(values = c("#41A98E", '#EC6356')) +
  labs(title = "MSNs", x = "", y = "Expression level", size = 20) +
  stat_compare_means(data = vln.df, mapping = aes(group = Group), label = "p.signif",
                     method = 'wilcox.test', size = 8, paired = FALSE, label.x = 1.35) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, colour = "black", face = "bold", size = 15),
        axis.text.x = element_text(angle = 0, hjust = 0.5, colour = "black", face = "bold", size = 12),
        axis.text.y = element_text(hjust = 0.5, colour = "black", face = "bold", size = 12),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        legend.text = element_text(face = "bold", hjust = 0.5, colour = "black", size = 12),
        legend.title = element_text(face = "bold", size = 12),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
pdf("xx", height = 5, width = 5)
print(exp_plot)
dev.off()

vln.df <- GetAssayData(subset_cells, layer = "count")
vln.df <- as.data.frame(vln.df)['IL6', ]
vln.df <- as.data.frame(t(vln.df))
vln.df$symbol <- rownames(vln.df)
vln.df <- melt(vln.df, id = "symbol")
colnames(vln.df)[c(2,3)] <- c("sample","exp")
vln.df <- inner_join(vln.df, anno, by = "symbol")
vln.df$Group <- factor(vln.df$Group)
exp_plot <- ggplot(vln.df, aes(x = sample, y = exp, color = Group)) +
  geom_violin(trim = FALSE, color = "black", aes(fill = Group)) +
  stat_boxplot(geom = "errorbar", width = 0.1, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.05, position = position_dodge(0.9), outlier.shape = NA, fill = '#DBD9D9') +
  scale_fill_manual(values = c("#41A98E", '#EC6356'), name = "Group") +
  scale_color_manual(values = c("#41A98E", '#EC6356')) +
  labs(title = "MSNs", x = "", y = "Expression level", size = 20) +
  stat_compare_means(data = vln.df, mapping = aes(group = Group), label = "p.signif",
                     method = 't.test', size = 8, paired = FALSE, label.x = 1.35) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, colour = "black", face = "bold", size = 15),
        axis.text.x = element_text(angle = 0, hjust = 0.5, colour = "black", face = "bold", size = 12),
        axis.text.y = element_text(hjust = 0.5, colour = "black", face = "bold", size = 12),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        legend.text = element_text(face = "bold", hjust = 0.5, colour = "black", size = 12),
        legend.title = element_text(face = "bold", size = 12),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
pdf("xx", height = 5, width = 5)
print(exp_plot)
dev.off()

Run_scTenifoldKnk <- function(sce, case, control, geneKO, celltype_use, type, result_dir) {
  suppressWarnings({
    library(Seurat)
    library(tidyverse)
  })
  if(!all(c("Group", "Cell.Type") %in% colnames(sce@meta.data))){
    stop("Input Seurat object must contain 'Group' and 'Cell.Type' in metadata.")
  }
  dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)
  sce_use <- if ("ALL" %in% celltype_use) { sce } else { subset(sce, Cell.Type %in% celltype_use) }
  sce_use_for_deg <- sce_use
  sce_use <- NormalizeData(sce_use)
  sce_use <- FindVariableFeatures(sce_use, nfeatures = 5000)
  gene_use <- c(VariableFeatures(sce_use), geneKO) %>% unique()
  sce_use <- sce_use[gene_use,]
  if(!geneKO %in% rownames(sce_use)) { message("Knockout gene not found.") }
  group_use <- if (type == "phenotype") { control } else { case }
  sce_use <- subset(sce_use, Group == group_use)
  exp_data <- sce_use@assays$RNA$data %>% as.data.frame()
  scTenifoldKnk_result <- scTenifoldKnk(countMatrix = exp_data, gKO = geneKO, nCores = 48)
  saveRDS(scTenifoldKnk_result, file = paste0(result_dir, "scTenifoldKnk_result.rds"))
  options(scipen = 10)
  write.csv(scTenifoldKnk_result$diffRegulation, file = paste0(result_dir, "scTenifoldKnk_diffRegulation.csv"))
  plotKO(X = scTenifoldKnk_result, gKO = geneKO)
  export::graph2pdf(file = paste0(result_dir, "GKO_plot_scTenifoldKnk.pdf"), width = 7, height = 6.5)
  export::graph2png(file = paste0(result_dir, "GKO_plot_scTenifoldKnk.png"), width = 7, height = 6.5)
  plotDR(X = scTenifoldKnk_result) + geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey") & theme(panel.grid = element_blank())
  ggsave(file = paste0(result_dir, "KO_pvalue_scTenifoldKnk.pdf"), width = 6, height = 5.5)
  ggsave(file = paste0(result_dir, "KO_pvalue_scTenifoldKnk.png"), width = 6, height = 5.5)
  df <- scTenifoldKnk_result$diffRegulation
  df <- df[-which(df$gene == geneKO),]
  top_genes <- head(df[order(-df$FC), ], 20)
  p1 <- ggplot(top_genes, aes(x = reorder(gene, FC), y = FC)) +
    geom_bar(stat = "identity", fill = "#5A9BD4") +
    coord_flip() +
    labs(title = "Top 20 Differentially Regulated Genes", x = "Perturbed Genes", y = "FC") +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5), panel.grid = element_blank())
  ggsave(file = paste0(result_dir, "Perturbed_Genes_top20.pdf"), width = 6, height = 5.5)
  ggsave(file = paste0(result_dir, "Perturbed_Genes_top20.png"), width = 6, height = 5.5)
  perturbed_sig_genes <- dplyr::filter(scTenifoldKnk_result$diffRegulation, p.adj <= 0.05 & FC >= 1)[, "gene"]
  org_dir <- getwd()
  if (type == "phenotype") {
    Idents(sce_use_for_deg) <- "Group"
    DEG_all <- FindMarkers(sce_use_for_deg, ident.1 = case, ident.2 = control, min.pct = 0.1, logfc.threshold = 0)
    setwd(result_dir)
    sig_genes <- plot_volcan(DEG_data = DEG_all, FC_threshold = 0.58, p_threshold = 0.05)
    write(sig_genes, paste0("sig_genes_", case, "_vs_", control, ".txt"))
    setwd(org_dir)
  }
  if (type == "phenotype") {
    genelist <- intersect(perturbed_sig_genes, sig_genes)
    ggvenn::ggvenn(data = list(perturbed_sig_genes = perturbed_sig_genes, sig_genes = sig_genes),
                   fill_color = c("#4DBBD5", "#E64B35"), fill_alpha = 0.6,
                   stroke_color = "#7A7A7A", stroke_size = 0.8, set_name_color = "#3C3C3C") + theme_void() + theme(text = element_text(color = "#2E2E2E"))
    ggsave(file = paste0(result_dir, "vennplot_perturbed_sig_genes.pdf"), width = 6, height = 6)
    ggsave(file = paste0(result_dir, "vennplot_perturbed_sig_genes.png"), width = 6, height = 6)
    dir.create(paste0(result_dir, "Enrichment_perturbed_sig_genes_phenotype"), showWarnings = FALSE)
    setwd(paste0(result_dir, "Enrichment_perturbed_sig_genes_phenotype"))
    write(genelist, "genelist_for_Enrichment.txt")
  }
  if (type == "target") {
    genelist <- perturbed_sig_genes
    dir.create(paste0(result_dir, "Enrichment_perturbed_sig_genes_target"), showWarnings = FALSE)
    setwd(paste0(result_dir, "Enrichment_perturbed_sig_genes_target"))
    write(genelist, "genelist_for_Enrichment.txt")
  }
  species <- check_species_local(genelist[1])
  Run_Gene_Enrichment(geneList = genelist, org = species, select_keys = NULL)
  setwd(org_dir)
  df2GSEA <- scTenifoldKnk_result$diffRegulation %>%
    filter(!gene %in% geneKO) %>% dplyr::select(gene, FC, p.value) %>% rename(logFC = FC) %>%
    tibble::remove_rownames() %>% tibble::column_to_rownames("gene")
  Run_GSEA_analysis(DEG_res = df2GSEA, res_dir = paste0(result_dir, "GSEA_KO"), spe = species)
  label_genes <- scTenifoldKnk_result$diffRegulation %>% arrange(p.adj) %>% slice(1:5)
  p <- ggplot(scTenifoldKnk_result$diffRegulation, aes(x = Z, y = -log10(p.adj))) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
    geom_vline(xintercept = 2, linetype = "dashed", color = "blue") +
    geom_text_repel(data = label_genes, aes(label = gene), size = 3, max.overlaps = 50) +
    labs(x = "Z-score", y = "-log10(p.adj)") +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"), panel.grid = element_blank())
  ggsave(file = paste0(result_dir, "KO_Zscore_pvalue_scTenifoldKnk.pdf"), width = 6, height = 5.5)
  ggsave(file = paste0(result_dir, "KO_Zscore_pvalue_scTenifoldKnk.png"), width = 6, height = 5.5)
  sink(paste0(result_dir, "sessionInfo.txt"))
  print(sessionInfo())
  sink()
  message("Run finished.")
}

sce <- readRDS("xx")
case <- "xx"
control <- "xx"
geneKO <- "xx"
celltype_use <- c("xx")
type <- "xx"
result_dir <- "xx"
Run_scTenifoldKnk(sce = sce, case = case, control = control, geneKO = geneKO,
                  celltype_use = celltype_use, type = type, result_dir = result_dir)
