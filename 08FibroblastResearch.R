setwd('D:/Rproject/scATAC/HamsterPlot')

library(Seurat)
library(Signac)
library(ggplot2)
library(tidyverse)
library(ggplot2)
library(ggsc)
library(Seurat)
library(RColorBrewer)
library(scRNAtoolVis)
library(clusterProfiler)
library(enrichplot)
library(future)
library(org.Mm.eg.db)
library(patchwork)
library(ggrepel)

# data preparation
data <- readRDS("E:/scATAC/scATACMau20240221/ResultRDS/scATACFinal.rds")
data@meta.data$predictedCellType <- as.factor(data@meta.data$predictedCellType)

Fibroblast <- subset(data, subset = predictedCellType == "Fibroblast")

# analyse
Fibroblast <- NormalizeData(Fibroblast)
Fibroblast <- FindVariableFeatures(Fibroblast)
Fibroblast <- ScaleData(Fibroblast)
Fibroblast <- RunPCA(Fibroblast)
Fibroblast <- RunUMAP(Fibroblast, dims = 1:30)  # 基于前30个主成分生成UMAP
Fibroblast <- FindNeighbors(Fibroblast, dims = 1:30)  # 构建KNN图
Fibroblast <- FindClusters(Fibroblast, resolution = 0.5)  # 分辨率参数控制分群数
DimPlot(Fibroblast, 
        reduction = "umap", 
        label = TRUE, 
        label.size = 5,
        group.by = "seurat_clusters") +  # 显示聚类编号
  ggtitle("Clustering by Seurat")

plot1 <- sc_dim(Fibroblast, 
                mapping = aes(bg_colour = ident), 
                geom = geom_bgpoint, 
                pointsize=0.05,
                gap_line_width=.2
) +
  sc_dim_geom_label(geom = shadowtext::geom_shadowtext,
                    color = 'black', bg.color='white')
plot1
ggsave(filename = "Result/Fibroblast.tiff", plot = plot1, width = 6, height = 5, dpi = 800)

# Rename
Fibroblast@meta.data <- Fibroblast@meta.data %>%
  mutate(
    Group = case_when(
      str_detect(dataset, "^hCA04")  ~ "CA04",
      str_detect(dataset, "^hCtrl")  ~ "Ctrl",
      str_detect(dataset, "^hRBD")   ~ "RBD",
      str_detect(dataset, "^hVector") ~ "Vector",
      TRUE ~ NA_character_  # 未匹配的样本标记为NA
    )
  )

table(Fibroblast@meta.data$Group)



saveRDS(Fibroblast, 'E:/scATAC/scATACMau20240221/ResultRDS/Fibroblast.rds') # -----------------------Check Point
Fibroblast <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/Fibroblast.rds')



# show propotion
scobj <- Fibroblast
# 过滤ACTIVITY_snn_res.0.5为0到6，并计算各亚群内组别比例
data <- as.data.frame(table(scobj$Group, scobj$ACTIVITY_snn_res.0.5))
colnames(data) <- c("group", "ACTIVITY_snn_res.0.5", "Freq")
data <- data %>% 
  filter(ACTIVITY_snn_res.0.5 %in% 0:8) %>%  # 保留0-6亚群
  group_by(ACTIVITY_snn_res.0.5) %>%         # 按亚群分组计算比例
  mutate(Total = sum(Freq)) %>% 
  ungroup() %>% 
  mutate(Percent = Freq / Total)

# 调整因子顺序确保正确排序
data$ACTIVITY_snn_res.0.5 <- factor(data$ACTIVITY_snn_res.0.5, levels = 0:6)

# 设置分组颜色（示例颜色，根据实际组数调整）
color <- rep(c("#9a72c7", "#d0bbdb", "#ffa74f", "#fdcd8c", "#ed5f5f","#fca3a3", "#FB8072" ,"#afd3e7"),
             length.out = 10) 

plot <- ggplot(data, aes(x = ACTIVITY_snn_res.0.5, y = Percent, fill = group)) +
  scale_fill_manual(values = color) +
  geom_bar(position = "fill", stat = "identity", color = 'white', alpha = 0.9, width = 0.85) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = NULL, x = NULL, y = NULL) +
  theme(
    panel.background = element_rect(fill = 'transparent'),
    # 添加黑色边框（围绕绘图区域）
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_blank(),
    # 调整横坐标标签倾斜45度
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    legend.text = element_text(size = 14, color = "black")
  ) +
  guides(fill = guide_legend(title = NULL))
plot
ggsave("Result/Fibroblast scATAC Rate.tiff", plot, width = 5, height = 5, dpi = 800)













library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)
library(stringr)
library(future)
library(future.apply)
library(rtracklayer)
library(GenomicRanges)
library(GenomicFeatures)
library(ChIPseeker)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(patchwork)

# 查找差异peak
# 设置寻找标志peak
DefaultAssay(Fibroblast) <- 'peaks'
# 找到的上调基因表示ident1相对于ident2上调
results <- FindMarkers(
  object = Fibroblast,
  ident.1 = 1,
  ident.2 = 2,
  min.pct = 0.2,
  test.use = 'LR',
  latent.vars = 'nCount_peaks'
)

filtered_results <- dplyr::filter(
  results,
  p_val < 0.05,    # 选择校正后P值小于0.05的特征
  abs(avg_log2FC) > 1, # 选择平均对数2-fold change绝对值大于1的特征
)

# 更改RawData的数据结构 使之更加适用于后期分析
splitted_row_names <- strsplit(rownames(filtered_results), split = "-")
filtered_results$chr <- sapply(splitted_row_names, function(x) x[1])
filtered_results$start <- sapply(splitted_row_names, function(x) as.numeric(x[2]))
filtered_results$end <- sapply(splitted_row_names, function(x) {
  cleaned_end <- gsub("\\...\\d+$", "", x[3])
  as.numeric(cleaned_end)
})
rownames(filtered_results) <- NULL
filtered_results <- filtered_results[, !(names(filtered_results) %in% c("Comparison"))]
col_order <- c("chr", "start", "end", setdiff(names(filtered_results), c("chr", "start", "end")))
filtered_results$chr <- gsub(pattern = "NW(\\d+\\.\\d+)", replacement = "NW_\\1", x = filtered_results$chr)
filtered_results$chr <- gsub(pattern = "NC(\\d+\\.\\d+)", replacement = "NC_\\1", x = filtered_results$chr)
filtered_results <- filtered_results[, col_order]
filtered_results$new_row_names <- paste(filtered_results$chr, filtered_results$start, filtered_results$end, sep = ":")
filtered_results$new_row_names <- gsub(":", "-", filtered_results$new_row_names, fixed = TRUE)
duplicated_row_names <- duplicated(filtered_results$new_row_names)
filtered_results <- filtered_results[!duplicated_row_names, ]
rownames(filtered_results) <- filtered_results$new_row_names
filtered_results <- filtered_results[, !(names(filtered_results) %in% c("new_row_names"))]

# 区分上调与下调peak
up <- subset(filtered_results, avg_log2FC > 0)
down <- subset(filtered_results, avg_log2FC < 0)

# 创建基因注释
gtf_path <- "F:/BioBank/Index/Mau.gtf"  # 替换成你的GTF文件路径
txdb <- makeTxDbFromGFF(gtf_path, format="gtf")

# 矩阵转变为可供ChIPseeker使用的对象并进行注释
# 总注释
peaks_gr <- GRanges(
  seqnames = Rle(filtered_results$chr),
  ranges = IRanges(start = filtered_results$start, end = filtered_results$end)
)
anno <- annotatePeak(peaks_gr, 
                     TxDb = txdb,
                     tssRegion = c(-3000, 3000))
peakAnno_DF <- as.data.frame(anno)
# 上调部分注释
peaks_up <- GRanges(
  seqnames = Rle(up$chr),
  ranges = IRanges(start = up$start, end = up$end)
)
anno_up <- annotatePeak(peaks_up, 
                        TxDb = txdb,
                        tssRegion = c(-3000, 3000))
peakAnnoUP_DF <- as.data.frame(anno_up)
# 下调部分注释
peaks_down <- GRanges(
  seqnames = Rle(down$chr),
  ranges = IRanges(start = down$start, end = down$end)
)
anno_down <- annotatePeak(peaks_down, 
                          TxDb = txdb,
                          tssRegion = c(-3000, 3000))
peakAnnoDOWN_DF <- as.data.frame(anno_down)

# 执行富集分析 先定义一个富集函数 输入一个矩阵输出一个GO+KEGG的组合图
enrichment_analysis_and_save_combined_plot <- function(peakAnnoDF) {
  geneList <- as.character(peakAnnoDF$geneId)
  geneIDs <- bitr(geneList, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  geneIDs <- na.omit(geneIDs)  
  ego <- enrichGO(gene = geneIDs$ENTREZID, keyType = "ENTREZID",
                  OrgDb = org.Mm.eg.db, ont = "ALL", pAdjustMethod = "BH", 
                  qvalueCutoff = 0.05)
  kegg <- enrichKEGG(gene = geneIDs$ENTREZID, organism = "mmu",
                     keyType = "kegg", pAdjustMethod = "BH", 
                     qvalueCutoff = 0.05)
  plot1 <- barplot(ego, showCategory=20) + ggtitle("GO Enrichment") + theme(plot.title = element_text(hjust = 0.5))
  plot2 <- dotplot(kegg, showCategory=20) + ggtitle("KEGG Enrichment") + theme(plot.title = element_text(hjust = 0.5))
  plot1+plot2
  ggsave()
}
# 包装函数：在原函数基础上添加保存功能
save_enrichment_plot <- function(peakAnnoDF, name) {
  combined_plot <- enrichment_analysis_and_save_combined_plot(peakAnnoDF)
  output_file <- paste0("Result/", name, "_enrichment.tiff")
  ggsave(
    filename = output_file,
    plot = combined_plot,
    device = "tiff",
    width = 16,
    height = 12,
    units = "in",
    dpi = 300,
    compression = "lzw"
  )
  message(paste("Plot saved as:", output_file))
  return(combined_plot)
}

# 使用示例
save_enrichment_plot(peakAnnoDF = peakAnno_DF, name = "down")
write.csv(peakAnno_DF, 'Fibroblast_down.csv')



# 指定基因表达情况
# 这个基因比较重要的 但是基本没有表达(Tnfsf15就是TL1α)
plot <- FeaturePlot(Fibroblast, 
                    features = 'Tnfsf15',
                    reduction = "umap", 
                    ncol = 1,  
                    pt.size = 0.5,
                    order = TRUE) +  # 高表达值在上层
  plot_annotation(title = "Gene Expression on UMAP")
plot
ggsave("Result/Fibroblast Marker Gene.tiff", plot, width = 12, height = 5, dpi = 800)