setwd('D:/Rproject/scATAC/HamsterPlot')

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

Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/AMnew20250324.rds')

# 查找差异peak
DefaultAssay(Macrophage) <- 'peaks'
# 找到的上调基因表示ident1相对于ident2上调
results <- FindMarkers(
  object = Macrophage,
  ident.1 = 0,
  ident.2 = 9,
  min.pct = 0.2,
  test.use = 'LR',
  latent.vars = 'nCount_peaks'
)

filtered_results <- dplyr::filter(
  results,
  p_val_adj < 0.05,    
  abs(avg_log2FC) > 1, 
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
gtf_path <- "F:/BioBank/Index/Mau.gtf"  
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
  plot1 <- barplot(ego, showCategory=7) + ggtitle("GO Enrichment") + theme(plot.title = element_text(hjust = 0.5))
  plot2 <- dotplot(kegg, showCategory=7) + ggtitle("KEGG Enrichment") + theme(plot.title = element_text(hjust = 0.5))
  combined_plot <- plot1 + plot2  # 使用patchwork组合图形
  return(combined_plot)
}
# 包装函数：在原函数基础上添加保存功能
save_enrichment_plot <- function(peakAnnoDF, name) {
  combined_plot <- enrichment_analysis_and_save_combined_plot(peakAnnoDF)
  output_file <- paste0("Result/", name, "_enrichment.tiff")
  ggsave(
    filename = output_file,
    plot = combined_plot,
    device = "tiff",
    width = 12,
    height = 6,
    units = "in",
    dpi = 300,
    compression = "lzw"
  )
  message(paste("Plot saved as:", output_file))
  return(combined_plot)
}


save_enrichment_plot(peakAnnoDF = peakAnnoUP_DF, name = "up")
