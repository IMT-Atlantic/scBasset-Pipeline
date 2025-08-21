setwd('D:/Rproject/scATAC/HamsterPlot')

library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(ggplot2)
library(patchwork)
library(GenomicFeatures)
library(rtracklayer)
library(dplyr)
set.seed(1234)

Mau <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/MacrophageUsedForDrawing.rds')

# 所有亚群
CoveragePlot(
  object = Mau,
  assay = 'peaks',
  region = 'NW024429192.1-547943-577028',
  extend.upstream = 40000,
  extend.downstream = 20000,
  group.by = "cluster"
)

# 2+0=Vac while 9=ctrl
Mau@meta.data <- Mau@meta.data %>%
  mutate(
    MajorGroupType = case_when(
      cluster %in% c(0, 2) ~ "Vaccine Major Group",
      cluster == 9 ~ "Control Major Group",
      TRUE ~ "Other"  # 其他亚群标记为Other
    )
  )

# visual exp
Alkbh4 <- CoveragePlot(
  object = Mau,
  assay = 'peaks',
  region = "NW024429206.1-26063211-26063673",
  extend.upstream = 2000,
  extend.downstream = 2000,
  group.by = "MajorGroupType",
  idents = c("Vaccine Major Group", "Control Major Group")  # 仅显示目标分组
)
ggsave("Result/Alkbh4.tiff",width = 5, height = 4, dpi = 800)

Ube2h <- CoveragePlot(
  object = Mau,
  assay = 'peaks',
  region = "NW024429200.1-11276793-11277784",
  extend.upstream = 2000,
  extend.downstream = 2000,
  group.by = "MajorGroupType",
  idents = c("Vaccine Major Group", "Control Major Group")  # 仅显示目标分组
)
ggsave("Result/Ube2h.tiff",width = 5, height = 4, dpi = 800)

Arg1 <- CoveragePlot(
  object = Mau,
  assay = 'peaks',
  region = "NW024429199.1-22268134-22284031",
  extend.upstream = 2000,
  extend.downstream = 2000,
  group.by = "MajorGroupType",
  idents = c("Vaccine Major Group", "Control Major Group")  # 仅显示目标分组
)

Acod1 <- CoveragePlot(
  object = Mau,
  assay = 'peaks',
  region = "NW024429180.1-20116993-20132019",
  extend.upstream = 2000,
  extend.downstream = 2000,
  group.by = "MajorGroupType",
  idents = c("Vaccine Major Group", "Control Major Group")  # 仅显示目标分组
)
ggsave("Result/Acod1.tiff",width = 5, height = 4, dpi = 800)


# batch visual
gene_regions <- list(
  c(name = "Mx1", region = "NW_024429192.1:547,943-577,028"),
  c(name = "Pparg", region = "NW_024429182.1:15,469,481-15,489,925"),
  c(name = "Apoe", region = "NW_024429216.1:10,856,181-10,862,969"),
  c(name = "Oas3", region = "NW_024429206.1:11,923,609-11,947,761"),
  c(name = "TLR1", region = "NW_024429190.1:43,653,224-43,664,086"),
  c(name = "TLR3", region = "NW_024429207.1:8,741,404-8,758,782"),
  c(name = "Trim25", region = "NW_024429191.1:67,111,522-67,136,549"),
  c(name = "IKBKB", region = "NW_024429207.1:28,394,991-28,459,236"),
  c(name = "Ifi30", region = "NW_024429185.1:1,875,564-1,884,100"),
  c(name = "Ifi35", region = "NW_024429191.1:79,025,733-79,038,429"),
  c(name = "IL1b", region = "NW_024429189.1:95,926,778-95,937,021"),
  c(name = "Tnf", region = "NW_024429184.1:105,345,680-105,466,073"),
  c(name = "Tlr3", region = "NW_024429207.1:8,741,404-8,758,782"),
  c(name = "Tlr7", region = "NW_024429188.1:13,757,448-13,795,950"),
  c(name = "Apaf1", region = "NW_024429195.1:76669799-76670732"),
  c(name = "Klf2", region = "NW_024429185.1:3114429-3115492"),
  c(name = "Acot7", region = "NW_024429219.1:4128120-4128957"),
  c(name = "Ube2h", region = "NW_024429200.1:11276793-11277784")
)

for (gene in gene_regions) {
  # 格式化区域名称（移除下划线和逗号）
  formatted_region <- gsub("_", "", gene["region"]) %>%
    gsub(":", "-", .) %>%
    gsub(",", "", .)
  
  # 生成绘图对象
  p <- CoveragePlot(
    object = Mau,
    assay = 'peaks',
    region = formatted_region,
    extend.upstream = 2000,
    extend.downstream = 2000,
    group.by = "MajorGroupType",
    idents = c("Vaccine Major Group", "Control Major Group")
  )
  
  # 保存为TIFF格式
  ggsave(
    filename = paste0('Result/genePeak/', gene["name"], ".tiff"),
    plot = p,
    width = 5,          # 图片宽度5英寸
    height = 4,         # 图片高度5英寸（可根据需求调整）
    dpi = 800,          # 分辨率800dpi
    device = "tiff"     # 指定输出格式
  )
}

# Find different peaks and show them
library(clusterProfiler)
library(org.Mm.eg.db)
library(tidyverse)
library(ChIPseeker)
library(ggrepel)

# 属性转移：处理条件转分组
Macrophage <- Mau
Macrophage <- SetIdent(Macrophage, value = Macrophage@meta.data[["MajorGroupType"]])

# 查找差异peak
# 设置寻找标志peak
DefaultAssay(Macrophage) <- 'peaks'
# 找到的上调基因表示ident1相对于ident2上调
results <- FindMarkers(
  object = Macrophage,
  ident.1 = 'Vaccine Major Group',
  ident.2 = 'Control Major Group',
  min.pct = 0.2,
  test.use = 'LR',
  latent.vars = 'nCount_peaks'
)

# 这里不能用矫正p值 因为通过不了
filtered_results <- dplyr::filter(
  results,
  p_val_adj < 0.05,    # 选择校正后P值小于0.05的特征
  abs(avg_log2FC) > 1, # 选择平均对数2-fold change绝对值大于1的特征
)

# 更改RawData的数据结构 使之更加适用于后期分析(现在看这个之前手写的数据结构调试代码我可真是个甜菜)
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
up <- subset(filtered_results, avg_log2FC > 1)
down <- subset(filtered_results, avg_log2FC <= 1)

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



# check diffpeak distribution
volcano <- cbind(filtered_results, peakAnno_DF)
colnames(volcano) <- make.names(colnames(volcano), unique = TRUE)
# 生成注释频数数据框
annotation_counts <- volcano %>%
  count(annotation) %>%
  mutate(annotation = factor(annotation))
# 创建颜色映射（砖红色对应Promoter <=1kb，其他黑色）
color_mapping <- ifelse(levels(annotation_counts$annotation) == "Promoter (<=1kb)", 
                        "#B22222", "#000000")
# 绘制饼图
plot1 <- ggplot(annotation_counts, aes(x = "", y = n, fill = annotation)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = color_mapping,
                    name = "Annotation Types",
                    guide = guide_legend(
                      ncol = 1,
                      title.position = "top",
                      label.position = "right"
                    )) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "Genomic Annotation Distribution")
plot1
ggsave(filename = 'Result/DiffpeakPieplot.tiff', plot = plot1, width = 6, height = 5, dpi = 800)



# 绘制火山图
volcano <- cbind(filtered_results, peakAnno_DF)
# 添加行名作为新列以便标注
volcano <- volcano[!duplicated(volcano$geneId), ]
volcano$region <- rownames(volcano)
rownames(volcano) <- volcano$geneId
# delete repeated colnames
colnames(volcano) <- make.names(colnames(volcano), unique = TRUE)
plot2 <- ggplot(volcano, aes(avg_log2FC, -log10(p_val_adj))) +
  geom_hline(yintercept = -log10(0.05), lty=4, lwd=0.6, alpha=0.8) +
  geom_vline(xintercept = c(-1, 1), lty=4, lwd=0.6, alpha=0.8) +
  geom_point(aes(size = -log10(p_val_adj), color = -log10(p_val_adj))) +
  scale_color_gradientn(
    colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25")) +
  scale_size_continuous(range = c(1, 4)) +
  scale_y_continuous(expand = expansion(add = c(0, 0.5))) + # 调整顶部留白
  labs(x = "log2(Fold Change)", y = "-log10(Adjusted p-value)") +
  theme(
    panel.border = element_rect(fill=NA, color="black", size=1, linetype="solid"),
    panel.background = element_blank(),
    panel.grid = element_blank(),
    legend.position = c(0.12, 0.65),
    axis.text = element_text(size=12, color="black"),
    axis.title = element_text(size=14, color="black")
  ) +
  geom_text_repel(
    data = subset(volcano, abs(avg_log2FC) > 2 & p_val_adj < 0.05),
    aes(label = region), 
    color = "black",        # 统一标签颜色
    size = 3,               # 标签字号
    max.overlaps = 20,      # 最大重叠标签数
    box.padding = 0.5,      # 标签周围留白
    segment.color = "grey50" # 连接线颜色
  )
plot2
ggsave(filename = 'Result/DiffpeakVolcano.tiff', plot = plot2, width = 7, height = 5, dpi = 800)















