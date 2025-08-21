setwd('D:/Rproject/scATAC/HamsterPlot')

library(Seurat)
library(Signac)
library(SingleR)
library(ggplot2)
library(dplyr)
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
library(tidyr)
library(ggrepel)

Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/AMnew20250324.rds')
TFscore <- read.csv("E:/scATAC/scATACMau20240221/TFscoreFromCNNCensus/transcription_factors_activity.csv")

# TF矩阵结构修正
row_names <- TFscore[, 1]
rownames(TFscore) <- row_names
TFscore <- TFscore[, -1]

# 提取关键信息与TF矩阵匹配
metadata <- Macrophage@meta.data
metadata$orig.ident <- as.character(metadata$dataset)
metadata$mergedGroup <- sapply(metadata$orig.ident, function(x) {
  if(startsWith(x, "hVector")) {
    sub("([a-zA-Z-]+)\\d*", "\\1", x)
  } else {
    gsub("_\\d+$", "", x)
  }
})
Macrophage@meta.data <- metadata
metadata <- Macrophage@meta.data
metadata$cluster <- as.character(Macrophage@active.ident)

# 矩阵合并
TFscore$rownames <- rownames(TFscore)
metadata$rownames <- rownames(metadata)
TFdata <- merge(TFscore, metadata, by = "rownames")
rownames(TFdata) <- TFdata$rownames
TFdata$rownames <- NULL

# 只选择"hCtrl"和"hRBD"组的数据进行差异检验
subset_data <- TFdata[TFdata$mergedGroup %in% c("hCtrl", "hRBD"), ]
subset_data <- na.omit(subset_data)
str(subset_data)

# 进行差异检查 正态性通过首选T检验 否则采用MWU检验
results <- sapply(names(subset_data), function(column_name) {
  if (column_name != "mergedGroup" && is.numeric(subset_data[[column_name]])) {
    group_data <- split(subset_data[[column_name]], subset_data$mergedGroup)
    if (length(group_data[[1]]) >= 2 && length(group_data[[2]]) >= 2) {
      
      # 计算均值
      mean_group1 <- mean(group_data[[1]])
      mean_group2 <- mean(group_data[[2]])
      
      # 计算倍数变化
      if (mean_group2 == 0) {
        fold_change <- Inf  # 处理均值为0的情况，避免除以零
      } else {
        fold_change <- mean_group1 / mean_group2
      }
      
      # 正态性检验
      shapiro_p1 <- shapiro.test(group_data[[1]])$p.value
      shapiro_p2 <- shapiro.test(group_data[[2]])$p.value
      
      if (shapiro_p1 > 0.05 && shapiro_p2 > 0.05) {
        # 如果两组数据都符合正态分布，使用t检验
        test_result <- t.test(subset_data[[column_name]] ~ subset_data$mergedGroup)
        test_type <- "t_test"
      } else {
        # 如果任一组数据不符合正态分布，使用Mann-Whitney U检验
        test_result <- wilcox.test(subset_data[[column_name]] ~ subset_data$mergedGroup)
        test_type <- "Mann-Whitney"
      }
      
      # 根据倍数变化来判断上调或下调
      direction <- ifelse(fold_change > 1, "upregulated", "downregulated")
      
      return(c("Test" = test_type, 
               "P_value" = test_result$p.value,
               "Mean_Group1" = mean_group1, 
               "Mean_Group2" = mean_group2, 
               "Fold_Change" = fold_change, 
               "Direction" = direction))
    } else {
      return(c("Test" = NA, "P_value" = NA, "Mean_Group1" = NA, "Mean_Group2" = NA, "Fold_Change" = NA, "Direction" = NA))
    }
  } else {
    return(c("Test" = NA, "P_value" = NA, "Mean_Group1" = NA, "Mean_Group2" = NA, "Fold_Change" = NA, "Direction" = NA))
  }
})

results <- as.data.frame(t(results))
write.csv(results, 'CheckResult.csv')

TF <- read.csv("CheckResult.csv")

# 数据结构调整
new_colnames <- gsub("_activity", "", TF$X)
TF$X <- new_colnames
rownames(TF) <- TF$X
TF <- TF[, -1]
TF$log2FC <- log2(TF$Fold_Change)
TF <- na.omit(TF)
TF <- TF[-c(1:3, (nrow(TF)-3):nrow(TF)), ]

# filter
TFsig <- TF[abs(TF$log2FC) > 1, ]
TFsigUp <- TF[TF$log2FC > 1, ]

#Check point
write.csv(TFsig, 'TFsig.csv')



# 绘制火山图
TF$gene <- rownames(TF)
TF$neg_log10_pval <- -log10(TF$P_value)

# 处理可能的无限值（当P_value=0时会出现）
TF$neg_log10_pval[is.infinite(TF$neg_log10_pval)] <- max(TF$neg_log10_pval[is.finite(TF$neg_log10_pval)]) + 1

# 创建显著性标记列
pvalue_threshold <- 0.05
log2FC_threshold <- 1
TF$Significant <- ifelse(TF$P_value < pvalue_threshold & abs(TF$log2FC) > log2FC_threshold, 
                         ifelse(TF$log2FC > 0, "Upregulated", "Downregulated"), 
                         "Not Significant")

# 创建功能分组列
library(dplyr)
TF <- TF %>%
  mutate(function_group = case_when(
    gene %in% c("Rel", "Rela", "Cebpb", "Cebpd") ~ "Inflammation",
    gene %in% c("Irf6", "Hsf1", "Trp53") ~ "Antiviral",
    gene %in% c("Trp53", "Nfib", "Nfic") ~ "Cell Cycle",
    TRUE ~ "Other"
  ))

# 定义功能颜色
function_colors <- c("Inflammation" = "#e41a1c",
                     "Antiviral" = "#377eb8",
                     "Cell Cycle" = "#4daf4a")

# 预处理：为功能组基因添加颜色标签
TF <- TF %>%
  mutate(label_color = ifelse(function_group %in% names(function_colors),
                              function_colors[function_group],
                              NA_character_))

# 最终绘图代码
plot <- ggplot(TF, aes(log2FC, neg_log10_pval)) +
  # 基础图层
  geom_hline(yintercept = -log10(0.05), lty = 4, lwd = 0.6, alpha = 0.8) +
  geom_vline(xintercept = c(-1, 1), lty = 4, lwd = 0.6, alpha = 0.8) +
  
  # 主点图层（使用颜色渐变）
  geom_point(aes(size = neg_log10_pval, color = neg_log10_pval), alpha = 0.7) +
  
  # 颜色和大小标度
  scale_color_gradientn(
    name = "-log10(p-value)",
    colours = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"),
    values = scales::rescale(seq(0, max(TF$neg_log10_pval), length.out = 5))
  ) +
  scale_size_continuous(guide = "none") +
  
  # 功能基因标记（使用填充形状）
  geom_point(
    data = subset(TF, function_group %in% names(function_colors)),
    aes(fill = function_group),
    shape = 21,
    color = "black",
    size = 4,
    stroke = 0.8
  ) +
  
  # 功能基因标注（使用预定义颜色）
  geom_text_repel(
    data = subset(TF, function_group %in% names(function_colors)),
    aes(label = gene),
    color = subset(TF, function_group %in% names(function_colors))$label_color, # 直接引用预处理颜色
    size = 4.5,
    fontface = "bold",
    box.padding = 0.8,
    max.overlaps = 50,
    segment.color = "grey50",
    show.legend = FALSE
  ) +
  
  # 填充颜色标度
  scale_fill_manual(
    name = "Functional Groups",
    values = function_colors,
    guide = guide_legend(override.aes = list(shape = 21))
  ) +
  
  # 主题设置
  labs(x = "log2(Fold Change)", y = "-log10(p-value)") +
  theme_classic() +
  theme(
    panel.border = element_rect(fill = NA, color = "black", size = 1),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(size = 14),
    legend.position = "right",
    legend.box = "vertical"
  )
plot
ggsave('Result/Volcano.tiff',plot = plot, width = 5, height = 4, dpi = 800)

