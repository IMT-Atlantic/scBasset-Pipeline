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
library(clustree)
library(tidyverse)
library(RColorBrewer)
library(cowplot)
library(ggpubr)
library(ggforce)
library(ggsci)
library(pheatmap)
library(scales)
library(scatterpie)
library(ggunchull)
library(reshape2)
library(scRNAtoolVis)
library(ggsc)

Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/AMnew20250324.rds')
TFscore <- read.csv("E:/scATAC/scATACMau20240221/TFscoreFromCNNCensus/transcription_factors_activity.csv")

# 提取细胞ID和所有以_activity结尾的列
activity_cols <- grep("_activity$", colnames(TFscore), value = TRUE)
selected_cols <- c("X", activity_cols)
tf_data <- TFscore[, selected_cols]
colnames(tf_data) <- sub("_activity$", "", colnames(tf_data))
# 设置行名为细胞ID并移除X列
rownames(tf_data) <- tf_data$X
tf_data$X <- NULL

# 确保细胞与Macrophage对象匹配
common_cells <- intersect(rownames(tf_data), colnames(Macrophage))
tf_data <- tf_data[common_cells, ]
Macrophage <- Macrophage[, common_cells]
# 转置矩阵（行=特征，列=细胞）并创建新Assay
tf_matrix <- t(tf_data)
Macrophage[["TF"]] <- CreateAssayObject(data = tf_matrix)

# 设置默认Assay并进行标准化 this is for <Reduction de dimension> after
DefaultAssay(Macrophage) <- "TF"
Macrophage <- ScaleData(Macrophage)

# 使用转录因子活性数据进行PCA降维（默认使用所有TF）
Macrophage <- RunPCA(Macrophage, 
                     features = rownames(Macrophage),
                     npcs = 50,  # 计算50个主成分
                     verbose = FALSE)

# 绘制PCA碎石图选择维度
ElbowPlot(Macrophage, ndims = 50) + 
  geom_vline(xintercept = 10, linetype = "dashed", color = "red")

# 构建KNN图（建议根据碎石图拐点调整dims参数）
Macrophage <- FindNeighbors(Macrophage, 
                            dims = 1:10,  # 使用前10个主成分 一般用10个 用多感觉没什么特殊意义
                            graph.name = "TF_graph") 

# 多分辨率聚类 多画 然后选择合适的
Macrophage <- FindClusters(
  Macrophage,
  resolution = seq(0.1, 2.0, 0.1),  # 生成0.2到1.0的分辨率
  graph.name = "TF_graph",  
  algorithm = 1,  # 使用Louvain算法
  random.seed = 42
)

# 生成分辨率选择组合图
p_tree <- clustree(Macrophage, 
                   prefix = "TF_graph_res.",  
                   node_colour = "purple",  
                   show_axis = TRUE) + 
  coord_flip() 
ggsave(filename = "Result/TFClusterTree.tiff", plot = p_tree, width = 15, height = 10, dpi = 800)

Idents(Macrophage) <- Macrophage@meta.data[[paste0("TF_graph_res.", 0.8)]]

saveRDS(Macrophage, 'E:/scATAC/scATACMau20240221/ResultRDS/AMclusterTFscore.rds')
# -------------------------------------------------------------------------------------------------------Check point
Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/AMclusterTFscore.rds')

# UMAP using certain pca result
cluster_col_name <- "TF_graph_res.1.1"
# 设置 active.ident 为指定分辨率的分群
Idents(Macrophage) <- Macrophage@meta.data[[cluster_col_name]]
Macrophage <- RunUMAP(
  object = Macrophage,
  reduction = "pca",         # 基于 PCA 降维结果
  dims = 1:10,               # 使用前10个主成分（与 FindNeighbors 一致）
  reduction.name = "TFumap", # 自定义 UMAP 槽名称
  reduction.key = "TFumap_", # 坐标轴前缀（如 "TFumap_1", "TFumap_2"）
  seed.use = 42              # 固定随机种子保证可重复性
)
plot1 <- sc_dim(Macrophage, 
                mapping = aes(bg_colour = ident), 
                geom = geom_bgpoint, 
                pointsize=0.05,
                gap_line_width=.2
) +
  sc_dim_geom_label(geom = shadowtext::geom_shadowtext,
                    color = 'black', bg.color='white')
plot1
ggsave(filename = "Result/AMCellClusterTFscore.tiff", plot = plot1, width = 6, height = 5, dpi = 800)

# AM pie chart drawing
# 定义颜色方案
group_colors <- colorRampPalette(brewer.pal(12, "Paired"))(12)  # 12个分组颜色
names(group_colors) <- unique(Macrophage@meta.data[["condition"]])

celltype_colors <- colorRampPalette(brewer.pal(8, "Set2"))(length(levels(Macrophage)))  # 分群颜色

# 生成基础UMAP图
Idents(Macrophage) <- Macrophage@meta.data[[paste0("TF_graph_res.", 1.1)]]
base_plot <- DimPlot(Macrophage, 
                     reduction = 'TFumap',
                     group.by = "ident",  # 使用active.ident分群
                     label = FALSE,
                     cols = celltype_colors) +
  theme_void()
base_plot
# 提取细胞坐标和元数据
# 直接提取UMAP坐标和元数据
umap_coords <- Macrophage@reductions[["TFumap"]]@cell.embeddings %>% 
  as.data.frame() %>%
  tibble::rownames_to_column(var = "cell_id")

metadata <- Macrophage@meta.data %>%
  tibble::rownames_to_column(var = "cell_id") %>%
  dplyr::select(cell_id, 
                group = condition) %>%  # 确保 dataset 列存在
  # 添加细胞分群信息（从 active.ident）
  mutate(celltype = as.character(Idents(Macrophage)))

# 合并坐标与元数据（确保顺序一致）
# 定义目标数据框结构
n_cells <- nrow(umap_coords)
cell_embedding <- data.frame(
  cell_id = umap_coords$cell_id,
  x = umap_coords$TFumap_1,
  y = umap_coords$TFumap_2,
  group = rep(NA_character_, n_cells),
  celltype = rep(NA_character_, n_cells),
  other_col = rep(NA_real_, n_cells),
  stringsAsFactors = FALSE
)
# 高效填充元数据（向量化操作）
id_mapping <- match(cell_embedding$cell_id, metadata$cell_id)
cell_embedding$group <- metadata$group[id_mapping]
cell_embedding$celltype <- metadata$celltype[id_mapping]
cell_embedding <- cell_embedding[, -6]

# 计算各分群在不同组中的比例
df <- cell_embedding %>%
  dplyr::count(celltype, group) %>%
  group_by(group) %>%
  mutate(n_prop = n / sum(n))  # 计算组内比例

# 获取分群中心坐标
cell_embedding <- as.data.frame(cell_embedding)
coords <- cell_embedding %>%
  group_by(celltype) %>%
  summarise(x = median(x),
            y = median(y)) %>%
  as.data.frame()

# 合并比例数据和坐标
pie_data <- df %>%
  tidyr::pivot_wider(names_from = group, values_from = n_prop, values_fill = 0) %>%
  left_join(coords, by = "celltype")

# 计算饼图大小（根据细胞数量缩放）
cell_counts <- cell_embedding %>% 
  dplyr::count(celltype, name = "total_cells")
pie_data <- pie_data %>% 
  left_join(cell_counts, by = "celltype") %>%
  mutate(radius = scales::rescale(total_cells, c(0.1, 0.5)))  # 调整半径范围

# 绘制最终图形
final_plot <- ggplot(cell_embedding, aes(x = x, y = y)) +
  # 绘制背景点
  geom_point(aes(color = celltype), 
             size = 0.8, alpha = 0.6, show.legend = FALSE) +
  scale_color_manual(values = celltype_colors) +
  
  # 添加饼图
  geom_scatterpie(
    data = pie_data,
    aes(x = x, y = y, r = radius),
    cols = names(group_colors[1:4]),  # 自动匹配所有分组
    color = NA,
    alpha = 0.8
  ) +
  
  # 颜色和主题设置
  scale_fill_manual(values = group_colors, name = "condition") +
  coord_equal() +
  theme_void() +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 10)
  ) +
  guides(fill = guide_legend(ncol = 2))  # 分两列显示图例
final_plot
ggsave(filename = "Result/AMTFscoreCellRatio.tiff", plot = final_plot, width = 5, height = 5, dpi = 800)





# Find core diff TF
# 查找差异TF
DefaultAssay(Macrophage) <- 'TF'
cluster_col_name <- "TF_graph_res.1.1"
Idents(Macrophage) <- Macrophage@meta.data[[cluster_col_name]]
# 找到的上调基因表示ident1相对于ident2上调 this part we prefer C10 and C2 comparing with C0
results <- FindMarkers(
  object = Macrophage,
  ident.1 = 10,
  ident.2 = 0,
  min.pct = 0.2,
  test.use = 'LR'
)

# 开始整绘图的花活！
library(tidyverse)
library(RColorBrewer)
library(clusterProfiler)
library(org.Mm.eg.db)

# 基因筛选与格式转换 ------------------------------------------------------------
# 阳性基因（上调）
gene_pos <- results %>% 
  filter(p_val_adj < 0.05) %>% 
  filter(avg_log2FC > 0) %>% 
  rownames_to_column("SYMBOL")

# 阴性基因（下调）
gene_neg <- results %>% 
  filter(p_val_adj < 0.05) %>% 
  filter(avg_log2FC < 0) %>% 
  rownames_to_column("SYMBOL")

# ID转换 -------------------------------------------------------------------
convert_ids <- function(gene_df) {
  bitr(gene_df$SYMBOL, 
       fromType = "SYMBOL",
       toType = "ENTREZID",
       OrgDb = org.Mm.eg.db) %>% 
    left_join(gene_df, by = "SYMBOL") %>% 
    mutate(ENTREZID = as.character(ENTREZID))  # 防止数值型ID转换问题
}

gene_df1 <- convert_ids(gene_pos)
gene_df2 <- convert_ids(gene_neg)

# GO富集分析 ----------------------------------------------------------------
run_go <- function(gene_list) {
  enrichGO(gene = gene_list,
           OrgDb = org.Mm.eg.db,
           keyType = "SYMBOL",
           ont = "ALL",
           pAdjustMethod = "BH",
           readable = TRUE)
}

go_pos <- run_go(gene_df1$SYMBOL)
go_neg <- run_go(gene_df2$SYMBOL)

# KEGG通路分析 --------------------------------------------------------------
run_kegg_default <- function(gene_df) {
  enrichKEGG(gene = gene_df$ENTREZID,
             organism = "mmu",
             keyType = "kegg",
             pAdjustMethod = "BH",
             minGSSize = 10,
             maxGSSize = 500,
             pvalueCutoff = 0.05)
}

# 执行分析（需要有效的ENTREZID）
kegg_pos <- run_kegg_default(gene_df1 %>% drop_na(ENTREZID))
kegg_neg <- run_kegg_default(gene_df2 %>% drop_na(ENTREZID))

# 数据预处理 --------------------------------------------------------------
plotdata <- bind_rows(
  kegg_pos@result %>% 
    mutate(Change = "Positive") %>% 
    dplyr::select(-qvalue, -qvalue) %>%  # 移除可能存在的重复列
    dplyr::rename(qvalue = p.adjust),
  
  kegg_neg@result %>% 
    mutate(Change = "Negative") %>% 
    dplyr::select(-qvalue, -qvalue) %>% 
    dplyr::rename(qvalue = p.adjust)
) %>%
  dplyr::filter(!grepl("Human Diseases", Description)) %>%
  group_by(Change) %>%
  top_n(-30, wt = qvalue) %>%
  arrange(GeneRatio) %>%
  mutate(
    Description = factor(Description, levels = unique(Description)),
    type = ifelse(Change == "Positive", 1, -1),
    label = sprintf("p = %.2e\ncount = %d", qvalue, Count)
  )

write.csv(plotdata, 'C2-C0 Enrichment.csv')
plotdata <- read.csv("C10-C0 Enrichment.csv")

# 第一步：保留必须存在的ID行
special_id <- "mmu04148"
special_data <- plotdata %>% 
  filter(ID == special_id)

# 第二步：处理常规筛选条件
filtered_data <- plotdata %>% 
  filter(ID != special_id) %>% 
  # 常规筛选：Count>4 或 包含Efferocytosis标签
  filter(Count > 4)

# 第三步：合并数据并分组排序
final_plotdata <- bind_rows(special_data, filtered_data) %>% 
  # 按Change分组处理
  group_by(Change) %>% 
  # 按qvalue升序排列（最显著排前）
  arrange(qvalue, .by_group = TRUE) %>% 
  # 每组保留前10（不足则全保留）
  slice_head(n = 10) %>% 
  # 解除分组
  ungroup() %>% 
  # 最终排序
  arrange(qvalue) %>% 
  # 保证因子顺序
  mutate(Description = factor(Description, levels = unique(Description)))

# 验证结果
final_plotdata %>% 
  select(ID, Description, Count, qvalue, Change) %>% 
  DT::datatable(options = list(pageLength = 5))
plotdata <- final_plotdata

# 可视化 ----------------------------------------------------------------
plot <- ggplot(plotdata, aes(-log10(qvalue), Description)) +
  ggforce::geom_link(
    aes(x = 0, y = Description,
        xend = -log10(qvalue)*type, yend = Description,
        color = Change, 
        size = after_stat(index)),
    show.legend = FALSE, 
    n = 1000  # 增加曲线平滑度
  ) +
  geom_point(
    aes(x = -log10(qvalue)*type, y = Description),
    color = "black", fill = "white",
    size = 5, shape = 21, stroke = 0.8
  ) +
  scale_x_continuous(
    limits = c(-max(abs(-log10(plotdata$qvalue))), 
               max(abs(-log10(plotdata$qvalue)))),
    breaks = scales::pretty_breaks(n = 6)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", alpha = 0.8) +
  scale_color_manual(values = c(Positive = "#EFA39F", Negative = "#A0D8EA")) +
  labs(x = "-log10(FDR)", y = NULL) +
  theme(
    axis.text.x = element_text(size = 12, color = "black", family = "Arial"),
    axis.text.y = element_text(size = 10, color = "black", family = "Arial"),
    axis.title.x = element_text(size = 12, color = "black", family = "Arial"),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.border = element_rect(fill = NA, color = "black", size = 0.8),
    panel.grid = element_blank(),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  ) +
  scale_y_discrete(labels = function(y) str_wrap(y, width = 45)) +
  geom_text(
    data = subset(plotdata, Change == "Negative"),
    aes(x = 0.5, y = Description, label = label),
    hjust = 0, color = "black", size = 3.5, 
    family = "Arial", lineheight = 0.8
  ) +
  geom_text(
    data = subset(plotdata, Change == "Positive"),
    aes(x = -0.5, y = Description, label = label),
    hjust = 1, color = "black", size = 3.5,
    family = "Arial", lineheight = 0.8
  ) +
  annotate("text", x = max(-log10(plotdata$qvalue))*0.8, y = 2, 
           label = "Up", color = "#EFA39F", size = 6, fontface = "bold") +
  annotate("text", x = -max(-log10(plotdata$qvalue))*0.8, y = nrow(plotdata)-2,
           label = "Down", color = "#A0D8EA", size = 6, fontface = "bold")
plot
ggsave(filename = "Result/C10 to C0 TF KEGG.tiff", plot = plot, width = 8, height = 5, dpi = 800)
