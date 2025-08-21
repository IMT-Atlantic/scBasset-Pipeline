setwd('D:/Rproject/scATAC/HamsterPlot')

library(tidyverse)
library(Seurat)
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
library(Signac)
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggsc)
library(Seurat)
library(RColorBrewer)
library(scRNAtoolVis)

Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/MacrophageWithLabelFromDL.rds')

plot1 <- sc_dim(Macrophage, 
                mapping = aes(bg_colour = ident), 
                geom = geom_bgpoint, 
                pointsize=0.05,
                gap_line_width=.2
) +
  sc_dim_geom_label(geom = shadowtext::geom_shadowtext,
                    color = 'black', bg.color='white')
ggsave(filename = "Result/AMCellCluster.tiff", plot = plot1, width = 6, height = 5, dpi = 800)

# 添加新分组列
Macrophage$condition <- case_when(
  grepl("hCA", Macrophage$dataset) ~ "CA04",
  grepl("hCtrl", Macrophage$dataset) ~ "Ctrl",
  grepl("hRBD", Macrophage$dataset) ~ "Vaccine",
  grepl("hVector", Macrophage$dataset) ~ "Vector"
)



# 定义颜色方案
group_colors <- colorRampPalette(brewer.pal(12, "Paired"))(12)  # 12个分组颜色
names(group_colors) <- unique(Macrophage@meta.data[["condition"]])

celltype_colors <- colorRampPalette(brewer.pal(8, "Set2"))(length(levels(Macrophage)))  # 分群颜色

# 生成基础UMAP图
base_plot <- DimPlot(Macrophage, 
                     reduction = "umap",
                     group.by = "ident",  # 使用active.ident分群
                     label = FALSE,
                     cols = celltype_colors) +
  theme_void()

# 提取细胞坐标和元数据
# 直接提取UMAP坐标和元数据
umap_coords <- Macrophage@reductions[["umap"]]@cell.embeddings %>% 
  as.data.frame() %>%
  tibble::rownames_to_column(var = "cell_id")

metadata <- Macrophage@meta.data %>%
  tibble::rownames_to_column(var = "cell_id") %>%
  dplyr::select(cell_id, 
                group = condition) %>%  
  # 添加细胞分群信息（从 active.ident）
  mutate(celltype = as.character(Idents(Macrophage)))

# 合并坐标与元数据
n_cells <- nrow(umap_coords)
cell_embedding <- data.frame(
  cell_id = umap_coords$cell_id,
  x = umap_coords$umap_1,
  y = umap_coords$umap_2,
  group = rep(NA_character_, n_cells),
  celltype = rep(NA_character_, n_cells),
  other_col = rep(NA_real_, n_cells),
  stringsAsFactors = FALSE
)
# 填充元数据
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
  geom_point(aes(color = celltype), 
             size = 0.8, alpha = 0.6, show.legend = FALSE) +
  scale_color_manual(values = celltype_colors) +
  
  geom_scatterpie(
    data = pie_data,
    aes(x = x, y = y, r = radius),
    cols = names(group_colors[1:4]),  
    color = NA,
    alpha = 0.8
  ) +
  
  scale_fill_manual(values = group_colors, name = "condition") +
  coord_equal() +
  theme_void() +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 10)
  ) +
  guides(fill = guide_legend(ncol = 2)) 

ggsave(filename = "Result/AMCellRatio.tiff", plot = final_plot, width = 6, height = 5, dpi = 800)



# 这个基因比较重要的 但是基本没有表达(Tnfsf15就是TL1α)
plot <- FeaturePlot(Macrophage, 
                    features = 'Tnfsf15',
                    reduction = "umap", 
                    ncol = 1,  
                    pt.size = 0.5,
                    order = TRUE) +  # 高表达值在上层
  plot_annotation(title = "Gene Expression on UMAP")
plot
ggsave("Result/Fibroblast Marker Gene.tiff", plot, width = 12, height = 5, dpi = 800)
