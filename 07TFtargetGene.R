setwd('D:/Rproject/scATAC/HamsterPlot')

library(Seurat)
library(Signac)
library(GenomicFeatures)

Macrophage <- readRDS('E:/scATAC/scATACMau20240221/ResultRDS/AMnew20250324.rds')

Macrophage@assays$ACTIVITY

# 提取感兴趣的组（Vaccine vs Ctrl）
sub_macrophage <- subset(
  Macrophage,
  subset = condition %in% c("Vaccine", "Ctrl")
)

# 设置默认assay为ACTIVITY
DefaultAssay(sub_macrophage) <- "ACTIVITY"

# 确认分组正确
table(sub_macrophage@meta.data$condition)

diff_genes <- FindMarkers(
  object = sub_macrophage,
  ident.1 = "Vaccine",   # 实验组
  ident.2 = "Ctrl",      # 对照组
  assay = "ACTIVITY",
  group.by = "condition",
  test.use = "wilcox",   # 可选："wilcox", "bimodal", "t", "DESeq2"
  logfc.threshold = 0.1, # 过滤低变化基因
  min.pct = 0.1,         # 基因在至少10%的细胞中检测到活性
  only.pos = FALSE       # 输出上下调基因
)

# 查看结果（按p值排序）
diff_genes <- diff_genes[order(diff_genes$p_val_adj), ]
head(diff_genes, 20)

significant_genes <- subset(
  diff_genes,
  p_val_adj < 0.05 & abs(avg_log2FC) > 0.25
)






# 代码没问题 但是没结果
library(clusterProfiler)
library(org.Mm.eg.db)
library(ggplot2)
library(patchwork)

enrichment_analysis_and_save_combined_plot <- function(significant_genes_df, output_file = "Combined_Enrichment_Plot.png") {
  # 初始化结果容器
  result <- list(GO = NULL, KEGG = NULL)
  plots <- list()
  
  # 提取并转换基因Symbol
  geneList <- rownames(significant_genes_df)
  geneIDs <- tryCatch({
    ids <- bitr(geneList, "SYMBOL", "ENTREZID", OrgDb = org.Mm.eg.db)
    message(paste("Successfully mapped", nrow(ids), "genes (", 
                  round(nrow(ids)/length(geneList)*100, 1), "%)"))
    na.omit(ids)
  }, error = function(e) {
    message("Gene mapping failed:", e$message)
    return(NULL)
  })
  
  # 检查有效基因
  if (is.null(geneIDs) || nrow(geneIDs) == 0) {
    message("No valid genes for enrichment analysis")
    return(result)
  }
  
  # GO富集分析（带错误捕获）
  result$GO <- tryCatch({
    ego <- enrichGO(
      gene = geneIDs$ENTREZID,
      keyType = "ENTREZID",
      OrgDb = org.Mm.eg.db,
      ont = "ALL",
      pAdjustMethod = "BH",
      qvalueCutoff = 0.05
    )
    if (nrow(ego) > 0) {
      plots$GO <<- barplot(ego, showCategory=20) + 
        ggtitle("GO Enrichment") + 
        theme(plot.title = element_text(hjust = 0.5))
    } else {
      message("No significant GO terms found")
    }
    ego
  }, error = function(e) {
    message("GO enrichment failed:", e$message)
    return(NULL)
  })
  
  # KEGG富集分析（带错误捕获）
  result$KEGG <- tryCatch({
    kegg <- enrichKEGG(
      gene = geneIDs$ENTREZID,
      organism = "mmu",
      keyType = "kegg",
      pAdjustMethod = "BH",
      qvalueCutoff = 0.05
    )
    if (nrow(kegg) > 0) {
      plots$KEGG <<- dotplot(kegg, showCategory=20) + 
        ggtitle("KEGG Enrichment") + 
        theme(plot.title = element_text(hjust = 0.5))
    } else {
      message("No significant KEGG pathways found")
    }
    kegg
  }, error = function(e) {
    message("KEGG enrichment failed:", e$message)
    return(NULL)
  })
  
  # 合并图表
  if (length(plots) > 0) {
    combined_plot <- wrap_plots(plots, ncol = 1)
    ggsave(output_file, combined_plot, width = 16, height = 10, dpi = 300)
    message("Enrichment plot saved to:", output_file)
  } else {
    message("No plots generated due to missing results")
  }
  
  return(result)
}


result <- enrichment_analysis_and_save_combined_plot(significant_genes)

# 查看有效结果
if (!is.null(result$GO)) head(result$GO@result)
if (!is.null(result$KEGG)) head(result$KEGG@result)