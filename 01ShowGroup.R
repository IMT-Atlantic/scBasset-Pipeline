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

# Cluster plot
plot1 <- sc_dim(data, 
                mapping = aes(bg_colour = ident), 
                geom = geom_bgpoint, 
                pointsize=0.05,
                gap_line_width=.2
) +
  sc_dim_geom_label(geom = shadowtext::geom_shadowtext,
                    color = 'black', bg.color='white')
ggsave(filename = "Result/AllCellCluster.tiff", plot = plot1, width = 6, height = 5, dpi = 800)

# Treatment plot
plot2 <- sc_dim(data,
                mapping = aes(
                  bg_colour = predictedCellType,  
                  colour = predictedCellType      
                ),
                geom = geom_bgpoint,
                pointsize = 0.05,
                gap_line_width = 0.2
)
ggsave(filename = "Result/AllCellType.tiff", plot = plot2, width = 6, height = 5, dpi = 800)
