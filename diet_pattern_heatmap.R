.libPaths(c("/vol/projects/khuang/R/x86_64-pc-linux-gnu-library/4.2", "/vol/biotools/alma8/R-4.2.0/lib64/R/library"))
library(rlang, lib.loc = "/vol/projects/khuang/R/x86_64-pc-linux-gnu-library/4.2")
library(cli, lib.loc = "/vol/projects/khuang/R/x86_64-pc-linux-gnu-library/4.2")
library(ggpubr)
library(svglite)
library(tidyverse)
library(dplyr)
library(ComplexHeatmap)
library(RColorBrewer)

setwd("./input_data")
source(file = "./complexheatmap_plotting_funcs.R")

set.seed(123)

compound_category <- scan("weekdays.txt", character(), quote = "", sep = "\n")
compound_category
compound_color <- structure(names = unique(compound_category), brewer.pal(name = "Set3", n = 7))
compound_color

compounds <- HeatmapAnnotation(compound_category = compound_category,
                               col = list(compound_category = compound_color))

svglite("diet_pattern_heatmap.svg", width = 22, height = 8)
plot_complex_heatmap("diet_input_heatmap_zscore.tsv",
                     color_bar_name = "Daily food consumption /gram (z-score)",
                     row_md = NULL,
                     column_md = NULL,
                     show_col_names = TRUE,
                     show_row_names = TRUE,
                     width = 3.7,
                     height = 3.5,
                     row_names_side = "left",
                     cluster_columns = FALSE,
                     cluster_column_slices = FALSE,
                     cluster_rows = FALSE,
                     cluster_row_slices = FALSE,
                     border = FALSE,
                     color_func = NULL,
                     transformation = NULL,
                     col_annotation = compounds,
                     row_annotation = NULL) 
dev.off()


