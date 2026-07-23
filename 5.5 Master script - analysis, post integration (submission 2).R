setwd("your/directory")
library(Seurat)
library(ggplot2)
library(clustree)
library(RColorBrewer)
library(patchwork)
library(cowplot)
library(dplyr)
library(showtext)
library(tibble)
seurat_obj = readRDS("your/directory/seurat_integrated_annotated.rds")
Idents(seurat_obj) <- seurat_obj@meta.data$custom_label

### Figure 2A, B and C - UMAPs split by condition
idents <- c("control", "mud", "nanobody")
for (ident in idents) {
  # Subset the Seurat object
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  # Create UMAP plot
  p1 <- DimPlot(subset_obj, reduction = "umap", label = FALSE) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    xlim(-15, 15) +
    ylim(-15, 15) +
    scale_x_continuous(breaks = seq(-15, 15, by = 5)) +
    scale_y_continuous(breaks = seq(-15, 15, by = 5)) +
    coord_fixed()
  ggsave(filename = paste0("umap_", ident, "_only.png"), plot = p1, bg = "white", width = 6, height = 6, dpi = 300)
}


### Figure 2D - DotPlot of all annotated clusters
Idents(seurat_obj) <- seurat_obj@meta.data$custom_label
genes = c("dpn", "mira", "CycE", "klu", "ham", "opa", "sprt", "edl", "grh",
          "Pex7", "cas", "tap", "dap", "Hey", "elav", "jim", "fne", "CadN", "nSyb", "brp",
          "VGlut", "Gad1", "dimm", "Crz", "Ace", "ChAT", "VAChT", "Ddc", "Tbh",
          "ara", "caup", "mirr", "Rgk1", "Dop1R1", "Ac78C", "prt", "repo", "wrapper")
p2 = DotPlot(seurat_obj, features = genes, dot.scale = 3, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none",
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5), 
        axis.line = element_line(linewidth = 0.5), 
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot - all, blank.png", plot = p2, bg = "white", width = 4.9, height = 3.6, dpi = 300)


### Figure 2E - numbers generated in R, normalization done in excel, graph made in Prism
#cells per cluster per condition:
cluster_condition_table <- table(seurat_obj$seurat_clusters, seurat_obj$orig.ident)
cluster_condition_table
#total cells per condition
condition_total <- table(seurat_obj$orig.ident)
condition_total


### Figure 3A - cropped UMAPs of NB clusters
idents <- c("control", "mud", "nanobody")
# Colors for clusters 15 and 19
highlight_colors <- c("15" = "#00BCD9", "19" = "#7698FF", "other" = "lightgray")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == idents)
  Idents(subset_obj) <- "seurat_clusters"
  # Add a metadata column for highlight (15, 19, or "other")
  subset_obj$highlighted <- ifelse(Idents(subset_obj) %in% c("15", "19"), 
                                   as.character(Idents(subset_obj)), "other")
  p3 <- DimPlot(subset_obj, reduction = "umap", 
                group.by = "highlighted",
                cols = highlight_colors,
                pt.size = 2) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    coord_fixed() +
    xlim(-7.5, 0) +
    ylim(4, 11.5)
  ggsave(filename = paste0("umap_clusters_15_and_19_highlighted_", ident, ".png"), plot = p3, bg = "white", width = 6, height = 6, dpi = 300)
}

### Figure 3B - numbers generated in R, normalization to library size done in excel, graph made in Prism
Idents(seurat_obj) <- "seurat_clusters"
meta_sub <- seurat_obj@meta.data[seurat_obj$seurat_clusters %in% c("15", "19"), ]
cells_nb_per_condition <- table(meta_sub$orig.ident)
cells_nb_per_condition


### Figure 4A - FeaturePlots of pros expression 
idents <- c("control", "mud", "nanobody")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  p4 <- FeaturePlot(subset_obj, features = "pros")
  ggsave(filename = paste0("pros_featureplot_", ident, ".png"), plot = p4, bg = "white", width = 6, height = 6, dpi = 300)
}

### Figure 4B - percent cells expressing pros
idents <- c("control", "mud", "nanobody")
percent_expressing <- sapply(idents, function(ident) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  # Get the expression vector for "pros"
  expr_values <- FetchData(subset_obj, vars = "pros")[,1]
  # Calculate percent of cells with expression > 0
  percent <- sum(expr_values > 0) / length(expr_values) * 100
  return(percent)
})
# Convert to a named data frame for easy viewing
percent_df <- data.frame(condition = idents, percent_pros_expressing = percent_expressing)
percent_df


### Figure 4C - cropped UMAPs of GMC clusters
idents <- c("control", "mud", "nanobody")
# Colors for clusters
highlight_colors <- c("5" = "#B0A100", "7" = "#7CAE00", "9" = "#00B823", "12" = "#00C094", "other" = "lightgray")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  # Add a metadata column for highlight
  subset_obj$highlighted <- ifelse(Idents(subset_obj) %in% c("5", "7", "9", "12"), 
                                   as.character(Idents(subset_obj)), "other")
  p5 <- DimPlot(subset_obj, reduction = "umap", 
                group.by = "highlighted",
                cols = highlight_colors,
                pt.size = 2) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    coord_fixed() +
    xlim(-7.5, 6) +               
    ylim(0, 13.5)
  ggsave(filename = paste0("umap_clusters_5,7,9,12_highlighted_", ident, ".png"), plot = p5, bg = "white", width = 6, height = 6, dpi = 300)
}

### Figure 4D - numbers generated in R, normalization to library size done in excel, graph made in Prism
Idents(seurat_obj) <- "seurat_clusters"
meta_sub <- seurat_obj@meta.data[seurat_obj$seurat_clusters %in% c("5", "7", "9", "12"), ]
cells_GMC_per_condition <- table(meta_sub$orig.ident)
cells_GMC_per_condition


### Figure 4E - cropped UMAPs of newborn neuron clusters
idents <- c("control", "mud", "nanobody")
# Colors for clusters
highlight_colors <- c("3" = "#D59100", "13" = "#00C1AD", "14" = "#00BFC4", "other" = "lightgray")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  # Add a metadata column for highlight
  subset_obj$highlighted <- ifelse(Idents(subset_obj) %in% c("3", "13", "14"), 
                                   as.character(Idents(subset_obj)), "other")
  p6 <- DimPlot(subset_obj, reduction = "umap", 
                group.by = "highlighted",
                cols = highlight_colors,
                pt.size = 2) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    coord_fixed() +
    xlim(-9, 3.5) +              
    ylim(-6, 6.5)
  ggsave(filename = paste0("umap_clusters_3,13,14_highlighted_", ident, ".png"), plot = p6, bg = "white", width = 6, height = 6, dpi = 300)
}


### Figure 4F - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
Idents(seurat_obj) <- "seurat_clusters"
meta_sub <- seurat_obj@meta.data[seurat_obj$seurat_clusters %in% c("3", "13", "14"), ]
cells_newborn_per_condition <- table(meta_sub$orig.ident)
cells_newborn_per_condition


### Figure 4I - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
Idents(seurat_obj) <- "seurat_clusters"
#number NBs per condition
meta_sub <- seurat_obj@meta.data[seurat_obj$seurat_clusters %in% c("15", "19"), ]
cells_nb_per_condition <- table(meta_sub$orig.ident)
cells_nb_per_condition
#number pros+ cells in library per condition
pros_positive <- FetchData(seurat_obj, vars = "pros")$pros > 0
meta <- seurat_obj@meta.data
meta$pros_positive <- pros_positive
table(meta$orig.ident[meta$pros_positive])


### Figure 4K - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
# Define clusters of interest
grh_expr <- FetchData(seurat_obj, "grh")[,1] > 0
GMCs <- seurat_obj$seurat_clusters %in% c("5", "7", "9", "12")
table(subset(seurat_obj@meta.data, grh_expr & GMCs)$orig.ident)


### Figure 4M - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
Hey_expr <- FetchData(seurat_obj, "Hey")[,1] > 0
newborn <- seurat_obj$seurat_clusters %in% c("3", "13", "14")
table(subset(seurat_obj@meta.data, Hey_expr & newborn)$orig.ident)


### Figure 6A - VolcanoPlot of NB DEGs (control vs mud)
Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"
markers1 = FindMarkers(nb_subset, ident.1 = "mud", ident.2 = "control", only.pos = FALSE, min.pct = 0.25)
filtered_markers_ctrlmud <- markers1[markers1$p_val_adj <= 0.001 & abs(markers1$avg_log2FC) >= 0.5, ]
write.csv(filtered_markers_ctrlmud, "DEG_1519_ctrl_mud.csv")
genes_of_interest = c("CycE", "ham", "mira", "nerfin-1", "Optix", "pbl", "slp2")
# Add a new column for plotting category
markers1$highlight <- "Not Significant"
markers1$highlight[markers1$p_val_adj < 0.001 & abs(markers1$avg_log2FC) > 0.5] <- "Significant"
markers1$highlight[rownames(markers1) %in% genes_of_interest] <- "Gene of Interest"
# Make 'Gene of Interest' override the others (ensures blue dots always plotted on top)
markers1$highlight <- factor(markers1$highlight, levels = c("Not Significant", "Significant", "Gene of Interest"))
# Volcano plot with manual colors and highlight on top
p7 <- ggplot(markers1, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(data = subset(markers1, highlight == "Not Significant"),
             aes(color = highlight), alpha = 0.6, size = 2) +
  geom_point(data = subset(markers1, highlight == "Significant"),
             aes(color = highlight), alpha = 0.6, size = 2) +
  geom_point(data = subset(markers1, highlight == "Gene of Interest"),
             aes(color = highlight), alpha = 1.0, size = 2) +
  scale_color_manual(values = c("Not Significant" = "gray", "Significant" = "red", "Gene of Interest" = "blue")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.001), linetype = "dashed", color = "black") +
  labs(x = "log2 Fold Change", y = "-log10(adj. p-value)") +
  scale_x_continuous(limits = c(-4, 4), breaks = seq(-4, 4, by = 1)) +
  theme(legend.position = "none")
ggsave("ctrl_mud_volcanoplot_highlighted.png", plot = p7, width = 5, height = 4, dpi = 300, bg = "white")


### Figure 6B - top 30 DEGs between control and mud, with custom graph order
##note dotplot that R generates includes all 3 conditions - nanobody is included for scaling purposes (all values are the same when there are only 2 conditions - mud/control), and cut out for the figure
Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"
markers1 = FindMarkers(nb_subset, ident.1 = "mud", ident.2 = "control", only.pos = FALSE, min.pct = 0.25)
filtered_markers_ctrlmud <- markers1[markers1$p_val_adj <= 0.001 & abs(markers1$avg_log2FC) >= 0.5, ]
top30_mud <- filtered_markers_ctrlmud %>%
  dplyr::mutate(abs_log2FC = abs(avg_log2FC)) %>%
  dplyr::arrange(desc(abs_log2FC)) %>%
  head(30) %>%
  rownames()
top30_mud_ordered = c("CG32640", "CG17724", "Lac", "CG14545", "CG12496", "CG13029", "CG12708", "CG6961", "CG2818", "CG43759", "Snap25", "twit", "Prosalpha1", "grn", "Dys",
                      "sordd1", "CG1607", "Imp", "Cmtr1", "CG18190", "PCB", "Lsd-2", "MEP-1", "Hsp68", "mRpL34", "Hsp70Ab", "CG33774", "mira", "DIP-alpha", "RpL39")
p8 = DotPlot(nb_subset, features = top30_mud_ordered, dot.scale = 4) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none",
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),  
        panel.grid = element_blank(),       
        plot.title = element_blank()) 
ggsave("Dotplot_mudonly.png", plot = p8, bg = "white", width = 4.5, height = 1.1, dpi = 300)


### Figure 6C - VolcanoPlot of NB DEGs (control vs nanobody)
Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"
markers2 = FindMarkers(nb_subset, ident.1 = "nanobody", ident.2 = "control", only.pos = FALSE, min.pct = 0.25)
filtered_markers_ctrlnano <- markers2[markers2$p_val_adj <= 0.001 & abs(markers2$avg_log2FC) >= 0.5, ]
write.csv(filtered_markers_ctrlnano, "DEG_1519_ctrl_nano.csv")
genes_of_interest = c("CycE", "ham", "mira", "nerfin-1", "Optix", "pbl", "slp2")
# Add a new column for plotting category
markers2$highlight <- "Not Significant"
markers2$highlight[markers2$p_val_adj < 0.001 & abs(markers2$avg_log2FC) > 0.5] <- "Significant"
markers2$highlight[rownames(markers2) %in% genes_of_interest] <- "Gene of Interest"
# Make 'Gene of Interest' override the others (ensures blue dots always plotted on top)
markers2$highlight <- factor(markers2$highlight, levels = c("Not Significant", "Significant", "Gene of Interest"))
# Volcano plot with manual colors and highlight on top
p9 <- ggplot(markers2, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(data = subset(markers2, highlight == "Not Significant"),
             aes(color = highlight), alpha = 0.6, size = 2) +
  geom_point(data = subset(markers2, highlight == "Significant"),
             aes(color = highlight), alpha = 0.6, size = 2) +
  geom_point(data = subset(markers2, highlight == "Gene of Interest"),
             aes(color = highlight), alpha = 1.0, size = 2) +
  scale_color_manual(values = c("Not Significant" = "gray", "Significant" = "red", "Gene of Interest" = "blue")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.001), linetype = "dashed", color = "black") +
  labs(x = "log2 Fold Change", y = "-log10(adj. p-value)") +
  scale_x_continuous(limits = c(-4, 4), breaks = seq(-4, 4, by = 1)) +
  theme(legend.position = "none")
ggsave("ctrl_nanobody_volcanoplot_highlighted.png", plot = p9, width = 5, height = 4, dpi = 300, bg = "white")


### Figure 6D - top 30 DEGs between control and nanobody, with custom graph order
##note dotplot that R generates includes all 3 conditions - mud is included for scaling purposes (all values are the same when there are only 2 conditions - nanobody/control), and cut out for the figure
Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"
markers2 = FindMarkers(nb_subset, ident.1 = "nanobody", ident.2 = "control", only.pos = FALSE, min.pct = 0.25)
filtered_markers_ctrlnano <- markers2[markers2$p_val_adj <= 0.001 & abs(markers2$avg_log2FC) >= 0.5, ]
top30_nano <- filtered_markers_ctrlnano %>%
  dplyr::mutate(abs_log2FC = abs(avg_log2FC)) %>%
  dplyr::arrange(desc(abs_log2FC)) %>%
  head(30) %>%
  rownames()
top30_nano_ordered = c("blot", "insb", "nerfin-1", "VepD", "Pex7", "Optix", "CG12496", "unc-104", "CG12708", "Hex-A", "CG43759", "RNaseX25", "CG42402", "Pura",
                       "slp1", "E(spl)mbeta-HLH", "CG42394", "bi", "CG1607", "hig", "CG30403", "slp2", "scro", "mld", "WRNexo", "Imp", "dpn", "pan", "CycE", "Rab14")
p10 = DotPlot(nb_subset, features = top30_nano_ordered, dot.scale = 4) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none",
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),   
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),       
        plot.title = element_blank()) 
ggsave("Dotplot_nanoonly.png", plot = p10, bg = "white", width = 4.5, height = 1.1, dpi = 300)


### Figure 6F - DotPlot of shared DEGs betweeen ctrlvsmud and ctrlvsnanobody
shareddegs = c("blot", "shg", "tap", "insb", "Lsm12a", "nerfin-1", "Lac", "Optix", "CG12496",
               "CG12708", "CG1607", "Ufm1", "CG15646", "CG33774", "mRpL33", 
               "mira", "pbl", "plum", "MFS17", "CycE", "P32", "pan", "ham", "Imp", "slp2", "bi", "CG43759")
p11 = DotPlot(nb_subset, features = shareddegs, dot.scale = 4) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        legend.position = "none",
        axis.title = element_blank(),         
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot_both, shared DEGs.png", plot = p11, bg = "white", width = 4.5, height = 1.1, dpi = 300)


###Figure 6P/Q - p values for enrichment of dpn and pros targets
#gene target lists
dpn_targets <- c(
  "5-HT1A", "lncRNA:acal", "Acf", "Adgf-A", "Adgf-A2", "AMPKalpha", "Ank2", "ap", "Apc", "Argk",
  "AsnRS", "Atx2", "ban", "Bap170", "Blimp-1", "BoYb", "brat", "brk", "bru3", "cas", "cdi", "CG10268", "CG10809", "CG11060", "CG11191", "CG11226", "CG11356", "CG1236", "CG1239", "CG12768",
  "CG13168", "CG13334", "CG13599", "CG13640", "CG13641", "CG1371", "CG13905", "CG14200", "CG14329", "CG14459", "CG14505", "CG14756", "CG15233", "CG15429", "CG15544", "CG15646", "CG1677", "CG16972", "CG17724", "CG17930",
  "CG17999", "CG2100", "Mccc1", "CG2841", "CG30157", "CG30430", "CG31142", "CG31522", "CG31709", "CG31743", "CG32181", "CG32182", "CG32246", "Ank2", "CG32373", "CG32483", "CG32813", "CG32816", "CG32832", "CG33129",
  "CG33136", "hiro", "CG33648", "CG33795", "CG33796", "CG3386", "CG34056", "CG34057", "CG34220", "CG34313", "CG3719", "CG3744", "brwl", "CG4161", "CG42233", "CG42306", "CG42342", "CG43066", "CG43116", "CG43244",
  "CG43895", "CG44296", "CG44439", "CG4459", "CG45428", "CG45544", "CG5004", "CG5144", "CG5854", "CG5916", "CG6005", "CG6006", "CG6044", "CG6118", "CG7016", "CG7156", "CG7560", "CG7606", "CG8160", "Lnpk",
  "CG9650", "CG9766", "CheB42c", "chinmo", "CoRest", "COX7C", "cpx", "asRNA:CR31429", "lncRNA:CR31781", "lncRNA:CR32218",
  "lncRNA:CR32730", "asRNA:CR43299", "lncRNA:CR43334", "lncRNA:CR43498", "lncRNA:CR43621", "asRNA:CR43629", "lncRNA:CR43643", "lncRNA:CR43644", "lncRNA:CR43785", "lncRNA:CR43862",
  "asRNA:CR43872", "lncRNA:CR43890", "lncRNA:CR43940", "lncRNA:CR43960", "lncRNA:CR44220", "lncRNA:CR44222", "lncRNA:CR44276", "lncRNA:CR44292", "lncRNA:CR44295", "asRNA:CR44297",
  "lncRNA:CR44298", "lncRNA:CR44315", "lncRNA:CR44357", "lncRNA:CR44371", "lncRNA:CR44373", "lncRNA:CR44445", "lncRNA:CR44446", "lncRNA:CR44572", "lncRNA:CR44697", "lncRNA:CR44698",
  "lncRNA:CR44699", "lncRNA:CR44700", "lncRNA:CR44749", "lncRNA:CR44823", "lncRNA:CR44861", "lncRNA:CR44924", "lncRNA:CR45037", "lncRNA:CR45038", "lncRNA:CR45039", "lncRNA:CR45040",
  "asRNA:CR45135", "lncRNA:CR45148", "lncRNA:CR45412", "lncRNA:CR45597", "lncRNA:CR45610", "lncRNA:CR45624", "asRNA:CR45648", "lncRNA:CR45659", "lncRNA:CR45661", "lncRNA:CR45754",
  "lncRNA:CR45755", "lncRNA:CR45759", "lncRNA:CR45911", "lncRNA:CR46001", "lncRNA:CR46009", "lncRNA:CR46010", "lncRNA:CR46035", "lncRNA:CR46036", "lncRNA:CR46056", "lncRNA:CR46057",
  "lncRNA:CR46200", "ct", "CycB3", "Cyp4p1", "Cyp4p3", "Cyp6u1", "Dad", "dap", "DCTN6-p27", "Dic3",
  "disco", "Dl", "dmrt99B", "dpn", "dpr2", "drl", "E(spl)m2-BFM", "E(spl)m3-HLH", "E(spl)m4-BFM", "E(spl)m5-HLH", "E(spl)m6-BFM", "E(spl)m7-HLH", "E(spl)m8-HLH", "E(spl)malpha-BFM", "E(spl)mbeta-HLH", "E(spl)mdelta-HLH", "E(spl)mgamma-HLH", "E2f1", "ebd1", "eg",
  "egr", "eIF5B", "Eip75B", "Elal", "erm", "Ets65A", "eya", "faf", "Fer2", "Fer2LCH", "FRG1", "Gale", "gcm", "Gdh", "Gint3", "gogo", "grn", "gro", "gukh", "Hakai",
  "ham", "hdc", "Hey", "hig", "HmgD", "HmgZ", "hng3", "Hr51", "Hs6st", "htl", "hyx", "IA-2", "Imp", "Irp-1A", "jar", "jim", "jing", "Kaz-m1", "Kdm4B", "kirre",
  "kis", "KP78a", "KP78b", "Idh3a", "l(1)sc", "l(2)37Cg", "lin-28", "lola", "lov", "LRP1", "magu", "mamo", "Mes4", "Mi-2", "mim", "mir-13a", "mir-13b-1", "mir-2c", "mira", "msb1l", "msi", "Mtpalpha", "NAT1", "nerfin-1", "neur", "Nf1", "Nrg", "nub", "olf413", "Orct2",
  "osa", "oys", "Patr-1", "pdm2", "Pect", "Pex23", "PH4alphaEFB", "pico", "PIP82", "pk", "pnut", "pros", "PsGEF", "qkr58E-1", "qkr58E-3", "RabX6", "RasGAP1", "Ref2", "repo", "retn",
  "rgr", "rl", "RpS19b", "Rpt2", "run", "sba", "sbb", "scaRNA:MeU1b-A234", "SCCRO4", "scrt", "sel", "seq", "SF2", "sif", "SKIP", "sli", "sll", "slp2", "snoRNA:lola-a", "snoRNA:lola-b",
  "snoRNA:lola-c", "snoRNA:lola-d", "sns", "SoxN", "Sp1", "Ntan1", "spdo", "spg", "spi", "sprt", "sqa", "Src64B", "ssp3", "stg", "stx", "Su(Tpl)", "Sulf1", "Tango8", "Ten-a", "TfAP-2",
  "tgo", "tou", "tow", "Trap1", "Usp10", "uzip", "VepD", "Vha16-1", "vimar", "vvl", "wdp", "wge", "wor", "YL-1", "ymp", "zfh1", "zip", "zld")
pros_targets = c(
  "pros", "CG13321", "dpr7", "mex1", "lab", "toy", "bi", "SPoCk", "dpr7", "CG11489",
  "H15", "net", "m6", "Plc21C", "Lim1", "CG32307", "kn", "ap", "miple", "Mlc2",
  "Fas2", "disco", "CG11313", "CG4313", "slgA", "mRpS6", "Galpha73B", "wun", "Antp", "arg",
  "Eip75B", "CG14879", "Fps85D", "CG7051", "CG13661", "Fas1", "Atg1", "stumps", "CG8147", "Ptx1",
  "twi", "lace", "Dad", "CG7759", "CG31673", "beat-IIIc", "pxb", "GstD9", "gcm", "mam",
  "CG33514", "l(2)08717", "zfh1", "T48", "CG7023", "SP2637", "dve", "CG2014", "pnr", "CycE",
  "bowl", "mira", "CG6398", "dpn", "wun2", "insc", "ImpL2", "grh", "ImpL2", "ase",
  "Pvr", "gem", "CG13624", "CG1888", "Treh", "vn", "E2f", "stg", "trbl", "CG9772",
  "Mcr")

#DEG lists (same as list from code lines 231-233 (mud) and 290-292 (nanobody))
mud_degs = c("sordd1", "Hsp70Ab", "Snap25", "twit", "Prosalpha1", "grn", "DIP-alpha", "Dys", "CG12708", "Lsd-2", "CG6961", "CG1607", "PCB", "Imp", "MEP-1", "mira", "Hsp68", "mRpL34", "CG2818", "CG43759", "Cmtr1", "CG18190", "RpL39", "CG33774", "CG9674", "crc", "htk", "Marf", "ken", "Dll", "pbl", "slp2", "Atg13", "M7BP", "lbk", "clu", "Hsp26", "Su(var)3-3", "CG6701", "Polr2A", "bi", "CG5823", "CG3744", "Snap24", "Atxn7", "ckn", "dsh", "ct", "Cpsf6", "GlyRS", "Ufm1", "UQCR-6.4", "Nop17l", "CG8924", "CG17931", "CG43736", "EcR", "EndoA", "CG15646", "plum", "Pen", "rdgB", "Asap", "Plc21C", "ox", "Usp7", "wge", "CycE", "CG7637", "ed", "lqf", "Pat1", "Ubr1", "da", "CG34200", "RpL41", "emb", "ham", "BtbVII", "Rip11", "hrg", "AMPdeam", "PIG-T", "flw", "Psi", "hrm", "Dp", "CG17883", "CG4360", "Eip75B", "E(Pc)", "CG45049", "feo", "RpL29", "CG3224", "mRpL33", "pan", "Pkn", "Galphai", "CG13751", "how", "MFS17", "P32", "neur", "Top1", "Clic", "Sin3A", "CG32066", "AP-1gamma", "mxc", "SNF4Agamma", "swm", "Sec63", "Hipk", "CG10555", "cindr", "smog", "14-3-3zeta", "Tom7", "Kap-alpha3", "Prp4k", "und", "Fkbp12", "Cyt-c-p", "spdo", "blw", "Sf3b6", "Cnx99A", "MED19", "Mpcp2", "ND-ACP", "Hsc70-3", "nmo", "Lsm12a", "l(3)neo38", "Bacc", "HIP", "Sdc", "CG13920", "Inx3", "Ntf-2", "mt:ND6", "Rbp1-like", "Pp4-19C", "insb", "shg", "blot", "elav", "Ptpmeg2", "Optix", "Pa1", "CG18259", "CG32641", "nerfin-1", "tap", "CG17724", "Lac", "CG14545", "CG13029", "CG12496", "CG32640")
nano_degs = c("CG42402", "scro", "mld", "Pura", "Imp", "CG43759", "CG12708", "Hex-A", "CG30403", "slp1", "E(spl)mbeta-HLH", "slp2", "CycE", "RNaseX25", "Rab14", "bi", "WRNexo", "CG1607", "hig", "dpn", "unc-104", "pan", "CG42394", "bip1", "CG9328", "Ufm1", "OtopLa", "mira", "smal", "mRpS31", "scramb1", "SPARC", "E(spl)mgamma-HLH", "CG3402", "Ote", "ham", "Cortactin", "br", "dup", "P32", "CG34384", "viaf", "geminin", "Mcm6", "klu", "plum", "mamo", "Slbp", "Sema1a", "RhoGDI", "CG14207", "Mkrn1", "CG41378", "CG33774", "MFS17", "Myo81F", "fzy", "CG15646", "pix", "CG9034", "pbl", "CycB3", "mRpL33", "apt", "Rrp1", "Mcm7", "dre4", "RNASEK", "barc", "CG17493", "Pp1alpha-96A", "Hat1", "Mtch", "RPA2", "CG17715", "BCL7-like", "Baldspot", "ubl", "numb", "DENR", "mt:CoI", "Rac1", "E2f1", "CG12384", "Lamp1", "Nrg", "shg", "Jupiter", "Phs", "Lsm12a", "Argk1", "Eaat1", "tap", "erm", "Lac", "cas", "Sp1", "VepD", "Optix", "Pex7", "blot", "insb", "nerfin-1", "CG12496")

gene_sets <- list(pros_targets = pros_targets, dpn_targets = dpn_targets)
deg_lists <- list(mud_degs = mud_degs, nano_degs = nano_degs)
# Background genes: all genes considered in DEG analysis
background_genes <- rownames(seurat_obj)
n_perm <- 100000 # Number of permutations
# Initialize results storage
results <- data.frame(
  gene_set = character(),
  deg_lists = character(),
  observed_overlap = numeric(),
  deg_list_size = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE)
set.seed(69) # for nice reproducibility
# Loop over all combinations
for (gs_name in names(gene_sets)) {
  for (deg_name in names(deg_lists)) {
    gene_set <- gene_sets[[gs_name]]
    deg_list <- deg_lists[[deg_name]]
    # Observed overlap
    observed_overlap <- length(intersect(gene_set, deg_list))
    deg_list_size <- length(deg_list)
    # Permutation test
    overlaps <- numeric(n_perm)
    for (i in 1:n_perm) {
      random_set <- sample(background_genes, length(gene_set))
      overlaps[i] <- length(intersect(random_set, deg_list))}
    # Empirical p-value
    p_value <- mean(overlaps >= observed_overlap)
    # Store results
    results <- rbind(results, data.frame(
      gene_set = gs_name,
      deg_list = deg_name,
      observed_overlap = observed_overlap,
      deg_list_size = deg_list_size,
      p_value = p_value,
      stringsAsFactors = FALSE))}}
# View results
print(results)
#see which genes are the overlap
overlap_genes1 <- intersect(pros_targets, mud_degs)
overlap_genes2 <- intersect(pros_targets, nano_degs)
overlap_genes3 <- intersect(dpn_targets, mud_degs)
overlap_genes4 <- intersect(dpn_targets, nano_degs)
overlap_genes1
overlap_genes2
overlap_genes3
overlap_genes4


### Figure S3A - NB umap
#UMAP of nbs, all conditions together
# Extract UMAP coordinates and cluster info
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("15", "19")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p12 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_NBs.png", plot = p12, width = 6, height = 6, dpi = 300, bg = "white")


##Figure S3B NB marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
NB_genes = c("grh", "insc", "dpn", "mira", "Mcm7", "Mcm3", "klu", "Cks30A", "CycE", "CycB3", "CycA", "geminin", "PCNA", "polo", "Pen", "wor", "ase", "stg", "dUTPase", "numb", "Syp", "Ran", "His3.3A")
p13 = DotPlot(seurat_obj, features = NB_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),      
        axis.ticks = element_line(linewidth = 0.5), 
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),       
        plot.title = element_blank()) 
ggsave("Dotplot nb.png", plot = p13, bg = "white", width = 9, height = 6, dpi = 300)


### Figure S3C - INP umap
#UMAP of inps, all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("11")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p14 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_INPs.png", plot = p14, width = 6, height = 6, dpi = 300, bg = "white")


### Figure S3D - INP marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
INP_genes = c("ham", "erm", "opa", "mnd", "dpn", "klu", "CycE", "Mcm7", "edl", "hdly", "trn", "mamo", "Pen", "Galphai", "p23", "His3.3B")
p15 = DotPlot(seurat_obj, features = INP_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),  
        panel.grid = element_blank(),         
        plot.title = element_blank()) 
ggsave("Dotplot inp.png", plot = p15, bg = "white", width = 7, height = 6, dpi = 300)


### Figure S3E - GMC umap
#UMAP of gmcs, all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("5", "7", "9", "12")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p16 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_GMCs.png", plot = p16, width = 6, height = 6, dpi = 300, bg = "white")


### Figure S3F - GMC marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
GMC_genes = c("mira", "edl", "sprt", "grh", "Pex7", "cas", "msb1l", "insb", "tap", "dap", "stg", "Cdk1", "Galphai", "N", "Phs", "Bacc")
p17 = DotPlot(seurat_obj, features = GMC_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),   
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),  
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot gmc.png", plot = p17, bg = "white", width = 7, height = 6, dpi = 300)


### Figure S4A - newborn/immature neuron umap
#UMAP of newborn neurons,immature neurons all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("3", "13", "14", "8", "1", "18", "4", "2", "10")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p18 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_new,immature neurons.png", plot = p18, width = 6, height = 6, dpi = 300, bg = "white")


### Figure S4B - newborn/immature neuron marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
new_immature_genes = c("Hey", "elav", "fne", "CadN", "pros", "nSyb", "brp")
p19 = DotPlot(seurat_obj, features = new_immature_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),       
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot new-immature.png", plot = p19, bg = "white", width = 5, height = 6, dpi = 300)


### Figure S4C - mature neuron umap
#UMAP of mature neurons all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("21", "22", "23", "24", "26", "6", "16", "25", "27", "0", "17")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p20 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_mature neurons.png", plot = p20, width = 6, height = 6, dpi = 300, bg = "white")


### Figure S4D - mature neuron marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
mature_genes = c("nSyb", "brp", "VGlut", "VAChT", "ChAT", "Ace", "Gad1", "VGAT", "Gat", "Vmat", "ple", "DAT", "Ddc", "Tbh", "Tdc2", "SerT", "dimm", "Crz", "CCAP", "Burs", "AstC")
p21 = DotPlot(seurat_obj, features = mature_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),       
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),  
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot mature.png", plot = p21, bg = "white", width = 6.75, height = 6, dpi = 300)


### Figure S4E - Iro-C neuron umap
#UMAP of Iro-C neurons all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("21")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p22 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_iroC neurons.png", plot = p22, width = 6, height = 6, dpi = 300, bg = "white")


### Figure s4F - iro-C marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
iro_genes = c("ara", "caup", "mirr")
p23 = DotPlot(seurat_obj, features = iro_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),        
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),   
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot iro-c.png", plot = p23, bg = "white", width = 4, height = 6, dpi = 300)


### Figure S4G - kenyon cell umap
#UMAP of KCs all conditions together
Idents(seurat_obj) = "seurat_clusters"
umap_df <- as.data.frame(Embeddings(seurat_obj, "umap"))
umap_df$cluster <- Idents(seurat_obj)
# Rename columns for ggplot
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
cluster_colors <- c(
  "0" = "#F8766D", "1" = "#EF7F46", "2" = "#E38900", "3" = "#D59100", "4" = "#C49A00",
  "5" = "#B0A100", "6" = "#99A800", "7" = "#7CAE00", "8" = "#53B400", "9" = "#00B823",
  "10" = "#00BC56", "11" = "#00BF77", "12" = "#00C094", "13" = "#00C1AD", "14" = "#00BFC4",
  "15" = "#00BCD9", "16" = "#00B6EB", "17" = "#00AEF9", "18" = "#06A4FF", "19" = "#7698FF",
  "20" = "#A58AFF", "21" = "#C77CFF", "22" = "#DF70F8", "23" = "#F166E9", "24" = "#FB61D7",
  "25" = "#FF62C1", "26" = "#FF66A8", "27" = "#FE6D8C")
highlight_clusters <- c("22")
highlight_cells <- umap_df[umap_df$cluster %in% highlight_clusters, ]
other_cells <- umap_df[!umap_df$cluster %in% highlight_clusters, ]
highlight_colors <- cluster_colors[highlight_clusters]
p24 <- ggplot() +
  geom_point(data = other_cells, aes(x = UMAP_1, y = UMAP_2), color = "#D3D3D3", size = 1, alpha = 1) +
  geom_point(data = highlight_cells, aes(x = UMAP_1, y = UMAP_2, color = cluster), size = 1.5) +
  scale_color_manual(values = highlight_colors) +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(color = "black"),
        axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_line(color = "black"),
        legend.position = "none") +
  coord_fixed()
ggsave("umap_KCs.png", plot = p24, width = 6, height = 6, dpi = 300, bg = "white")


### Figure S4H - kenyon cell marker genes DotPlot
Idents(seurat_obj) = seurat_obj@meta.data$custom_label
KC_genes = c("Rgk1", "jdp", "prt", "Dop1R1", "Dop1R2", "Dop2R", "Nep1", "sNPF", "Ac78C", "Fas2", "trio", "Pka-C1", "Pka-R1", "Pka-R2")
p25 = DotPlot(seurat_obj, features = KC_genes, dot.scale = 5, col.min = 0) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title = element_blank(),         
        axis.ticks = element_line(linewidth = 0.5),  
        axis.line = element_line(linewidth = 0.5),   
        axis.ticks.length = unit(0.7, "mm"),
        panel.background = element_blank(),   
        panel.grid = element_blank(),        
        plot.title = element_blank()) 
ggsave("Dotplot KC.png", plot = p25, bg = "white", width = 4, height = 6, dpi = 300)


### Figure S5A - immature neuron split umap
idents <- c("control", "mud", "nanobody")
# Colors for clusters
highlight_colors <- c("1" = "#EF7F46", "2" = "#E38900", "4" = "#C49A00", "8" = "#53B400", "10" = "#00BC56", "18" = "#06A4FF", "other" = "lightgray")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  # Add a metadata column for highlight
  subset_obj$highlighted <- ifelse(Idents(subset_obj) %in% c("1", "2", "4", "8", "10", "18"), 
                                   as.character(Idents(subset_obj)), "other")
  p26 <- DimPlot(subset_obj, reduction = "umap", 
                 group.by = "highlighted",
                 cols = highlight_colors,
                 pt.size = 2) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    coord_fixed() +
    xlim(-11, 7) +              
    ylim(-10, 8)
  ggsave(filename = paste0("umap_clusters_1,2,4,8,10,18_highlighted_", ident, ".png"), plot = p26, bg = "white", width = 6, height = 6, dpi = 300)
}

### Figure S5B+C - count of immature neurons elav+  - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
# Define inputs - elav+ immature neurons
Idents(seurat_obj) <- "seurat_clusters"
clusters_of_interest <- c("1", "2", "4", "8", "10", "18")
gene_of_interest <- "elav"
samples <- c("control", "mud", "nanobody")
# Loop over each sample
for (sample_of_interest in samples) {
  # Subset cells for that sample
  sample_cells <- WhichCells(seurat_obj, expression = orig.ident == sample_of_interest)
  total_cells_in_sample <- length(sample_cells)
  # Subset to that sample
  sample_obj <- subset(seurat_obj, cells = sample_cells)
  # Get cells in specified clusters
  cluster_cells <- WhichCells(sample_obj, idents = clusters_of_interest)
  total_cells_in_clusters <- length(cluster_cells)
  # Subset again to those cluster cells
  cluster_obj <- subset(sample_obj, cells = cluster_cells)
  # Fetch gene expression and count nonzero
  expr_data <- FetchData(cluster_obj, vars = gene_of_interest)
  total_cells_expressing_gene <- sum(expr_data[[gene_of_interest]] > 0)
  # Print results
  cat("\n====", sample_of_interest, "====\n")
  cat("Total cells in sample:         ", total_cells_in_sample, "\n")
  cat("Total cells in clusters:       ", total_cells_in_clusters, "\n")
  cat("Cells expressing", gene_of_interest, ":", total_cells_expressing_gene, "\n")
}


### Figure S5D - mature neuron split umap 
idents <- c("control", "mud", "nanobody")
# Colors for clusters
highlight_colors <- c("0" = "#F8766D", "6" = "#99A800", "16" = "#00B6EB", "17" = "#00AEF9", "21" = "#C77CFF", "22" = "#DF70F8", "25" = "#FF62C1", "27" = "#FE6D8C", "other" = "lightgray")
for (ident in idents) {
  subset_obj <- subset(seurat_obj, subset = orig.ident == ident)
  Idents(subset_obj) <- "seurat_clusters"
  # Add a metadata column for highlight
  subset_obj$highlighted <- ifelse(Idents(subset_obj) %in% c("0", "6", "16", "17", "21", "22", "25", "27"), 
                                   as.character(Idents(subset_obj)), "other")
  p27 <- DimPlot(subset_obj, reduction = "umap", 
                 group.by = "highlighted",
                 cols = highlight_colors,
                 pt.size = 2) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_line(),
      legend.position = "none",
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank()) +
    coord_fixed() +
    xlim(-7, 13) +              
    ylim(-11.5, 8.5)
  ggsave(filename = paste0("umap_clusters_0,6,16,17,21,22,25,27_highlighted_", ident, ".png"), plot = p27, bg = "white", width = 6, height = 6, dpi = 300)
}


### Figure S5E+F - number mature neurons nSyb OR brp+ - numbers generated in R, normalization to library size/NBs done in excel, graph made in Prism
clusters_of_interest <- c("0", "6", "16", "17", "21", "22", "25", "27")
gene_of_interest <- c("nSyb", "brp")
samples <- c("control", "mud", "nanobody")
# Loop over each sample
for (sample_of_interest in samples) {
  # Subset cells for that sample
  sample_cells <- WhichCells(seurat_obj, expression = orig.ident == sample_of_interest)
  total_cells_in_sample <- length(sample_cells)
  # Subset to that sample
  sample_obj <- subset(seurat_obj, cells = sample_cells)
  # Get cells in specified clusters
  cluster_cells <- WhichCells(sample_obj, idents = clusters_of_interest)
  total_cells_in_clusters <- length(cluster_cells)
  # Subset again to those cluster cells
  cluster_obj <- subset(sample_obj, cells = cluster_cells)
  # Fetch gene expression and count nonzero
  expr_data <- FetchData(cluster_obj, vars = gene_of_interest)
  total_cells_expressing_either <- sum(expr_data[[gene_of_interest[1]]] > 0 | expr_data[[gene_of_interest[2]]] > 0)
  # Print results
  cat("\n====", sample_of_interest, "====\n")
  cat("Total cells in sample:          ", total_cells_in_sample, "\n")
  cat("Total cells in clusters:        ", total_cells_in_clusters, "\n")
  cat("Cells expressing", paste(gene_of_interest, collapse = " OR "), ":", total_cells_expressing_either, "\n")
}



### Figure S13A-G - volcano plots of NON-DEGs

Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"
library(org.Dm.eg.db)
library(AnnotationDbi)
library(GO.db)

###straight from flybase (insulin: GO:0032869, mediator: GO:0016592, oxphos: GO:0006123, apoptosis: GO:0097190, ribo: GO:0002181, size: GO:0045792+GO:0045793, quiescent: GO:0045839)
insulin_genes <- c("FBgn0000464", "FBgn0000659", "FBgn0001233", "FBgn0001247", "FBgn0001257", "FBgn0003256", "FBgn0003371", "FBgn0003963", "FBgn0004103", "FBgn0004177", "FBgn0004507", "FBgn0004638", "FBgn0004914", "FBgn0005198", "FBgn0010269", "FBgn0010379", "FBgn0010583", "FBgn0011573", "FBgn0015279", "FBgn0015509", "FBgn0016756", "FBgn0020386", "FBgn0020622", "FBgn0021796", "FBgn0023001", "FBgn0024248", "FBgn0024291", "FBgn0025625", "FBgn0025637", "FBgn0025638", "FBgn0026379", "FBgn0027052", "FBgn0027492", "FBgn0028717", "FBgn0028734", "FBgn0028978", "FBgn0029152", "FBgn0029840", "FBgn0030802", "FBgn0031006", "FBgn0033935", "FBgn0035626", "FBgn0036046", "FBgn0036690", "FBgn0036844", "FBgn0037248", "FBgn0038197", "FBgn0038279", "FBgn0039858", "FBgn0039924", "FBgn0041191", "FBgn0041210", "FBgn0042693", "FBgn0044046", "FBgn0044047", "FBgn0044048", "FBgn0044049", "FBgn0044050", "FBgn0044051", "FBgn0063667", "FBgn0086371", "FBgn0086779", "FBgn0259483", "FBgn0260439", "FBgn0261560", "FBgn0262103", "FBgn0262371", "FBgn0262432", "FBgn0262446", "FBgn0262458", "FBgn0262473", "FBgn0262656", "FBgn0263510", "FBgn0263593", "FBgn0263662", "FBgn0264075", "FBgn0264691", "FBgn0266076", "FBgn0266284", "FBgn0266411", "FBgn0267487", "FBgn0267824", "FBgn0283450", "FBgn0283468", "FBgn0283472", "FBgn0283499", "FBgn0286070", "FBgn0290397")
mediator_genes <- c("FBgn0001276", "FBgn0001324", "FBgn0003415", "FBgn0004597", "FBgn0013531", "FBgn0015618", "FBgn0024330", "FBgn0026873", "FBgn0027592", "FBgn0030091", "FBgn0034503", "FBgn0034707", "FBgn0034795", "FBgn0035145", "FBgn0035149", "FBgn0035754", "FBgn0035851", "FBgn0036581", "FBgn0036761", "FBgn0036811", "FBgn0037109", "FBgn0037262", "FBgn0037359", "FBgn0038578", "FBgn0038760", "FBgn0039337", "FBgn0039923", "FBgn0040020", "FBgn0040339", "FBgn0051390", "FBgn0052971", "FBgn0260401")
oxphos_genes <- c("FBgn0013674", "FBgn0013675", "FBgn0013676", "FBgn0015031", "FBgn0019624", "FBgn0031830", "FBgn0031831", "FBgn0032833", "FBgn0033020", "FBgn0034877", "FBgn0036830", "FBgn0037579", "FBgn0040529", "FBgn0040773", "FBgn0040793", "FBgn0050093", "FBgn0051644", "FBgn0052230", "FBgn0085201", "FBgn0086907", "FBgn0263911", "FBgn0265342", "FBgn0284248")
apop_genes <- c("FBgn0000320", "FBgn0002622", "FBgn0002936", "FBgn0003079", "FBgn0003118", "FBgn0003205", "FBgn0003731", "FBgn0003997", "FBgn0004436", "FBgn0011706", "FBgn0011739", "FBgn0011763", "FBgn0013762", "FBgn0014073", "FBgn0015799", "FBgn0015946", "FBgn0019686", "FBgn0024329", "FBgn0026404", "FBgn0027491", "FBgn0029131", "FBgn0029522", "FBgn0029524", "FBgn0029594", "FBgn0030028", "FBgn0030263", "FBgn0030573", "FBgn0030613", "FBgn0030964", "FBgn0033624", "FBgn0033783", "FBgn0033985", "FBgn0035025", "FBgn0035871", "FBgn0036887", "FBgn0037506", "FBgn0037874", "FBgn0038209", "FBgn0038928", "FBgn0039044", "FBgn0039140", "FBgn0039338", "FBgn0039809", "FBgn0040294", "FBgn0040308", "FBgn0045035", "FBgn0050090", "FBgn0052202", "FBgn0052817", "FBgn0250848", "FBgn0259152", "FBgn0260744", "FBgn0261276", "FBgn0261456", "FBgn0261530", "FBgn0261984", "FBgn0262451", "FBgn0264607")
ribo_genes <- c("FBgn0000100", "FBgn0000146", "FBgn0001942", "FBgn0002579", "FBgn0002590", "FBgn0002593", "FBgn0002622", "FBgn0002626", "FBgn0002774", "FBgn0003274", "FBgn0003279", "FBgn0003517", "FBgn0003941", "FBgn0003942", "FBgn0004403", "FBgn0004404", "FBgn0004419", "FBgn0004867", "FBgn0004882", "FBgn0004926", "FBgn0005533", "FBgn0005593", "FBgn0010078", "FBgn0010198", "FBgn0010265", "FBgn0010339", "FBgn0010408", "FBgn0010409", "FBgn0010411", "FBgn0010412", "FBgn0011207", "FBgn0011272", "FBgn0011284", "FBgn0011640", "FBgn0013325", "FBgn0014026", "FBgn0015218", "FBgn0015288", "FBgn0015521", "FBgn0015756", "FBgn0015834", "FBgn0016726", "FBgn0017545", "FBgn0017579", "FBgn0019936", "FBgn0020618", "FBgn0020910", "FBgn0021875", "FBgn0023170", "FBgn0024733", "FBgn0026259", "FBgn0026372", "FBgn0027494", "FBgn0027524", "FBgn0028697", "FBgn0029785", "FBgn0029833", "FBgn0029891", "FBgn0029897", "FBgn0030136", "FBgn0030616", "FBgn0030719", "FBgn0030802", "FBgn0031115", "FBgn0031497", "FBgn0031980", "FBgn0032261", "FBgn0032404", "FBgn0032518", "FBgn0032919", "FBgn0032987", "FBgn0033317", "FBgn0033485", "FBgn0033555", "FBgn0033699", "FBgn0033884", "FBgn0033902", "FBgn0033912", "FBgn0034029", "FBgn0034138", "FBgn0034196", "FBgn0034743", "FBgn0034802", "FBgn0034822", "FBgn0034837", "FBgn0034858", "FBgn0034968", "FBgn0035024", "FBgn0035422", "FBgn0035423", "FBgn0035753", "FBgn0036213", "FBgn0036825", "FBgn0036974", "FBgn0037249", "FBgn0037328", "FBgn0037351", "FBgn0037686", "FBgn0037899", "FBgn0037901", "FBgn0038277", "FBgn0038281", "FBgn0038471", "FBgn0038723", "FBgn0038834", "FBgn0038861", "FBgn0039129", "FBgn0039163", "FBgn0039291", "FBgn0039300", "FBgn0039359", "FBgn0039406", "FBgn0039565", "FBgn0039588", "FBgn0039713", "FBgn0039739", "FBgn0039757", "FBgn0039857", "FBgn0040007", "FBgn0041588", "FBgn0042712", "FBgn0050100", "FBgn0064225", "FBgn0066084", "FBgn0085211", "FBgn0086472", "FBgn0086710", "FBgn0259152", "FBgn0261592", "FBgn0261596", "FBgn0261597", "FBgn0261599", "FBgn0261602", "FBgn0261608", "FBgn0261618", "FBgn0261710", "FBgn0262517", "FBgn0263740", "FBgn0263987", "FBgn0264307", "FBgn0285947", "FBgn0285948", "FBgn0285949", "FBgn0285950", "FBgn0285952", "FBgn0286213")
size_genes <- c("FBgn0002914", "FBgn0003041", "FBgn0003525", "FBgn0004390", "FBgn0005198", "FBgn0011259", "FBgn0022800", "FBgn0023169", "FBgn0025743", "FBgn0025836", "FBgn0026375", "FBgn0026379", "FBgn0030800", "FBgn0035227", "FBgn0036368", "FBgn0036397", "FBgn0038197", "FBgn0039083", "FBgn0040505", "FBgn0052703", "FBgn0261560", "FBgn0290397", "FBgn0001965", "FBgn0003205", "FBgn0003256", "FBgn0004638", "FBgn0010379", "FBgn0013987", "FBgn0015279", "FBgn0015402", "FBgn0015765", "FBgn0019990", "FBgn0020386", "FBgn0021796", "FBgn0024248", "FBgn0024329", "FBgn0024846", "FBgn0026401", "FBgn0028978", "FBgn0029840", "FBgn0031006", "FBgn0031399", "FBgn0031888", "FBgn0032006", "FBgn0032840", "FBgn0033247", "FBgn0036046", "FBgn0037491", "FBgn0037874", "FBgn0040298", "FBgn0041191", "FBgn0085407", "FBgn0086687", "FBgn0261524", "FBgn0262656", "FBgn0263395", "FBgn0263980", "FBgn0264691", "FBgn0266756", "FBgn0267390", "FBgn0283472", "FBgn0283499", "FBgn0283724")
quiesc_genes = c("Thor","E23","CG1572","CG44325","Ccdc85","Chd64","trbl")
#turn them to gene names
fbgn_to_symbol <- function(fbgn_ids) {
  mapping <- AnnotationDbi::select(
    org.Dm.eg.db,
    keys = fbgn_ids,
    keytype = "FLYBASE",
    columns = "SYMBOL")
  sort(unique(na.omit(mapping$SYMBOL)))}
mediator_genes <- fbgn_to_symbol(mediator_genes)
insulin_genes  <- fbgn_to_symbol(insulin_genes)
oxphos_genes   <- fbgn_to_symbol(oxphos_genes)
apop_genes     <- fbgn_to_symbol(apop_genes)
ribo_genes     <- fbgn_to_symbol(ribo_genes)
size_genes  <- fbgn_to_symbol(size_genes)

gene_lists <- list(insulin = insulin_genes, mediator = mediator_genes, oxphos = oxphos_genes, apoptosis = apop_genes, sizereg = size_genes, ribosome = ribo_genes, quiescence = quiesc_genes)

### ctrl vs mud first
Idents(seurat_obj) = "seurat_clusters"
nb_subset = subset(seurat_obj, idents = c("15","19"))
Idents(nb_subset) = "orig.ident"

markers3 <- FindMarkers(nb_subset, ident.1 = "mud", ident.2 = "control", only.pos = FALSE, min.pct = 0)
for (set_name in names(gene_lists)) {
  genes_of_interest <- gene_lists[[set_name]]
  plot_data <- markers3[rownames(markers3) %in% genes_of_interest, ]
  plot_data$cutoff <- ifelse(plot_data$pct.1 >= 0.25 | plot_data$pct.2 >= 0.25, "Passes 25% cutoff", "Fails 25% cutoff")
  p28 <- ggplot(plot_data, aes(x = avg_log2FC, y = -log10(p_val_adj), color = cutoff)) +
    geom_point(size = 2) +
    scale_color_manual(values = c("Fails 25% cutoff" = "red", "Passes 25% cutoff" = "blue")) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.001), linetype = "dashed") +
    scale_x_continuous(limits = c(-3.5, 3.5)) +
    scale_y_continuous(limits = c(0, 100)) +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none") +
    labs(x = NULL, y = NULL)
  ggsave(paste0("volcano_", set_name, "_mud.png"), plot = p28, width = 5, height = 5, dpi = 300, bg = "white")}

### ctrl vs nanobody second
markers4 <- FindMarkers(nb_subset, ident.1 = "nanobody", ident.2 = "control", only.pos = FALSE, min.pct = 0)
for (set_name in names(gene_lists)) {
  genes_of_interest <- gene_lists[[set_name]]
  plot_data <- markers4[rownames(markers4) %in% genes_of_interest, ]
  plot_data$cutoff <- ifelse(plot_data$pct.1 >= 0.25 | plot_data$pct.2 >= 0.25, "Passes 25% cutoff", "Fails 25% cutoff")
  p29 <- ggplot(plot_data, aes(x = avg_log2FC, y = -log10(p_val_adj), color = cutoff)) +
    geom_point(size = 2) +
    scale_color_manual(values = c("Fails 25% cutoff" = "red", "Passes 25% cutoff" = "blue")) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.001), linetype = "dashed") +
    scale_x_continuous(limits = c(-3.5, 3.5)) +
    scale_y_continuous(limits = c(0, 100)) +
    theme(axis.text.x = element_blank(), axis.text.y = element_blank(), legend.position = "none") +
    labs(x = NULL, y = NULL)
  ggsave(paste0("volcano_", set_name, "_nano.png"), plot = p29, width = 5, height = 5, dpi = 300, bg = "white")}

#for being able to attribute genes to dots
for (set_name in names(gene_lists)) {
  genes_of_interest <- gene_lists[[set_name]]
  df <- markers3[rownames(markers3) %in% genes_of_interest, ]
  df$gene <- rownames(df)
  write.csv(df, paste0("markers3_", set_name, ".csv"), row.names = FALSE)}
for (set_name in names(gene_lists)) {
  genes_of_interest <- gene_lists[[set_name]]
  df <- markers4[rownames(markers4) %in% genes_of_interest, ]
  df$gene <- rownames(df)
  write.csv(df, paste0("markers4_", set_name, ".csv"), row.names = FALSE)}


### Figure S13E - Violin plot of module score of apoptosis genes
apop_genes = c("rpr", "hid", "grim", "skl", "HtrA2", "Prx4")
seurat_obj <- AddModuleScore(seurat_obj, features = list(apop_genes), name = "apop")
p30 = VlnPlot(seurat_obj, features = "apop1", group.by = "orig.ident", pt.size = 0) + 
  scale_fill_manual(values = c(control = "#1c75bc", mud = "#F7941D", nanobody = "#008000")) +
  theme(legend.position = "none", axis.title = element_blank(), axis.text.x = element_blank(), axis.text.y = element_blank(), plot.title = element_blank())
p30$layers[[1]]$aes_params$linewidth <- 0.5
ggsave("apop_violin.png", plot = p30, width = 2, height = 2, units = "in", dpi = 300)

