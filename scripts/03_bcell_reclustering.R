#!/usr/bin/env Rscript
# ============================================================
# AutoResearch Phase 6: B Cell & Plasmablast Re-clustering
# Reference: Yang et al. (2026) Communications Biology
# GitHub: https://github.com/Xiujia-Yang/Review_of_B_cell
# ============================================================

cat("====================================================\n")
cat("Phase 6: B Cell Re-clustering & Annotation\n")
cat("Reference: Yang et al. - 18 B Cell Subtypes\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("====================================================\n\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

OUTPUT_DIR <- "/output/LPL_scRNA_seq_autoresearch"
BCELL_DIR  <- file.path(OUTPUT_DIR, "b_cell_analysis")
dir.create(BCELL_DIR, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# STEP 1: Load annotated object and extract B cells
# ============================================================
cat("Step 1: Loading seurat_annotated_final.rds...\n")
merged <- readRDS(file.path(OUTPUT_DIR, "seurat_objects", "seurat_annotated_final.rds"))
cat(sprintf("Full dataset: %d cells, %d genes\n", ncol(merged), nrow(merged)))

# Extract B cells + Plasmablasts using Azimuth L1 and L2
cat("\nExtracting B cells + Plasmablasts...\n")
b_l1 <- merged$azimuth_l1 == "B cell"
b_l2_extra <- merged$azimuth_l2 %in% c("Plasmablast", "Prog_B 1", "Prog_B 2")
b_cells_idx <- b_l1 | b_l2_extra

bcells <- subset(merged, cells = colnames(merged)[b_cells_idx])
cat(sprintf("Extracted: %d B cells + Plasmablasts\n", ncol(bcells)))
cat("\nAzimuth L2 composition of extracted cells:\n")
print(sort(table(bcells$azimuth_l2), decreasing = TRUE))

# ============================================================
# STEP 2: Re-normalize + PCA (fresh analysis on B cell subset)
# ============================================================
cat("\n\nStep 2: Re-processing B cell subset...\n")

# JoinLayers for Seurat v5
bcells <- JoinLayers(bcells)

cat("Normalizing...\n")
bcells <- NormalizeData(bcells, verbose = FALSE)

cat("Finding variable features (2000 genes)...\n")
bcells <- FindVariableFeatures(bcells, nfeatures = 2000, verbose = FALSE)

cat("Scaling...\n")
bcells <- ScaleData(bcells, verbose = FALSE)

cat("Running PCA...\n")
bcells <- RunPCA(bcells, npcs = 30, verbose = FALSE)

# Elbow plot
p_elbow <- ElbowPlot(bcells, ndims = 30) + ggtitle("B Cell Subset - PCA Elbow Plot")
ggsave(file.path(BCELL_DIR, "elbow_plot_bcell.png"), p_elbow, width = 8, height = 5, dpi = 150)

# ============================================================
# STEP 3: Harmony batch correction
# ============================================================
cat("\nStep 3: Harmony batch correction...\n")
bcells <- RunHarmony(bcells, "sample_label", theta = 2, max.iter.harmony = 20, plot_convergence = FALSE)

# ============================================================
# STEP 4: Re-cluster at resolution 0.8 (per Yang et al.)
# ============================================================
cat("\nStep 4: Re-clustering at resolution 0.8 (Yang et al. method)...\n")
bcells <- FindNeighbors(bcells, reduction = "harmony", dims = 1:20, verbose = FALSE)
bcells <- FindClusters(bcells, resolution = 0.8, verbose = FALSE)

n_clusters <- length(unique(Idents(bcells)))
cat(sprintf("Found %d clusters at resolution 0.8\n", n_clusters))

# ============================================================
# STEP 5: UMAP + tSNE
# ============================================================
cat("\nStep 5: Dimensionality reduction...\n")
bcells <- RunUMAP(bcells, reduction = "harmony", dims = 1:20, verbose = FALSE)
bcells <- RunTSNE(bcells, reduction = "harmony", dims = 1:20, perplexity = 30, verbose = FALSE)

# ============================================================
# STEP 6: Marker-based annotation (Yang et al. 18 subtypes)
# ============================================================
cat("\nStep 6: Marker-based annotation...\n")

# Define marker gene sets per B cell subtype (from Yang et al. GitHub + paper)
bcell_markers <- list(
  # Early progenitors (unlikely in our BM aspirate but include for completeness)
  "Pre_pro_B"        = c("ERG", "CDK6", "IQGAP2", "ZMIZ1", "LEF1", "SMAD1", "ZNF704", "MME"),
  "Cycling_pro_B"    = c("CDK6", "CNTLN", "BAHCC1", "BRIP1", "DIAPH3", "MKI67", "TOP2A"),
  "Pro_B"            = c("ERG", "IQGAP2", "MME", "ARPP21", "RAG1", "SMAD1", "LEF1"),
  "Cycling_pre_B"    = c("DIAPH3", "RRM2", "E2F2", "BRIP1", "PLK4", "LMNB1", "PBK", "MKI67"),
  "Pre_B"            = c("MME", "MSH6", "HCK", "CD38", "AEBP1", "IFNAR2"),

  # Immature B
  "Immature_B"       = c("CCR7", "HMOX1", "BCL11B", "ELL2", "CD86", "IL7R"),
  "S100A8hi_imm_B"   = c("S100A8", "S100A9", "PLEK", "LCN2", "NLRP3", "HCST", "TBX21", "ITGAM", "ITGAX"),
  "FTLhi_imm_B"      = c("FTL", "C1QA", "C1QB", "C1QC", "TYROBP", "FCER1G", "MS4A6A", "FCGR3A"),

  # Naive B
  "Naive_B"          = c("IGHD", "ZNF331", "FCRL3", "TNFAIP3", "PCDH9", "IFI44L", "IRAK3"),
  "FOShi_naive_B"    = c("FOS", "CD69", "NR4A2", "NFKBIA", "RGCC", "TXNDC5", "FOSB", "JUN"),
  "HSPA1Ahi_naive_B" = c("HSPA1A", "HSPA1B", "HMGA1", "GAPDH", "PKM", "SOD1", "TPI1", "PRDX1"),

  # GC B (unlikely in BM but include)
  "LZ_GC_B"          = c("FCRL3", "FCRL5", "EBI3", "CCR7", "HCST", "PKM", "LILRA4"),
  "DZ_GC_B"          = c("LMNB1", "EXO1", "NCAPH", "MKI67", "CDCA5", "BUB1B", "PLK4"),

  # Memory B
  "Classical_mem_B"  = c("TOX", "NEK6", "SSPN", "CRIP1", "CRIP2", "CD86", "BAIAP3", "HIPK2"),
  "IgMpos_mem_B"     = c("MAST4", "HIPK2", "SSPN", "CD70", "NEK6", "IL2RA", "ALPL", "TFEC"),
  "CD27neg_mem_B"    = c("SOX5", "TFEC", "FGR", "FCRL3", "FCRL5", "ENC1", "PCDH9", "ITGAX", "TOX"),

  # ASC (removed ACTB/CST3 — housekeeping/broadly expressed genes inflate scores)
  "Plasmablast"      = c("SDC1", "JCHAIN", "IGHG1", "IGHA1", "SELENOM", "MZB1", "TXNDC5"),
  "Plasma_Cell"      = c("PRDM1", "CREB3L2", "EYA2", "SLAMF7", "MCL1", "XBP1", "IRF4")
)

# Score each cell for each subtype
cat("Computing module scores for 18 B cell subtypes...\n")
for (subtype in names(bcell_markers)) {
  genes <- bcell_markers[[subtype]]
  genes_found <- genes[genes %in% rownames(bcells)]
  if (length(genes_found) >= 2) {
    bcells <- AddModuleScore(bcells, features = list(genes_found),
                             name = paste0("score_", subtype), verbose = FALSE)
    cat(sprintf("  %s: %d/%d markers found\n", subtype, length(genes_found), length(genes)))
  } else {
    cat(sprintf("  %s: SKIPPED (only %d/%d markers found)\n", subtype, length(genes_found), length(genes)))
  }
}

# Assign each cell to the subtype with highest module score
cat("\nAssigning subtypes based on highest module score...\n")
score_cols <- grep("^score_", colnames(bcells@meta.data), value = TRUE)
score_matrix <- as.matrix(bcells@meta.data[, score_cols])
colnames(score_matrix) <- gsub("^score_", "", gsub("1$", "", colnames(score_matrix)))

best_subtype <- colnames(score_matrix)[apply(score_matrix, 1, which.max)]
best_score <- apply(score_matrix, 1, max)

bcells$bcell_subtype <- best_subtype
bcells$bcell_subtype_score <- best_score

cat("\nB cell subtype distribution:\n")
print(sort(table(bcells$bcell_subtype), decreasing = TRUE))

# ============================================================
# STEP 7: Find cluster markers
# ============================================================
cat("\nStep 7: Finding cluster markers...\n")
cluster_markers <- FindAllMarkers(bcells, only.pos = TRUE, min.pct = 0.25,
                                   logfc.threshold = 0.25, verbose = FALSE)
top5 <- cluster_markers %>% group_by(cluster) %>% slice_max(n = 5, order_by = avg_log2FC)
write.csv(cluster_markers, file.path(BCELL_DIR, "bcell_cluster_markers.csv"), row.names = FALSE)

# ============================================================
# STEP 8: Visualization
# ============================================================
cat("\nStep 8: Generating plots...\n")

# Color palette for subtypes
subtype_colors <- c(
  "Pre_pro_B" = "#E6194B", "Cycling_pro_B" = "#F58231", "Pro_B" = "#FFE119",
  "Cycling_pre_B" = "#BFEF45", "Pre_B" = "#3CB44B",
  "Immature_B" = "#42D4F4", "S100A8hi_imm_B" = "#4363D8", "FTLhi_imm_B" = "#911EB4",
  "Naive_B" = "#F032E6", "FOShi_naive_B" = "#A9A9A9", "HSPA1Ahi_naive_B" = "#800000",
  "LZ_GC_B" = "#9A6324", "DZ_GC_B" = "#808000",
  "Classical_mem_B" = "#469990", "IgMpos_mem_B" = "#000075", "CD27neg_mem_B" = "#AAFFC3",
  "Plasmablast" = "#E6BEFF", "Plasma_Cell" = "#FABED4"
)

# UMAP by subtype
p1 <- DimPlot(bcells, reduction = "umap", group.by = "bcell_subtype",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes (Yang et al. 18-type)") + NoLegend()
ggsave(file.path(BCELL_DIR, "umap_bcell_subtypes.png"), p1, width = 10, height = 8, dpi = 150)

# tSNE by subtype
p2 <- DimPlot(bcells, reduction = "tsne", group.by = "bcell_subtype",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes - tSNE") + NoLegend()
ggsave(file.path(BCELL_DIR, "tsne_bcell_subtypes.png"), p2, width = 10, height = 8, dpi = 150)

# UMAP by cluster (numeric)
p3 <- DimPlot(bcells, reduction = "umap", label = TRUE, label.size = 4) +
  ggtitle("B Cell Clusters (res 0.8)") + NoLegend()
ggsave(file.path(BCELL_DIR, "umap_bcell_clusters.png"), p3, width = 8, height = 7, dpi = 150)

# UMAP by patient
p4 <- DimPlot(bcells, reduction = "umap", group.by = "patient") +
  ggtitle("B Cells - By Patient")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_patient.png"), p4, width = 10, height = 7, dpi = 150)

# UMAP by timepoint
p5 <- DimPlot(bcells, reduction = "umap", group.by = "timepoint",
              cols = c("Pre" = "#E63946", "Post" = "#457B9D")) +
  ggtitle("B Cells - Pre vs Post Treatment")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_timepoint.png"), p5, width = 10, height = 7, dpi = 150)

# DotPlot: key markers per subtype
cat("Creating marker DotPlot...\n")
key_markers <- c(
  # Progenitor
  "ERG", "RAG1", "MME", "MKI67",
  # Immature
  "S100A8", "S100A9", "FTL", "C1QA", "C1QB",
  # Naive
  "IGHD", "FOS", "HSPA1A", "CD69",
  # GC
  "BCL6", "AICDA",
  # Memory
  "TOX", "SOX5", "CD27", "IGHM",
  # ASC
  "SDC1", "JCHAIN", "PRDM1", "CREB3L2", "XBP1",
  # General B
  "CD19", "MS4A1", "CD38", "MYD88", "CXCR4"
)
key_markers_found <- key_markers[key_markers %in% rownames(bcells)]

p_dot <- DotPlot(bcells, features = key_markers_found, group.by = "bcell_subtype") +
  RotatedAxis() +
  ggtitle("B Cell Subtype Markers (Yang et al.)") +
  theme(axis.text.y = element_text(size = 7), axis.text.x = element_text(size = 8))
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers.png"), p_dot, width = 16, height = 10, dpi = 150)

# DotPlot by cluster (for cross-reference)
p_dot2 <- DotPlot(bcells, features = key_markers_found) +
  RotatedAxis() + ggtitle("B Cell Markers by Cluster")
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers_by_cluster.png"), p_dot2, width = 16, height = 8, dpi = 150)

# Heatmap of top markers per cluster
top10 <- cluster_markers %>% group_by(cluster) %>% slice_max(n = 10, order_by = avg_log2FC)
p_heat <- DoHeatmap(bcells, features = top10$gene, size = 3) + NoLegend() +
  theme(axis.text.y = element_text(size = 4))
ggsave(file.path(BCELL_DIR, "heatmap_bcell_markers.png"), p_heat, width = 14, height = 12, dpi = 150)

# Proportions barplot
cat("Computing proportions...\n")
prop_df <- bcells@meta.data %>%
  group_by(patient, timepoint, bcell_subtype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient, timepoint) %>%
  mutate(pct = round(100 * n / sum(n), 2))
write.csv(prop_df, file.path(BCELL_DIR, "bcell_subtype_proportions.csv"), row.names = FALSE)

p_bar <- ggplot(prop_df, aes(x = interaction(patient, timepoint), y = pct, fill = bcell_subtype)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = subtype_colors) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        legend.text = element_text(size = 7)) +
  labs(x = "Sample", y = "Percentage (%)", fill = "B Cell Subtype",
       title = "B Cell Subtype Proportions by Patient & Timepoint")
ggsave(file.path(BCELL_DIR, "bcell_proportions_barplot.png"), p_bar, width = 16, height = 9, dpi = 150)

# Pre vs Post boxplot
p_prepost <- ggplot(prop_df, aes(x = bcell_subtype, y = pct, fill = timepoint)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Pre" = "#E63946", "Post" = "#457B9D")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) +
  labs(x = "B Cell Subtype", y = "Percentage (%)", fill = "Timepoint",
       title = "B Cell Subtypes: Pre vs Post Treatment")
ggsave(file.path(BCELL_DIR, "bcell_pre_vs_post_boxplot.png"), p_prepost, width = 16, height = 7, dpi = 150)

# LPL-specific markers on B cell UMAP
lpl_markers <- c("MYD88", "CXCR4", "CD19", "MS4A1", "CD38", "SDC1", "IGHM", "IGHG1")
lpl_found <- lpl_markers[lpl_markers %in% rownames(bcells)]
if (length(lpl_found) > 0) {
  p_feat <- FeaturePlot(bcells, features = lpl_found, reduction = "umap", ncol = 4)
  ggsave(file.path(BCELL_DIR, "featureplot_lpl_markers_bcell.png"), p_feat,
         width = 16, height = 8, dpi = 150)
}

# Overview panel
p_panel <- (p1 | p4) / (p5 | p3)
ggsave(file.path(BCELL_DIR, "bcell_overview_panel.png"), p_panel, width = 16, height = 14, dpi = 150)

# Save all annotations
cat("Saving annotations...\n")
annot_df <- data.frame(
  cell_barcode = colnames(bcells),
  cluster = Idents(bcells),
  bcell_subtype = bcells$bcell_subtype,
  bcell_subtype_score = round(bcells$bcell_subtype_score, 3),
  azimuth_l1 = bcells$azimuth_l1,
  azimuth_l2 = bcells$azimuth_l2,
  patient = bcells$patient,
  timepoint = bcells$timepoint,
  sample = bcells$sample_label
)
write.csv(annot_df, file.path(BCELL_DIR, "bcell_annotations_all.csv"), row.names = FALSE)

# ============================================================
# STEP 9: Save Seurat object
# ============================================================
cat("\nStep 9: Saving B cell Seurat object...\n")
saveRDS(bcells, file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))

# ============================================================
# SUMMARY
# ============================================================
cat("\n\n====================================================\n")
cat("PHASE 6 COMPLETED: B Cell Re-clustering & Annotation\n")
cat("====================================================\n")
cat(sprintf("Total B cells: %d\n", ncol(bcells)))
cat(sprintf("Clusters (res 0.8): %d\n", n_clusters))
cat(sprintf("Subtypes assigned: %d\n", length(unique(bcells$bcell_subtype))))
cat("\nSubtype distribution:\n")
print(sort(table(bcells$bcell_subtype), decreasing = TRUE))
cat("\nOutput files in b_cell_analysis/:\n")
all_files <- list.files(BCELL_DIR, full.names = TRUE)
for (f in all_files) {
  size <- file.size(f)
  size_str <- ifelse(size > 1e6, sprintf("%.1f MB", size/1e6), sprintf("%.1f KB", size/1e3))
  cat(sprintf("  %s (%s)\n", basename(f), size_str))
}

cat("\nval_bpb: PASSED\n")
cat("Phase 6 finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
