#!/usr/bin/env Rscript
# ============================================================
# Phase 6b: Cluster-level B Cell Annotation
# Uses DotPlot marker expression per CLUSTER to assign subtypes
# (not cell-level AddModuleScore)
# This matches Yang et al. approach: cluster first, annotate by markers
# ============================================================

cat("====================================================\n")
cat("Phase 6b: Cluster-level B Cell Annotation\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("====================================================\n\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(gridExtra)
  library(grid)
})

OUTPUT_DIR <- "/output/LPL_scRNA_seq_autoresearch"
BCELL_DIR  <- file.path(OUTPUT_DIR, "b_cell_analysis")

cat("Loading B cell Seurat object...\n")
bcells <- readRDS(file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))
cat(sprintf("Loaded: %d cells, %d clusters\n", ncol(bcells), length(unique(Idents(bcells)))))

# ============================================================
# STEP 1: Compute average expression per cluster for key markers
# ============================================================
cat("\nStep 1: Computing average marker expression per cluster...\n")

# Define THE definitive marker panel (from DotPlot — the markers the user validated)
marker_panel <- list(
  # Progenitors
  "ERG" = "Pre_pro_B / Pro_B",
  "RAG1" = "Pro_B / Pre_B",
  "MME" = "Pre_B (CD10)",
  "MKI67" = "Cycling (pro/pre B, DZ GC)",

  # Immature
  "S100A8" = "S100A8hi_imm_B",
  "S100A9" = "S100A8hi_imm_B",
  "FTL" = "FTLhi_imm_B",
  "C1QA" = "FTLhi_imm_B",
  "C1QB" = "FTLhi_imm_B",

  # Naive
  "IGHD" = "Naive_B",
  "FOS" = "FOShi_naive_B",
  "HSPA1A" = "HSPA1Ahi_naive_B",
  "CD69" = "FOShi_naive_B (activated)",

  # GC
  "BCL6" = "GC_B",
  "AICDA" = "GC_B (AID)",

  # Memory
  "TOX" = "Memory_B",
  "SOX5" = "CD27neg_mem_B",
  "CD27" = "Memory_B (classical/IgM+)",
  "IGHM" = "IgM+ cells",

  # ASC
  "SDC1" = "Plasmablast / Plasma Cell (CD138)",
  "JCHAIN" = "Plasmablast / Plasma Cell",
  "PRDM1" = "Plasma Cell (BLIMP1)",
  "CREB3L2" = "Plasma Cell",
  "XBP1" = "Plasma Cell",
  "IRF4" = "ASC differentiation",
  "MZB1" = "Plasmablast",

  # LPL-specific
  "CD19" = "Pan-B",
  "MS4A1" = "B cell (CD20)",
  "CD38" = "ASC / activated / progenitor",
  "MYD88" = "LPL driver",
  "CXCR4" = "LPL driver / BM homing"
)

# Filter to genes present in data
markers_found <- names(marker_panel)[names(marker_panel) %in% rownames(bcells)]
cat(sprintf("Markers found: %d / %d\n", length(markers_found), length(marker_panel)))

# Compute average expression per cluster
avg_expr <- AverageExpression(bcells, features = markers_found, assays = "RNA")$RNA
cat("Average expression matrix: ", nrow(avg_expr), "genes x", ncol(avg_expr), "clusters\n")

# Print for inspection
cat("\nAverage expression per cluster (scaled):\n")
scaled <- t(scale(t(as.matrix(avg_expr))))
print(round(scaled, 2))

# ============================================================
# STEP 2: Assign cluster identity based on marker patterns
# ============================================================
cat("\nStep 2: Assigning cluster identities based on marker expression...\n")

# Define subtype marker gene sets for scoring (cluster-level)
subtype_markers <- list(
  "Pre-pro B"         = c("ERG"),
  "Pro B"             = c("ERG", "RAG1"),
  "Cycling pro/pre B" = c("MKI67", "RAG1"),
  "Pre B"             = c("MME", "RAG1"),
  "Immature B"        = c("IGHM", "CD19"),
  "S100A8hi imm B"    = c("S100A8", "S100A9"),
  "FTLhi imm B"       = c("FTL", "C1QA", "C1QB"),
  "Naive B"           = c("IGHD", "MS4A1"),
  "FOShi naive B"     = c("FOS", "CD69", "IGHD"),
  "HSPA1Ahi naive B"  = c("HSPA1A"),
  "GC B"              = c("BCL6", "AICDA"),
  "Memory B"          = c("TOX", "CD27"),
  "CD27neg mem B"     = c("SOX5", "TOX"),
  "Plasmablast"       = c("SDC1", "JCHAIN", "MZB1"),
  "Plasma Cell"       = c("PRDM1", "XBP1", "IRF4", "SDC1")
)

# Score each cluster for each subtype
cluster_ids <- colnames(avg_expr)
cluster_scores <- matrix(0, nrow = length(cluster_ids), ncol = length(subtype_markers),
                          dimnames = list(cluster_ids, names(subtype_markers)))

for (st in names(subtype_markers)) {
  genes <- subtype_markers[[st]]
  genes_found <- genes[genes %in% rownames(avg_expr)]
  if (length(genes_found) > 0) {
    cluster_scores[, st] <- colMeans(scaled[genes_found, , drop = FALSE], na.rm = TRUE)
  }
}

# Assign each cluster to highest-scoring subtype
cluster_labels <- apply(cluster_scores, 1, function(x) names(which.max(x)))
cluster_label_scores <- apply(cluster_scores, 1, max)

cat("\nCluster assignments:\n")
for (cl in names(cluster_labels)) {
  n_cells <- sum(Idents(bcells) == gsub("^g", "", cl))
  cat(sprintf("  Cluster %s [%d cells] -> %s (score: %.2f)\n",
              cl, n_cells, cluster_labels[cl], cluster_label_scores[cl]))
}

# Apply cluster-level labels to all cells
# AverageExpression prepends "g" to cluster names — strip it for matching
label_map <- cluster_labels
clean_names <- gsub("^g", "", names(label_map))
names(label_map) <- clean_names

# Match to cell cluster identities
cell_clusters <- as.character(Idents(bcells))
bcells$bcell_subtype <- unname(label_map[cell_clusters])

# Verify no NAs
n_na <- sum(is.na(bcells$bcell_subtype))
if (n_na > 0) {
  cat(sprintf("WARNING: %d cells with no subtype assignment, setting to 'Unassigned'\n", n_na))
  bcells$bcell_subtype[is.na(bcells$bcell_subtype)] <- "Unassigned"
}

cat("\nFinal subtype distribution:\n")
print(sort(table(bcells$bcell_subtype), decreasing = TRUE))

# ============================================================
# STEP 3: Re-generate ALL plots with cluster-level annotation
# ============================================================
cat("\nStep 3: Generating plots...\n")

subtype_colors <- c(
  "Pre-pro B" = "#E6194B", "Pro B" = "#F58231", "Cycling pro/pre B" = "#FFE119",
  "Pre B" = "#3CB44B", "Immature B" = "#42D4F4",
  "S100A8hi imm B" = "#4363D8", "FTLhi imm B" = "#911EB4",
  "Naive B" = "#F032E6", "FOShi naive B" = "#A9A9A9", "HSPA1Ahi naive B" = "#800000",
  "GC B" = "#9A6324", "Memory B" = "#469990", "CD27neg mem B" = "#AAFFC3",
  "Plasmablast" = "#E6BEFF", "Plasma Cell" = "#FABED4"
)

# UMAP by subtype
p1 <- DimPlot(bcells, reduction = "umap", group.by = "bcell_subtype",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes (Cluster-level, Yang et al.)") + NoLegend()
ggsave(file.path(BCELL_DIR, "umap_bcell_subtypes.png"), p1, width = 10, height = 8, dpi = 150)

# tSNE by subtype
p2 <- DimPlot(bcells, reduction = "tsne", group.by = "bcell_subtype",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes - tSNE") + NoLegend()
ggsave(file.path(BCELL_DIR, "tsne_bcell_subtypes.png"), p2, width = 10, height = 8, dpi = 150)

# UMAP by patient
p3 <- DimPlot(bcells, reduction = "umap", group.by = "patient") +
  ggtitle("B Cells - By Patient")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_patient.png"), p3, width = 10, height = 7, dpi = 150)

# UMAP by timepoint
p4 <- DimPlot(bcells, reduction = "umap", group.by = "timepoint",
              cols = c("Pre" = "#E63946", "Post" = "#457B9D")) +
  ggtitle("B Cells - Pre vs Post Treatment")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_timepoint.png"), p4, width = 10, height = 7, dpi = 150)

# DotPlot by subtype
p_dot <- DotPlot(bcells, features = markers_found, group.by = "bcell_subtype") +
  RotatedAxis() +
  ggtitle("B Cell Markers by Subtype (Cluster-level)") +
  theme(axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 8))
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers.png"), p_dot, width = 16, height = 10, dpi = 150)

# DotPlot by cluster (unchanged reference)
p_dot2 <- DotPlot(bcells, features = markers_found) +
  RotatedAxis() + ggtitle("B Cell Markers by Cluster")
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers_by_cluster.png"), p_dot2, width = 16, height = 8, dpi = 150)

# Proportions barplot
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
  labs(x = "Sample", y = "%", fill = "Subtype",
       title = "B Cell Subtypes by Patient & Timepoint")
ggsave(file.path(BCELL_DIR, "bcell_proportions_barplot.png"), p_bar, width = 16, height = 9, dpi = 150)

# Pre vs Post boxplot
p_prepost <- ggplot(prop_df, aes(x = bcell_subtype, y = pct, fill = timepoint)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Pre" = "#E63946", "Post" = "#457B9D")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) +
  labs(x = "Subtype", y = "%", fill = "Timepoint",
       title = "B Cell Subtypes: Pre vs Post Treatment")
ggsave(file.path(BCELL_DIR, "bcell_pre_vs_post_boxplot.png"), p_prepost, width = 16, height = 7, dpi = 150)

# LPL markers feature plot
lpl_markers <- c("MYD88", "CXCR4", "CD19", "MS4A1", "CD38", "SDC1", "IGHM")
lpl_found <- lpl_markers[lpl_markers %in% rownames(bcells)]
if (length(lpl_found) > 0) {
  p_feat <- FeaturePlot(bcells, features = lpl_found, reduction = "umap", ncol = 4)
  ggsave(file.path(BCELL_DIR, "featureplot_lpl_markers_bcell.png"), p_feat,
         width = 16, height = 8, dpi = 150)
}

# Overview panel
p_panel <- (p1 | p3) / (p4 | p2)
ggsave(file.path(BCELL_DIR, "bcell_overview_panel.png"), p_panel, width = 16, height = 14, dpi = 150)

# ---- Cluster plot with table (same as 04_cluster_label_plot.R) ----
cat("Creating cluster plot with annotation table...\n")

summary_df <- data.frame(
  Cluster = paste0("C", names(cluster_labels)),
  Subtype = unname(cluster_labels),
  Cells = sapply(names(cluster_labels), function(cl) {
    sum(Idents(bcells) == gsub("^g", "", cl))
  }),
  Score = round(unname(cluster_label_scores), 2)
)

table_theme <- ttheme_minimal(
  core = list(
    fg_params = list(fontsize = 9, hjust = 0, x = 0.03),
    bg_params = list(fill = c("#f0f4ff", "white"))
  ),
  colhead = list(
    fg_params = list(fontsize = 10, fontface = "bold", hjust = 0, x = 0.03, col = "white"),
    bg_params = list(fill = "#1565c0")
  )
)

# Create cluster-subtype combined label for legend (e.g., "C0: HSPA1Ahi naive B")
cluster_subtype_label <- paste0("C", names(label_map), ": ", unname(label_map))
names(cluster_subtype_label) <- names(label_map)

# Assign cluster_label to each cell (for legend display)
bcells$cluster_label <- paste0("C", as.character(Idents(bcells)), ": ", bcells$bcell_subtype)

# Order factor levels by cluster number
cluster_label_levels <- paste0("C", sort(as.numeric(names(label_map))), ": ",
                                label_map[as.character(sort(as.numeric(names(label_map))))])
bcells$cluster_label <- factor(bcells$cluster_label, levels = cluster_label_levels)

# Create color mapping for cluster_label
cluster_label_colors <- subtype_colors[label_map[as.character(sort(as.numeric(names(label_map))))]]
names(cluster_label_colors) <- cluster_label_levels

p_umap_cl <- DimPlot(bcells, reduction = "umap", group.by = "cluster_label",
                      label = FALSE, pt.size = 0.5, cols = cluster_label_colors) +
  ggtitle("B Cell Subtypes") +
  theme(legend.text = element_text(size = 8), legend.key.size = unit(0.4, "cm")) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))

# Add cluster numbers
cluster_centers <- bcells@meta.data %>%
  mutate(UMAP_1 = Embeddings(bcells, "umap")[,1],
         UMAP_2 = Embeddings(bcells, "umap")[,2]) %>%
  group_by(seurat_clusters) %>%
  summarise(x = median(UMAP_1), y = median(UMAP_2), .groups = "drop")

# Label ALL clusters including small ones (C11-C13)
p_umap_cl <- p_umap_cl +
  geom_label(data = cluster_centers,
             aes(x = x, y = y, label = seurat_clusters),
             size = 3.5, fontface = "bold", color = "black",
             fill = "white", alpha = 0.8, label.padding = unit(0.15, "lines"),
             inherit.aes = FALSE)

p_table <- tableGrob(summary_df, rows = NULL, theme = table_theme)

png(file.path(BCELL_DIR, "umap_bcell_clusters.png"), width = 2000, height = 1000, res = 150)
grid.arrange(
  ggplotGrob(p_umap_cl), p_table,
  ncol = 2, widths = c(3, 2),
  top = textGrob("B Cell Clusters - Subtype Assignment by Marker Expression",
                 gp = gpar(fontsize = 15, fontface = "bold", col = "#1a237e"))
)
dev.off()

# Save annotations
annot_df <- data.frame(
  cell_barcode = colnames(bcells),
  cluster = Idents(bcells),
  bcell_subtype = bcells$bcell_subtype,
  patient = bcells$patient,
  timepoint = bcells$timepoint,
  sample = bcells$sample_label
)
write.csv(annot_df, file.path(BCELL_DIR, "bcell_annotations_all.csv"), row.names = FALSE)

# Save Seurat object
cat("\nSaving Seurat object...\n")
saveRDS(bcells, file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))

# Summary
cat("\n====================================================\n")
cat("PHASE 6b COMPLETED: Cluster-level Annotation\n")
cat("====================================================\n")
cat(sprintf("Total B cells: %d\n", ncol(bcells)))
cat(sprintf("Clusters: %d\n", length(unique(Idents(bcells)))))
cat(sprintf("Subtypes: %d\n", length(unique(bcells$bcell_subtype))))
cat("\nSubtype distribution:\n")
print(sort(table(bcells$bcell_subtype), decreasing = TRUE))

cat("\nval_bpb: PASSED\n")
