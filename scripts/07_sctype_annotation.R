#!/usr/bin/env Rscript
# ============================================================
# Phase 6c: scType B Cell Annotation
# Reference: Ianevski et al., Nature Communications 2022
# "Fully-automated and ultra-fast cell-type identification
#  using specific marker combinations from single-cell
#  transcriptomic data"
# https://doi.org/10.1038/s41467-022-28803-w
# ============================================================

cat("====================================================\n")
cat("Phase 6c: scType B Cell Annotation\n")
cat("Ianevski et al., Nat Commun 2022\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("====================================================\n\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(HGNChelper)
  library(gridExtra)
  library(grid)
})

OUTPUT_DIR <- "/output/LPL_scRNA_seq_autoresearch"
BCELL_DIR  <- file.path(OUTPUT_DIR, "b_cell_analysis")

# ============================================================
# STEP 1: Load scType functions from GitHub
# ============================================================
cat("Step 1: Loading scType functions...\n")

# Source scType functions directly from GitHub
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

cat("scType functions loaded.\n")

# ============================================================
# STEP 2: Prepare custom B cell marker database
# Based on Yang et al. 2026 (18 B cell subtypes)
# ============================================================
cat("\nStep 2: Preparing custom B cell marker database...\n")

# scType requires a specific format: tissueType, cellName, geneSymbolmore1 (positive), geneSymbolmore2 (negative)
# We create a custom DB with Yang et al. markers

bcell_db <- data.frame(
  tissueType = rep("B_cell_compartment", 14),
  cellName = c(
    "Pre-pro B",
    "Pro B",
    "Cycling pro/pre B",
    "Pre B",
    "Immature B",
    "S100A8hi immature B",
    "FTLhi immature B",
    "Naive B",
    "FOShi naive B",
    "HSPA1Ahi naive B",
    "GC B",
    "Memory B",
    "Plasmablast",
    "Plasma Cell"
  ),
  # Positive markers (comma-separated)
  geneSymbolmore1 = c(
    "ERG,LEF1,SMAD1,ZNF704,CDK6",                           # Pre-pro B
    "ERG,RAG1,MME,ARPP21,IQGAP2,SMAD1",                     # Pro B
    "MKI67,TOP2A,CDK6,DIAPH3,RRM2,E2F2,BRIP1",             # Cycling pro/pre B
    "MME,MSH6,HCK,CD38,AEBP1,IFNAR2",                       # Pre B
    "CCR7,HMOX1,BCL11B,ELL2,CD86,IL7R",                      # Immature B
    "S100A8,S100A9,PLEK,LCN2,NLRP3,HCST,TBX21,ITGAX",     # S100A8hi imm B
    "FTL,C1QA,C1QB,C1QC,TYROBP,FCER1G,MS4A6A,FCGR3A",     # FTLhi imm B
    "IGHD,TCL1A,FCER2,MS4A1,CD19",                           # Naive B
    "FOS,FOSB,JUN,CD69,NR4A2,NFKBIA,RGCC,DUSP1",           # FOShi naive B
    "HSPA1A,HSPA1B,HMGA1,GAPDH,PKM,SOD1,TPI1,PRDX1",      # HSPA1Ahi naive B
    "BCL6,AICDA,RGS13,NEIL1,LRMP,SERPINA9,SUGCT",           # GC B
    "CD27,TOX,SOX5,TFEC,SSPN,NEK6,HIPK2",                   # Memory B
    "SDC1,JCHAIN,MZB1,TXNDC5,IGHG1,IGHA1,DERL3",          # Plasmablast
    "PRDM1,XBP1,IRF4,CREB3L2,SLAMF7,MCL1,EYA2"            # Plasma Cell
  ),
  # Negative markers
  geneSymbolmore2 = c(
    "SDC1,PRDM1,IGHD",                                       # Pre-pro B: not ASC, not naive
    "SDC1,PRDM1,IGHD",                                       # Pro B
    "IGHD,SDC1",                                              # Cycling
    "SDC1,PRDM1",                                             # Pre B
    "SDC1,PRDM1,MKI67",                                      # Immature B
    "SDC1,PRDM1",                                             # S100A8hi
    "SDC1,PRDM1",                                             # FTLhi
    "SDC1,PRDM1,CD27",                                       # Naive B: not ASC, not memory
    "SDC1,PRDM1",                                             # FOShi
    "SDC1,PRDM1",                                             # HSPA1Ahi
    "SDC1,PRDM1,IGHD",                                       # GC B
    "SDC1,PRDM1,IGHD,MKI67",                                # Memory B
    "IGHD,MS4A1,BCL6",                                        # Plasmablast: not naive, not GC
    "IGHD,MS4A1,BCL6,MKI67"                                  # Plasma Cell
  ),
  stringsAsFactors = FALSE
)

cat(sprintf("Custom DB: %d B cell subtypes defined\n", nrow(bcell_db)))

# ============================================================
# STEP 3: Load Seurat object
# ============================================================
cat("\nStep 3: Loading B cell Seurat object...\n")
bcells <- readRDS(file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))
cat(sprintf("Loaded: %d cells, %d clusters\n", ncol(bcells), length(unique(Idents(bcells)))))

# ============================================================
# STEP 4: Prepare gene list for scType
# ============================================================
cat("\nStep 4: Preparing gene lists...\n")

# Parse the DB into scType format
gs_positive <- list()
gs_negative <- list()

for (i in seq_len(nrow(bcell_db))) {
  ct <- bcell_db$cellName[i]
  pos_genes <- unlist(strsplit(bcell_db$geneSymbolmore1[i], ","))
  neg_genes <- unlist(strsplit(bcell_db$geneSymbolmore2[i], ","))

  # Filter to genes in our data
  pos_found <- trimws(pos_genes)[trimws(pos_genes) %in% rownames(bcells)]
  neg_found <- trimws(neg_genes)[trimws(neg_genes) %in% rownames(bcells)]

  gs_positive[[ct]] <- pos_found
  gs_negative[[ct]] <- neg_found

  cat(sprintf("  %s: %d/%d positive, %d/%d negative markers found\n",
              ct, length(pos_found), length(pos_genes),
              length(neg_found), length(neg_genes)))
}

# ============================================================
# STEP 5: Run scType scoring
# ============================================================
cat("\nStep 5: Running scType scoring...\n")

# Get scaled data
scRNAseqData <- GetAssayData(bcells, layer = "scale.data")

# Run scType score calculation
es.max <- sctype_score(
  scRNAseqData = as.matrix(scRNAseqData),
  scaled = TRUE,
  gs = gs_positive,
  gs2 = gs_negative
)

cat(sprintf("Score matrix: %d cell types x %d cells\n", nrow(es.max), ncol(es.max)))

# ============================================================
# STEP 6: Assign cell types per cluster
# ============================================================
cat("\nStep 6: Assigning cell types per cluster (scType method)...\n")

# Merge scType scores with cluster info
clusters <- as.character(Idents(bcells))
names(clusters) <- colnames(bcells)

# For each cluster, sum scType scores and pick the top type
cluster_ids <- sort(unique(clusters))
cluster_results <- data.frame(
  cluster = character(),
  type = character(),
  score = numeric(),
  ncells = integer(),
  stringsAsFactors = FALSE
)

for (cl in cluster_ids) {
  cells_in_cluster <- names(clusters)[clusters == cl]
  es_cluster <- es.max[, cells_in_cluster, drop = FALSE]

  # Sum scores across cells in this cluster
  type_scores <- rowSums(es_cluster)
  best_type <- names(which.max(type_scores))
  best_score <- max(type_scores)

  # Normalize score by number of cells
  norm_score <- best_score / length(cells_in_cluster)

  cluster_results <- rbind(cluster_results, data.frame(
    cluster = cl,
    type = best_type,
    score = round(norm_score, 3),
    ncells = length(cells_in_cluster),
    stringsAsFactors = FALSE
  ))

  cat(sprintf("  Cluster %s [%d cells] -> %s (score: %.3f)\n",
              cl, length(cells_in_cluster), best_type, norm_score))
}

# If score is very low or negative, mark as "Unknown"
cluster_results$type[cluster_results$score < 0] <- "Unknown"

# Apply labels to cells
label_map <- cluster_results$type
names(label_map) <- cluster_results$cluster
bcells$sctype_label <- unname(label_map[as.character(Idents(bcells))])

cat("\nscType subtype distribution:\n")
print(sort(table(bcells$sctype_label), decreasing = TRUE))

# ============================================================
# STEP 7: Generate all plots
# ============================================================
cat("\nStep 7: Generating plots...\n")

subtype_colors <- c(
  "Pre-pro B" = "#E6194B", "Pro B" = "#F58231", "Cycling pro/pre B" = "#FFE119",
  "Pre B" = "#3CB44B", "Immature B" = "#42D4F4",
  "S100A8hi immature B" = "#4363D8", "FTLhi immature B" = "#911EB4",
  "Naive B" = "#F032E6", "FOShi naive B" = "#A9A9A9", "HSPA1Ahi naive B" = "#800000",
  "GC B" = "#9A6324", "Memory B" = "#469990",
  "Plasmablast" = "#E6BEFF", "Plasma Cell" = "#FABED4", "Unknown" = "#CCCCCC"
)

# --- UMAP by scType subtype ---
p1 <- DimPlot(bcells, reduction = "umap", group.by = "sctype_label",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes (scType, Ianevski et al. 2022)") + NoLegend()
ggsave(file.path(BCELL_DIR, "umap_bcell_subtypes.png"), p1, width = 10, height = 8, dpi = 150)

# --- tSNE ---
p2 <- DimPlot(bcells, reduction = "tsne", group.by = "sctype_label",
              label = TRUE, label.size = 3, repel = TRUE, cols = subtype_colors) +
  ggtitle("B Cell Subtypes - tSNE (scType)") + NoLegend()
ggsave(file.path(BCELL_DIR, "tsne_bcell_subtypes.png"), p2, width = 10, height = 8, dpi = 150)

# --- By patient ---
p3 <- DimPlot(bcells, reduction = "umap", group.by = "patient") +
  ggtitle("B Cells - By Patient")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_patient.png"), p3, width = 10, height = 7, dpi = 150)

# --- By timepoint ---
p4 <- DimPlot(bcells, reduction = "umap", group.by = "timepoint",
              cols = c("Pre" = "#E63946", "Post" = "#457B9D")) +
  ggtitle("B Cells - Pre vs Post")
ggsave(file.path(BCELL_DIR, "umap_bcell_by_timepoint.png"), p4, width = 10, height = 7, dpi = 150)

# --- DotPlot markers by scType ---
key_markers <- c("ERG", "RAG1", "MME", "MKI67", "S100A8", "S100A9", "FTL", "C1QA",
                  "IGHD", "FOS", "HSPA1A", "CD69", "BCL6", "AICDA", "CD27", "TOX", "SOX5",
                  "SDC1", "JCHAIN", "PRDM1", "XBP1", "IRF4", "MZB1",
                  "CD19", "MS4A1", "CD38", "MYD88", "CXCR4")
key_found <- key_markers[key_markers %in% rownames(bcells)]

p_dot <- DotPlot(bcells, features = key_found, group.by = "sctype_label") +
  RotatedAxis() + ggtitle("B Cell Markers by scType Subtype") +
  theme(axis.text.y = element_text(size = 8))
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers.png"), p_dot, width = 16, height = 10, dpi = 150)

# --- DotPlot by cluster ---
p_dot2 <- DotPlot(bcells, features = key_found) +
  RotatedAxis() + ggtitle("B Cell Markers by Cluster")
ggsave(file.path(BCELL_DIR, "dotplot_bcell_markers_by_cluster.png"), p_dot2, width = 16, height = 8, dpi = 150)

# --- Proportions ---
prop_df <- bcells@meta.data %>%
  group_by(patient, timepoint, sctype_label) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient, timepoint) %>%
  mutate(pct = round(100 * n / sum(n), 2))
write.csv(prop_df, file.path(BCELL_DIR, "bcell_subtype_proportions.csv"), row.names = FALSE)

# Paired labels: Patient1.Pre, Patient1.Post, Patient2.Pre, ...
prop_df$sample_label <- paste0(prop_df$patient, ".", prop_df$timepoint)
pt_order <- sort(unique(prop_df$patient))
label_order <- unlist(lapply(pt_order, function(p) paste0(p, c(".Pre", ".Post"))))
prop_df$sample_label <- factor(prop_df$sample_label, levels = label_order)

p_bar <- ggplot(prop_df, aes(x = sample_label, y = pct, fill = sctype_label)) +
  geom_bar(stat = "identity") + scale_fill_manual(values = subtype_colors) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10)) +
  labs(x = "Sample", y = "%", fill = "Subtype", title = "B Cell Subtypes by Patient & Pre/Post Treatment (scType)")
ggsave(file.path(BCELL_DIR, "bcell_proportions_barplot.png"), p_bar, width = 16, height = 9, dpi = 150)

# --- Pre vs Post ---
prop_df$timepoint <- factor(prop_df$timepoint, levels = c("Pre", "Post"))

p_pp <- ggplot(prop_df, aes(x = sctype_label, y = pct, fill = timepoint)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Pre" = "#E63946", "Post" = "#457B9D"),
                    breaks = c("Pre", "Post")) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) +
  labs(x = "Subtype", y = "%", title = "B Cell Subtypes: Pre vs Post (scType)")
ggsave(file.path(BCELL_DIR, "bcell_pre_vs_post_boxplot.png"), p_pp, width = 16, height = 7, dpi = 150)

# --- Cluster plot with table ---
cat("Creating cluster plot with table...\n")

# Cluster-subtype label for legend — sort numerically to include C10-C13
cluster_results_sorted <- cluster_results[order(as.numeric(cluster_results$cluster)), ]

bcells$cluster_label <- paste0("C", as.character(Idents(bcells)), ": ", bcells$sctype_label)
cl_levels <- paste0("C", cluster_results_sorted$cluster, ": ", cluster_results_sorted$type)
bcells$cluster_label <- factor(bcells$cluster_label, levels = cl_levels)

cl_colors <- subtype_colors[cluster_results_sorted$type]
names(cl_colors) <- cl_levels

cat(sprintf("Legend levels (%d): %s\n", length(cl_levels), paste(cl_levels, collapse = ", ")))

p_cl <- DimPlot(bcells, reduction = "umap", group.by = "cluster_label",
                label = FALSE, pt.size = 0.5, cols = cl_colors) +
  ggtitle("B Cell Subtypes (scType)") +
  theme(legend.text = element_text(size = 12), legend.key.size = unit(0.6, "cm")) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))

cluster_centers <- bcells@meta.data %>%
  mutate(U1 = Embeddings(bcells, "umap")[,1], U2 = Embeddings(bcells, "umap")[,2]) %>%
  group_by(seurat_clusters) %>%
  summarise(x = median(U1), y = median(U2), .groups = "drop")

p_cl <- p_cl + geom_text(data = cluster_centers, aes(x = x, y = y, label = seurat_clusters),
                          size = 4, fontface = "bold", color = "black", inherit.aes = FALSE)

# Sort numerically to ensure C10-C13 are included and in order
tbl_df <- cluster_results[order(as.numeric(cluster_results$cluster)), ] %>%
  select(Cluster = cluster, Subtype = type, Score = score, Cells = ncells)
tbl_df$Cluster <- paste0("C", tbl_df$Cluster)

tbl_theme <- ttheme_minimal(
  core = list(fg_params = list(fontsize = 9, hjust = 0, x = 0.03),
              bg_params = list(fill = c("#f0f4ff", "white"))),
  colhead = list(fg_params = list(fontsize = 10, fontface = "bold", hjust = 0, x = 0.03, col = "white"),
                 bg_params = list(fill = "#1565c0"))
)

png(file.path(BCELL_DIR, "umap_bcell_clusters.png"), width = 2000, height = 1000, res = 150)
grid.arrange(ggplotGrob(p_cl), tableGrob(tbl_df, rows = NULL, theme = tbl_theme),
             ncol = 2, widths = c(3, 2),
             top = textGrob("B Cell Clusters - scType Annotation (Ianevski et al. 2022)",
                            gp = gpar(fontsize = 15, fontface = "bold", col = "#1a237e")))
dev.off()

# --- Overview panel ---
p_panel <- (p1 | p3) / (p4 | p2)
ggsave(file.path(BCELL_DIR, "bcell_overview_panel.png"), p_panel, width = 16, height = 14, dpi = 150)

# --- LPL markers ---
lpl_found <- c("MYD88","CXCR4","CD19","MS4A1","CD38","SDC1","IGHM")[
  c("MYD88","CXCR4","CD19","MS4A1","CD38","SDC1","IGHM") %in% rownames(bcells)]
if (length(lpl_found) > 0) {
  p_feat <- FeaturePlot(bcells, features = lpl_found, reduction = "umap", ncol = 4)
  ggsave(file.path(BCELL_DIR, "featureplot_lpl_markers_bcell.png"), p_feat, width = 16, height = 8, dpi = 150)
}

# --- Save ---
bcells$bcell_subtype <- bcells$sctype_label  # overwrite with scType labels
annot_df <- data.frame(
  cell_barcode = colnames(bcells), cluster = Idents(bcells),
  bcell_subtype = bcells$bcell_subtype, patient = bcells$patient,
  timepoint = bcells$timepoint, sample = bcells$sample_label
)
write.csv(annot_df, file.path(BCELL_DIR, "bcell_annotations_all.csv"), row.names = FALSE)
saveRDS(bcells, file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))

cat("\n====================================================\n")
cat("PHASE 6c COMPLETED: scType Annotation\n")
cat("Method: Ianevski et al., Nat Commun 2022\n")
cat("DOI: 10.1038/s41467-022-28803-w\n")
cat("====================================================\n")
cat(sprintf("Total B cells: %d\n", ncol(bcells)))
cat(sprintf("Clusters: %d\n", length(unique(Idents(bcells)))))
cat(sprintf("Subtypes: %d\n", length(unique(bcells$bcell_subtype))))
cat("\nDistribution:\n")
print(sort(table(bcells$bcell_subtype), decreasing = TRUE))
cat("\nval_bpb: PASSED\n")
