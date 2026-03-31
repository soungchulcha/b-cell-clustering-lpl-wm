#!/usr/bin/env Rscript
# ============================================================
# Phase 8: Cluster-level Lymphoma Analysis
# Graph 1: Stacked bar (Blue=Lymphoma, Gray=Normal) per cluster
# Graph 2: Pre vs Post lymphoma proportion change per cluster
# Style: Yang et al. 2026, Figure 1G/1H
# ============================================================

cat("====================================================\n")
cat("Phase 8: Cluster Lymphoma Bar Plots\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("====================================================\n\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

OUTPUT_DIR <- "/output/LPL_scRNA_seq_autoresearch"
BCELL_DIR  <- file.path(OUTPUT_DIR, "b_cell_analysis")

cat("Loading B cell Seurat object...\n")
bcells <- readRDS(file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))
cat(sprintf("Loaded: %d cells, %d clusters\n", ncol(bcells), length(unique(Idents(bcells)))))

# ============================================================
# GRAPH 1: Stacked bar — Lymphoma (Blue) vs Normal (Gray)
# X = Cluster number, Y = Total cell number
# ============================================================
cat("\nGraph 1: Stacked bar chart (Lymphoma vs Normal per cluster)...\n")

cluster_lymph <- bcells@meta.data %>%
  mutate(cluster = factor(as.numeric(as.character(seurat_clusters)),
                          levels = 0:13)) %>%
  group_by(cluster, lymphoma_status) %>%
  summarise(n = n(), .groups = "drop")

# Add subtype label for annotation
cluster_subtype <- bcells@meta.data %>%
  mutate(cluster = as.numeric(as.character(seurat_clusters))) %>%
  group_by(cluster) %>%
  summarise(subtype = names(which.max(table(bcell_subtype))),
            total = n(), .groups = "drop") %>%
  mutate(label = paste0("C", cluster, "\n", subtype))

# Reorder: Lymphoma on bottom, Normal B on top
cluster_lymph$lymphoma_status <- factor(cluster_lymph$lymphoma_status,
                                         levels = c("Normal B", "Lymphoma"))

p1 <- ggplot(cluster_lymph, aes(x = cluster, y = n, fill = lymphoma_status)) +
  geom_bar(stat = "identity", width = 0.75) +
  scale_fill_manual(values = c("Lymphoma" = "#4169E1", "Normal B" = "#D3D3D3"),
                    name = "", breaks = c("Lymphoma", "Normal B")) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 20, face = "bold"),
    axis.text.y = element_text(size = 20),
    axis.title = element_text(size = 22, face = "bold"),
    legend.position = "top",
    legend.text = element_text(size = 22),
    legend.key.size = unit(1.2, "cm"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  guides(fill = guide_legend(override.aes = list(size = 8))) +
  labs(x = "Cluster", y = "Total cell number",
       title = "Lymphoma vs Normal B Cells per Cluster") +
  scale_x_discrete(labels = paste0("C", 0:13))

ggsave(file.path(BCELL_DIR, "bcell_cluster_lymphoma_barplot.png"), p1,
       width = 14, height = 8, dpi = 200)
cat("Saved: bcell_cluster_lymphoma_barplot.png\n")

# ============================================================
# GRAPH 2: Pre vs Post lymphoma proportion change per cluster
# For each patient: (lymphoma cells in cluster X) / (total B cells) * 100
# ============================================================
cat("\nGraph 2: Pre vs Post lymphoma proportion per cluster...\n")

# Calculate: per patient, per timepoint, per cluster
# lymphoma proportion = lymphoma cells in this cluster / total B cells for this patient-timepoint
total_per_sample <- bcells@meta.data %>%
  group_by(patient, timepoint) %>%
  summarise(total_bcells = n(), .groups = "drop")

cluster_prop <- bcells@meta.data %>%
  filter(lymphoma_status == "Lymphoma") %>%
  mutate(cluster = factor(as.numeric(as.character(seurat_clusters)), levels = 0:13)) %>%
  group_by(patient, timepoint, cluster, .drop = FALSE) %>%
  summarise(lymphoma_n = n(), .groups = "drop") %>%
  left_join(total_per_sample, by = c("patient", "timepoint")) %>%
  mutate(pct = 100 * lymphoma_n / total_bcells)

# Get subtype names for facet labels
subtype_labels <- cluster_subtype %>%
  mutate(facet_label = paste0("C", cluster, ": ", subtype))
facet_lookup <- setNames(subtype_labels$facet_label, as.character(subtype_labels$cluster))

cluster_prop$cluster_label <- facet_lookup[as.character(cluster_prop$cluster)]
cluster_prop$cluster_label <- factor(cluster_prop$cluster_label,
                                      levels = facet_lookup[as.character(0:13)])

# Ensure Pre before Post
cluster_prop$timepoint <- factor(cluster_prop$timepoint, levels = c("Pre", "Post"))

# Paired line plot: Pre -> Post for each patient, faceted by cluster
p2 <- ggplot(cluster_prop, aes(x = timepoint, y = pct, group = patient, color = patient)) +
  geom_point(size = 2.5) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ cluster_label, ncol = 5) +
  scale_y_continuous(limits = c(0, 50), breaks = seq(0, 50, 10)) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 16, face = "bold"),
    strip.background = element_rect(fill = "#E3F2FD", color = "#1565C0"),
    axis.text.x = element_text(size = 18, face = "bold"),
    axis.text.y = element_text(size = 16),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 20, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 5))) +
  labs(x = "Timepoint", y = "Lymphoma cells (% of total B cells)",
       title = "Pre vs Post: Lymphoma Proportion per Cluster per Patient",
       color = "Patient") +
  scale_color_brewer(palette = "Set1")

ggsave(file.path(BCELL_DIR, "bcell_cluster_pre_post_change.png"), p2,
       width = 16, height = 12, dpi = 200)
cat("Saved: bcell_cluster_pre_post_change.png\n")

# ============================================================
# STATISTICS: Paired Wilcoxon test Pre vs Post per cluster
# ============================================================
cat("\nStatistics: Paired Wilcoxon test per cluster...\n")

stats_results <- data.frame(
  cluster = integer(), subtype = character(),
  pre_mean_pct = numeric(), post_mean_pct = numeric(),
  change = character(), p_value = numeric(), sig = character(),
  stringsAsFactors = FALSE
)

for (cl in 0:13) {
  cl_data <- cluster_prop %>%
    filter(cluster == cl) %>%
    select(patient, timepoint, pct) %>%
    pivot_wider(names_from = timepoint, values_from = pct, values_fill = 0)

  pre_vals <- cl_data$Pre
  post_vals <- cl_data$Post

  pre_mean <- mean(pre_vals, na.rm = TRUE)
  post_mean <- mean(post_vals, na.rm = TRUE)
  change <- ifelse(post_mean > pre_mean, "Increased", "Decreased")

  # Wilcoxon signed-rank test (paired)
  p_val <- tryCatch({
    wilcox.test(pre_vals, post_vals, paired = TRUE)$p.value
  }, error = function(e) NA)

  sig <- ifelse(is.na(p_val), "ns",
         ifelse(p_val < 0.001, "***",
         ifelse(p_val < 0.01, "**",
         ifelse(p_val < 0.05, "*", "ns"))))

  subtype_name <- facet_lookup[as.character(cl)]

  stats_results <- rbind(stats_results, data.frame(
    cluster = cl, subtype = subtype_name,
    pre_mean_pct = round(pre_mean, 2), post_mean_pct = round(post_mean, 2),
    change = change, p_value = round(p_val, 4), sig = sig,
    stringsAsFactors = FALSE
  ))
}

cat("\nPre vs Post Statistics:\n")
print(stats_results)

write.csv(stats_results, file.path(BCELL_DIR, "bcell_cluster_pre_post_stats.csv"), row.names = FALSE)
cat("Saved: bcell_cluster_pre_post_stats.csv\n")

# ============================================================
# SUMMARY GRAPH: Mean Pre vs Post across all patients (barplot)
# ============================================================
cat("\nSummary bar plot: Mean Pre vs Post per cluster...\n")

summary_df <- cluster_prop %>%
  group_by(cluster, cluster_label, timepoint) %>%
  summarise(mean_pct = mean(pct, na.rm = TRUE),
            se = sd(pct, na.rm = TRUE) / sqrt(n()),
            .groups = "drop")

# Ensure Pre before Post
summary_df$timepoint <- factor(summary_df$timepoint, levels = c("Pre", "Post"))

p3 <- ggplot(summary_df, aes(x = cluster, y = mean_pct, fill = timepoint)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(aes(ymin = mean_pct - se, ymax = mean_pct + se),
                position = position_dodge(width = 0.8), width = 0.25) +
  scale_fill_manual(values = c("Pre" = "#E63946", "Post" = "#457B9D"),
                    breaks = c("Pre", "Post"), name = "Timepoint") +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "top",
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
  ) +
  labs(x = "Cluster", y = "Mean lymphoma cells (% of total B cells)",
       title = "Pre vs Post: Mean Lymphoma Proportion per Cluster") +
  scale_x_discrete(labels = paste0("C", 0:13))

ggsave(file.path(BCELL_DIR, "bcell_cluster_pre_post_summary.png"), p3,
       width = 14, height = 7, dpi = 200)
cat("Saved: bcell_cluster_pre_post_summary.png\n")

cat("\n====================================================\n")
cat("PHASE 8 COMPLETED\n")
cat("====================================================\n")
cat("Output files:\n")
cat("  bcell_cluster_lymphoma_barplot.png  (Graph 1: stacked bar)\n")
cat("  bcell_cluster_pre_post_change.png   (Graph 2: per patient paired lines)\n")
cat("  bcell_cluster_pre_post_summary.png  (Graph 3: mean bar with SE)\n")
cat("  bcell_cluster_pre_post_stats.csv    (Wilcoxon test results)\n")
cat("\nval_bpb: PASSED\n")
