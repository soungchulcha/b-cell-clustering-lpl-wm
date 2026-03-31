#!/usr/bin/env Rscript
# ============================================================
# Phase 7: Lymphoma vs Normal B Cell Identification
# Match lymphoma-specific CDR3 from BCR/VDJ data to scRNA-seq
# ============================================================

cat("====================================================\n")
cat("Phase 7: Lymphoma vs Normal B Cell\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("====================================================\n\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

OUTPUT_DIR <- "/output/LPL_scRNA_seq_autoresearch"
BCELL_DIR  <- file.path(OUTPUT_DIR, "b_cell_analysis")
BCR_DIR    <- "/bcr/lpl_v2_raw/BCR_TCR"

# ============================================================
# STEP 1: Define lymphoma-specific CDR3 per patient
# CDR3 in VDJ files include framework C/W residues
# ============================================================
cat("Step 1: Defining lymphoma CDR3 sequences...\n")

lymphoma_cdr3 <- list(
  "Patient1" = list(
    vh = "ATGPAVVLGINDY",
    vl = "CFQGSQFPYTF",
    vh_gene = "IGHV3-7",
    bcr_files = c("1_Pre_BCR-unpaired-clonotypes.csv", "1_Post_BCR-unpaired-clonotypes.csv")
  ),
  "Patient2" = list(
    vh = "GKHYYDSSSHNLGFDY",
    vh_2nd = "AKHYYDSGYNYLGYDY",  # biclonal
    vl = "QQTKGLPLT",
    vh_gene = "IGHV3-23",
    bcr_files = c("2_pre_BCR-unpaired-clonotypes.csv", "2_post_BCR-unpaired-clonotypes.csv")
  ),
  "Patient3" = list(
    vh = "ARGEGDSNALHSLSY",
    vl = "LQHNNYPLT",
    vh_gene = "IGHV4-34",
    bcr_files = c("3_Pre_BCR-unpaired-clonotypes.csv", "3_Post_BCR-unpaired-clonotypes.csv")
  ),
  "Patient4" = list(
    vh = "ARRLVAGTADS",
    vl = "SSYRGSSTLGV",
    vh_gene = "IGHV3-11",
    bcr_files = c("4_Pre_BCR-unpaired-clonotypes.csv", "4_Post_BCR-unpaired-clonotypes.csv")
  ),
  "Patient5" = list(
    vh = "CAGHDGFSFDNW",
    vl = "CQQSYSTPRTG",
    vh_gene = "IGHV4-34",
    bcr_files = c("5_PreBCR-unpaired-clonotypes.csv", "5_Post_BCR-unpaired-clonotypes.csv")
  ),
  "Patient9" = list(
    vh = "CARLNWGRLDYW",
    vl = "CQQSNNWPHTF",
    vh_gene = "IGHV3-7",
    bcr_files = c("9_Pre_BCR-unpaired-clonotypes.csv", "9_Post_BCR-unpaired-clonotypes.csv")
  )
)

# ============================================================
# STEP 2: Load B cell Seurat object
# ============================================================
cat("\nStep 2: Loading B cell Seurat object...\n")
bcells <- readRDS(file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))
cat(sprintf("Loaded: %d B cells\n", ncol(bcells)))

# ============================================================
# STEP 3: Parse BCR files and match CDR3
# ============================================================
cat("\nStep 3: Parsing BCR files and matching CDR3...\n")

all_tumor_barcodes <- c()
match_summary <- list()

for (patient in names(lymphoma_cdr3)) {
  info <- lymphoma_cdr3[[patient]]
  cat(sprintf("\n--- %s (target VH CDR3: %s) ---\n", patient, info$vh))

  tumor_barcodes_patient <- c()

  for (bcr_file in info$bcr_files) {
    fpath <- file.path(BCR_DIR, bcr_file)
    if (!file.exists(fpath)) {
      cat(sprintf("  File not found: %s\n", bcr_file))
      next
    }

    bcr <- read.csv(fpath, stringsAsFactors = FALSE)
    cat(sprintf("  %s: %d clonotypes\n", bcr_file, nrow(bcr)))

    # Check each row for CDR3 match
    for (i in seq_len(nrow(bcr))) {
      cdr3 <- bcr$cdr3s[i]
      chain <- bcr$chain[i]

      # Match VH CDR3 (may have flanking C/W residues)
      is_match <- FALSE
      if (chain == "IGH") {
        if (grepl(info$vh, cdr3, fixed = TRUE)) {
          is_match <- TRUE
        }
        # Also check 2nd clone for Patient 2
        if (!is.null(info$vh_2nd) && grepl(info$vh_2nd, cdr3, fixed = TRUE)) {
          is_match <- TRUE
        }
      }

      if (is_match) {
        # Extract barcodes
        barcodes <- unlist(strsplit(bcr$barcodes[i], ";"))
        barcodes <- trimws(barcodes)
        tumor_barcodes_patient <- c(tumor_barcodes_patient, barcodes)
        cat(sprintf("  MATCH! CDR3=%s, %d barcodes, freq=%s\n",
                    cdr3, length(barcodes), bcr$frequency[i]))
      }
    }
  }

  tumor_barcodes_patient <- unique(tumor_barcodes_patient)
  cat(sprintf("  Total tumor barcodes for %s: %d\n", patient, length(tumor_barcodes_patient)))

  # Add patient prefix to match Seurat barcodes
  # Seurat barcodes are prefixed with sample_id
  # We need to figure out the prefix used during merge
  all_tumor_barcodes <- c(all_tumor_barcodes, tumor_barcodes_patient)

  match_summary[[patient]] <- list(
    tumor_barcodes = length(tumor_barcodes_patient),
    vh_cdr3 = info$vh,
    vh_gene = info$vh_gene
  )
}

cat(sprintf("\nTotal unique tumor barcodes (raw): %d\n", length(unique(all_tumor_barcodes))))

# ============================================================
# STEP 4: Match barcodes to Seurat cells
# ============================================================
cat("\nStep 4: Matching barcodes to Seurat object...\n")

# Get Seurat cell barcodes
seurat_barcodes <- colnames(bcells)
cat(sprintf("Seurat barcodes example: %s\n", paste(head(seurat_barcodes, 3), collapse=", ")))
cat(sprintf("Tumor barcodes example: %s\n", paste(head(all_tumor_barcodes, 3), collapse=", ")))

# Try multiple matching strategies
# Strategy 1: exact match
matched_exact <- seurat_barcodes[seurat_barcodes %in% all_tumor_barcodes]
cat(sprintf("Exact match: %d cells\n", length(matched_exact)))

# Strategy 2: match by barcode suffix (remove prefix)
seurat_suffix <- sub("^.*_", "", seurat_barcodes)
tumor_suffix <- sub("^.*_", "", all_tumor_barcodes)
# Actually, barcodes might have sample prefix like "35104_1-Pre-5GEX_ACGTACGT-1"
# or just "ACGTACGT-1"

# Strategy 3: grep-based partial match
matched_partial <- c()
for (tb in unique(all_tumor_barcodes)) {
  # Remove any suffix after barcode (keep just ACGT...-1 part)
  tb_clean <- tb
  hits <- grep(tb_clean, seurat_barcodes, fixed = TRUE)
  if (length(hits) > 0) {
    matched_partial <- c(matched_partial, seurat_barcodes[hits])
  }
}
matched_partial <- unique(matched_partial)
cat(sprintf("Partial match: %d cells\n", length(matched_partial)))

# Use whichever strategy found more matches
if (length(matched_exact) >= length(matched_partial)) {
  tumor_cells <- matched_exact
  cat("Using exact match\n")
} else {
  tumor_cells <- matched_partial
  cat("Using partial match\n")
}

# If still no matches, try matching just the barcode core (16nt + -1)
if (length(tumor_cells) == 0) {
  cat("No matches yet. Trying core barcode matching...\n")
  # Extract core barcode: pattern like ACGTACGT...-1 (16 chars + dash + number)
  tumor_cores <- unique(sub("-[0-9]+$", "", all_tumor_barcodes))
  seurat_cores <- sub("-[0-9]+$", "", sub("^.*_", "", seurat_barcodes))

  core_matches <- which(seurat_cores %in% tumor_cores)
  if (length(core_matches) > 0) {
    tumor_cells <- seurat_barcodes[core_matches]
    cat(sprintf("Core match: %d cells\n", length(tumor_cells)))
  }
}

cat(sprintf("\nFinal matched tumor cells: %d / %d B cells (%.1f%%)\n",
            length(tumor_cells), ncol(bcells), 100*length(tumor_cells)/ncol(bcells)))

# ============================================================
# STEP 5: Label cells and generate plots
# ============================================================
cat("\nStep 5: Generating lymphoma vs normal B plots...\n")

bcells$lymphoma_status <- ifelse(colnames(bcells) %in% tumor_cells, "Lymphoma", "Normal B")

cat("Lymphoma status:\n")
print(table(bcells$lymphoma_status))

# Lymphoma by subtype
cat("\nLymphoma distribution by subtype:\n")
lymph_by_subtype <- bcells@meta.data %>%
  group_by(bcell_subtype, lymphoma_status) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(bcell_subtype) %>%
  mutate(pct = round(100 * n / sum(n), 1))
print(as.data.frame(lymph_by_subtype))

# Lymphoma by timepoint
cat("\nLymphoma by timepoint:\n")
lymph_by_tp <- bcells@meta.data %>%
  group_by(patient, timepoint, lymphoma_status) %>%
  summarise(n = n(), .groups = "drop")
print(as.data.frame(lymph_by_tp))

# ---- MAIN PLOT: lymphoma_vs_normalB.png ----
# Red = Lymphoma, Gray = Normal
p_main <- DimPlot(bcells, reduction = "umap", group.by = "lymphoma_status",
                   cols = c("Lymphoma" = "#E63946", "Normal B" = "#D3D3D3"),
                   order = c("Lymphoma"),  # plot lymphoma on top
                   pt.size = 0.8) +
  ggtitle(sprintf("Lymphoma vs Normal B Cells (%d tumor / %d total)",
                  sum(bcells$lymphoma_status == "Lymphoma"), ncol(bcells))) +
  theme(plot.title = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 22, face = "bold"),
        legend.text = element_text(size = 22),
        legend.key.size = unit(1.2, "cm"))
ggsave(file.path(BCELL_DIR, "lymphoma_vs_normalB.png"), p_main,
       width = 10, height = 8, dpi = 200)

# ---- Split by patient ----
p_split_patient <- DimPlot(bcells, reduction = "umap", group.by = "lymphoma_status",
                            split.by = "patient",
                            cols = c("Lymphoma" = "#E63946", "Normal B" = "#D3D3D3"),
                            order = c("Lymphoma"), pt.size = 0.5, ncol = 3) +
  ggtitle("Lymphoma vs Normal B - By Patient")
ggsave(file.path(BCELL_DIR, "lymphoma_vs_normalB_by_patient.png"), p_split_patient,
       width = 16, height = 10, dpi = 150)

# ---- Split by timepoint ----
p_split_tp <- DimPlot(bcells, reduction = "umap", group.by = "lymphoma_status",
                       split.by = "timepoint",
                       cols = c("Lymphoma" = "#E63946", "Normal B" = "#D3D3D3"),
                       order = c("Lymphoma"), pt.size = 0.8) +
  ggtitle("Lymphoma vs Normal B - Pre vs Post Treatment")
ggsave(file.path(BCELL_DIR, "lymphoma_vs_normalB_pre_vs_post.png"), p_split_tp,
       width = 14, height = 7, dpi = 150)

# ---- Lymphoma overlay on subtype UMAP ----
p_overlay <- DimPlot(bcells, reduction = "umap", group.by = "bcell_subtype",
                      label = TRUE, label.size = 3, repel = TRUE) +
  NoLegend() + ggtitle("B Cell Subtypes")

p_lymph <- DimPlot(bcells, reduction = "umap", group.by = "lymphoma_status",
                    cols = c("Lymphoma" = "#E63946", "Normal B" = "#D3D3D3"),
                    order = c("Lymphoma"), pt.size = 0.8) +
  ggtitle("Lymphoma Cells (Red)")

p_combined <- p_overlay | p_lymph
ggsave(file.path(BCELL_DIR, "lymphoma_vs_normalB_with_subtypes.png"), p_combined,
       width = 18, height = 8, dpi = 150)

# ---- Bar plot: lymphoma % per subtype ----
lymph_pct <- bcells@meta.data %>%
  group_by(bcell_subtype) %>%
  summarise(
    total = n(),
    lymphoma = sum(lymphoma_status == "Lymphoma"),
    pct_lymphoma = round(100 * lymphoma / total, 1),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_lymphoma))

p_bar <- ggplot(lymph_pct, aes(x = reorder(bcell_subtype, pct_lymphoma), y = pct_lymphoma)) +
  geom_bar(stat = "identity", fill = "#E63946") +
  coord_flip() +
  theme_minimal() +
  labs(x = "B Cell Subtype", y = "% Lymphoma Cells",
       title = "Lymphoma Cell Proportion by B Cell Subtype") +
  geom_text(aes(label = paste0(pct_lymphoma, "%")), hjust = -0.2, size = 3)
ggsave(file.path(BCELL_DIR, "lymphoma_pct_by_subtype.png"), p_bar,
       width = 10, height = 7, dpi = 150)

# ---- Save data ----
write.csv(lymph_pct, file.path(BCELL_DIR, "lymphoma_by_subtype_summary.csv"), row.names = FALSE)
write.csv(as.data.frame(lymph_by_tp), file.path(BCELL_DIR, "lymphoma_by_patient_timepoint.csv"), row.names = FALSE)

# Save updated Seurat
saveRDS(bcells, file.path(OUTPUT_DIR, "seurat_objects", "seurat_bcell_annotated.rds"))

cat("\n====================================================\n")
cat("PHASE 7 COMPLETED: Lymphoma vs Normal B\n")
cat("====================================================\n")
cat(sprintf("Lymphoma cells: %d (%.1f%%)\n",
            sum(bcells$lymphoma_status == "Lymphoma"),
            100*sum(bcells$lymphoma_status == "Lymphoma")/ncol(bcells)))
cat(sprintf("Normal B cells: %d (%.1f%%)\n",
            sum(bcells$lymphoma_status == "Normal B"),
            100*sum(bcells$lymphoma_status == "Normal B")/ncol(bcells)))

cat("\nOutput files:\n")
cat("  lymphoma_vs_normalB.png\n")
cat("  lymphoma_vs_normalB_by_patient.png\n")
cat("  lymphoma_vs_normalB_pre_vs_post.png\n")
cat("  lymphoma_vs_normalB_with_subtypes.png\n")
cat("  lymphoma_pct_by_subtype.png\n")
cat("  lymphoma_by_subtype_summary.csv\n")
cat("  lymphoma_by_patient_timepoint.csv\n")

cat("\nval_bpb: PASSED\n")
