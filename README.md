# B Cell Clustering Analysis: LPL/WM scRNA-seq Pre vs Post DNA Vaccination

Single-cell RNA-seq analysis of B cells from lymphoplasmacytic lymphoma (LPL/WM) patients receiving personalized idiotype DNA vaccination.

## Overview

- **6,213 B cells** from **6 patients** (paired pre- and post-vaccination bone marrow)
- **14 clusters** resolved into **11 B cell subtypes** using scType (Yang et al. framework)
- **3,269 lymphoma cells** identified via patient-specific CDR3 matching from VDJ sequencing
- Vaccine response hierarchy: FOShi naive B > Immature B > Memory B >> Plasma Cell

## Key Findings

| Finding | Detail |
|---------|--------|
| Lymphoma identification | CDR3-based matching: 52.6% lymphoma, 47.4% normal B |
| Most vaccine-responsive | C3 (FOShi naive B): 86% cell reduction, 205 DEGs |
| Most resistant | C2 (Plasma Cell): 9 DEGs, C4 (Plasmablast): 7 DEGs |
| Mechanism | NF-kB suppression + IFN-gamma activation in responsive clusters |
| HLA Class II | Significant upregulation post-vaccination (p = 1.1e-4) |

## UMAP Visualizations

<p align="center">
<img src="figures/umap_bcell_clusters.png" width="45%">
<img src="figures/umap_bcell_subtypes.png" width="45%">
</p>

<p align="center">
<img src="figures/lymphoma_vs_normalB.png" width="45%">
<img src="figures/lymphoma_pct_by_subtype.png" width="45%">
</p>

## Methods

- **Integration:** Harmony batch correction across patients
- **Clustering:** Louvain community detection (resolution 0.8)
- **Annotation:** scType (Ianevski et al., Nat Commun 2022) with Yang et al. 18-subtype framework
- **Lymphoma ID:** CDR3 sequence matching from paired 5' VDJ BCR sequencing
- **DEG:** Seurat v5 FindMarkers (Wilcoxon rank-sum test)
- **Pathway:** fgsea (Hallmark, KEGG, Reactome) + clusterProfiler GO enrichment
- **Compute:** Modal cloud (R 4.3.2, Seurat v5)

## Repository Structure

```
├── scripts/           # R analysis scripts
│   ├── 03_bcell_reclustering.R
│   ├── 05_cluster_level_annotation.R
│   ├── 06_lymphoma_vs_normalB.R
│   ├── 07_sctype_annotation.R
│   └── 08_cluster_lymphoma_plots.R
├── tables/            # Output CSV tables
│   ├── bcell_annotations_all.csv
│   ├── bcell_cluster_pre_post_stats.csv
│   ├── lymphoma_by_subtype_summary.csv
│   └── ...
├── figures/           # Key visualization PNGs
└── README.md
```

## Full Report

[View the full interactive HTML report on the portfolio](https://soungchulcha.github.io/portfolio/posts/b-cell-clustering-scrna-analysis.html)

## Related Projects

- [Fusion Landscape Remodeling in LPL/WM](https://github.com/soungchulcha/fusion-landscape-lpl-wm)

## Author

**Soungchul Cha, PhD** — Staff Scientist, City of Hope
Cancer vaccine immunology | scRNA-seq | Translational research

## License

This project is for academic and research purposes.
