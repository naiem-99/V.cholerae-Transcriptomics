# V. cholerae Transcriptomics

Transcriptomic insights into niche-specific *Vibrio cholerae* O1 gene expression across stool and vomit environments.

Author: Md Naiem Hossain, Research Officer, icddr,b

## Workflow

Run the scripts in order, in one R session, from a project folder that contains `Raw_Files/`.

| Step | Script | Content | Output |
|------|--------|---------|--------|
| 1 | `1. Pre-processing.R` | Packages, data loading, annotation, paired count matrix, sample table | `Merged_Data2.csv`, `Merged_Data_paired_count.csv` |
| 2 | `2. DEG-limma.R` | TMM normalisation, CPM filter, limma-voom paired model (~Patient + group) | `Stool_vs_Vomit_paired_DEgs.csv` |
| 3 | `3. Figure-style.R` | Font, sizes, colours, theme and export functions | |
| 4 | `4. Figure1-PCA-Volcano.R` | PCA with PERMANOVA, volcano plot | Figure 1 |
| 5 | `5. Figure2-Heatmap.R` | Heatmap of the top 20 DEGs | Figure 2 |
| 6 | `6. Figure3-Genomic-plot.R` | Genomic position of DEGs with pathogenicity islands | Figure 3 |
| 7 | `7. Figure4-KEGG-GSEA.R` | KEGG GSEA and bubble plot | Figure 4, `GSEA_result.csv` |
| 8 | `8. FigureS1-Virulence-genes.R` | Virulence gene expression with paired Wilcoxon test | Figure S1 |

```
Raw counts + annotation
        |
Pre-processing  ->  Normalisation and filtering  ->  limma-voom DE
        |
        +-- Figure 1  PCA + volcano
        +-- Figure 2  Heatmap
        +-- Figure 3  Genomic position
        +-- Figure 4  KEGG GSEA
        +-- Figure S1 Virulence genes
```

## Input files (`Raw_Files/`)

- `ASVS.counts.genes.csv`
- `VC_genes-Ng-file.csv`
- `uniprotkb_proteome_UP000000584_2026_06_17.csv`
- `TableS2_gene_annotation.csv`
- `GCA_013085075.1_ASM1308507v1_genomic.gtf`

## Output

Results are written to `1.Final_Paired_results/`. Submission figures are written to `1.Final_Paired_results/Submission_Figures/` as `.pdf`, `.tif` (600 dpi) and `.png` (600 dpi).

The KEGG GSEA result is saved as `gseKEGG_result.rds` and reused on later runs. Delete it to recompute from KEGG.

## R packages

limma, edgeR, dplyr, tibble, stringr, matrixStats, readr, tidyr, ggplot2, ggrepel, patchwork, scales, ComplexHeatmap, circlize, gridtext, clusterProfiler, enrichplot, rtracklayer, vegan, ragg
