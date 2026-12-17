# Vibrio cholerae O1: stool vs vomit paired RNA-seq analysis
#
# Figure 1   (A) PCA, (B) volcano plot
# Figure 2   Heatmap of the top 20 DEGs
# Figure 3   Genome-wide distribution of DEGs
# Figure 4   KEGG GSEA bubble plot
# Figure S1  Virulence gene expression
#
# Submission figures are written to 1.Final_Paired_results/Submission_Figures/
# as .pdf, .tif (600 dpi) and .png (600 dpi).


# 1. Workspace and packages ----------------------------------------------------

rm(list = ls()); gc()


library(limma)
library(edgeR)
library(dplyr)
library(tibble)
library(stringr)
library(matrixStats)
library(readr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(scales)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(clusterProfiler)
library(enrichplot)
library(rtracklayer)
library(vegan)
library(ragg)

RAW_DIR <- "Raw_Files"
RES_DIR <- "1.Final_Paired_results"
SUB_DIR <- file.path(RES_DIR, "Submission_Figures")
CSV_ENC <- "windows-1252"

dir.create(RES_DIR, showWarnings = FALSE)
dir.create(SUB_DIR, showWarnings = FALSE)


# 2. Data loading --------------------------------------------------------------

name_map <- c("S21" = "S01", "S23" = "S02", "S24" = "S03", "S25" = "S04", "S26" = "S05",
              "S30" = "V01", "S33" = "V02", "S34" = "V03", "S35" = "V04", "S37" = "V05")

count_data_all <- read.csv(file.path(RAW_DIR, "ASVS.counts.genes.csv"), check.names = FALSE) %>%
  rename_with(~ ifelse(.x %in% names(name_map), name_map[.x], .x))

annotation_file <- read.csv(file.path(RAW_DIR, "VC_genes-Ng-file.csv"), check.names = FALSE) %>%
  distinct(`N16961 locus`, .keep_all = TRUE)

uniprot <- read.csv(file.path(RAW_DIR, "uniprotkb_proteome_UP000000584_2026_06_17.csv"),
                    check.names = FALSE) %>%
  mutate(GENEID    = str_extract(`Gene Names`, "VC_[A-Z0-9]+"),
         Gene_Name = na_if(trimws(gsub("VC_[A-Z0-9]+", "", `Gene Names`)), ""),
         GENEID    = coalesce(GENEID, "0"),
         Gene_Name = coalesce(Gene_Name, "0")) %>%
  dplyr::select(GENEID, Gene_Name)


# 3. Merge and annotate --------------------------------------------------------

Merged_Data2 <- count_data_all %>%
  inner_join(annotation_file, by = "Geneid") %>%
  mutate(GENEID = `N16961 locus`) %>%
  left_join(uniprot, by = "GENEID") %>%
  mutate(GeneName_Merged = ifelse(!is.na(`C6706 symbol`) & `C6706 symbol` != "0",
                                  `C6706 symbol`, Gene_Name))

write.csv(Merged_Data2, file.path(RES_DIR, "Merged_Data2.csv"), row.names = FALSE)

gene_symbols <- Merged_Data2 %>%
  distinct(GENEID, .keep_all = TRUE) %>%
  mutate(Symbol2     = ifelse(!is.na(GeneName_Merged) & !GeneName_Merged %in% c("0", ""),
                              GeneName_Merged, GENEID),
         Description = `N16961 annotation`,
         Symbol      = ifelse(Symbol2 == GENEID, GENEID, paste0(GENEID, " = ", Symbol2))) %>%
  dplyr::select(GENEID, Symbol2, Symbol, Description, `C6706 annotation`)


# 4. Paired count matrix and sample table --------------------------------------

samples <- c("S01", "S02", "S03", "S04", "S05", "V01", "V02", "V03", "V04", "V05")

Merged_Data_paired_count <- Merged_Data2 %>%
  dplyr::select(GENEID, all_of(samples)) %>%
  distinct(GENEID, .keep_all = TRUE)

write.csv(Merged_Data_paired_count, file.path(RES_DIR, "Merged_Data_paired_count.csv"), row.names = FALSE)

Paired_Sample <- data.frame(
  Sample      = samples,
  Sample_type = rep(c("Stool", "Vomit"), each = 5),
  Patient     = factor(rep(c("P01", "P02", "P03", "P04", "P05"), times = 2)))
