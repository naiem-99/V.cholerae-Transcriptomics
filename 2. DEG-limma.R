# 5. Normalisation and filtering -----------------------------------------------

dge       <- DGEList(counts = Merged_Data_paired_count[, -1])
dge$genes <- data.frame(GENEID = Merged_Data_paired_count$GENEID)
dge       <- calcNormFactors(dge, method = "TMM")

d <- dge[rowMaxs(cpm(dge)) >= 1, ]
dim(d)

removed_genes <- as.data.frame(dge) %>% anti_join(as.data.frame(d$genes), by = "GENEID")
write.csv(removed_genes, file.path(RES_DIR, "checkkk_gene.csv"), row.names = FALSE)


# 6. Differential expression (limma-voom, ~Patient + group) --------------------

group   <- factor(Paired_Sample$Sample_type, levels = c("Stool", "Vomit"))
Patient <- Paired_Sample$Patient

design           <- model.matrix(~Patient + group)
rownames(design) <- Paired_Sample$Sample

v    <- voom(d, design)
fit  <- lmFit(v, design)
cont <- makeContrasts(Stool_vs_Vomit = -groupVomit, levels = colnames(design))
fit2 <- eBayes(contrasts.fit(fit, cont))

FDR_CUTOFF <- 0.054
LFC_CUTOFF <- 0.5

DE_results <- topTable(fit2, coef = "Stool_vs_Vomit", adjust = "BH", sort.by = "logFC", n = Inf) %>%
  mutate(Expression = case_when(
           logFC >=  LFC_CUTOFF & adj.P.Val < FDR_CUTOFF ~ "Increased in Stool",
           logFC <= -LFC_CUTOFF & adj.P.Val < FDR_CUTOFF ~ "Increased in Vomit",
           TRUE ~ "NS"),
         Expression2 = case_when(
           logFC >=  0.5 & P.Value < 0.05 ~ "Up-regulated in Stool",
           logFC <= -0.5 & P.Value < 0.05 ~ "Up-regulated in Vomit",
           TRUE ~ "Stable")) %>%
  left_join(gene_symbols, by = "GENEID") %>%
  mutate(Expression = factor(Expression,
                             levels = c("Increased in Stool", "NS", "Increased in Vomit")))

Table_S2 <- read_csv(file.path(RAW_DIR, "TableS2_gene_annotation.csv"),
                     col_types = cols(.default = col_character())) %>%
  dplyr::select(GENEID = `Locus Tag`, `Gene Symbol`, `N16961 reference genome annotation`,
                `NCBI Protein Search`, `Gene References`, `Pathogenicity Island`,
                `Results from microarray analysis in LaRocque et al. 2005`)

DE_results <- DE_results %>%
  inner_join(Table_S2, by = "GENEID") %>%
  mutate(Heatmap_Gene_Name = paste0(`Gene Symbol`, " , ", `NCBI Protein Search`))

write.csv(DE_results, file.path(RES_DIR, "Stool_vs_Vomit_paired_DEgs.csv"),
          row.names = FALSE, fileEncoding = CSV_ENC)

table(DE_results$Expression)
