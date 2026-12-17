# 13. Figure 4: KEGG GSEA ------------------------------------------------------

geneList_gsea <- DE_results %>%
  arrange(desc(logFC)) %>%
  dplyr::select(GENEID, logFC) %>%
  deframe()

rds_path <- file.path(RES_DIR, "gseKEGG_result.rds")

if (file.exists(rds_path)) {
  gseKEGG_res <- readRDS(rds_path)
} else {
  options(timeout = 1000)
  gseKEGG_res <- gseKEGG(geneList = geneList_gsea, organism = "vch", keyType = "kegg",
                         minGSSize = 10, pvalueCutoff = 1, verbose = FALSE)
  saveRDS(gseKEGG_res, rds_path)
}

GSEA_table <- as.data.frame(gseKEGG_res@result) %>%
  mutate(Group = if_else(NES > 0, "Stool", "Vomit"))

write.csv(GSEA_table, file.path(RES_DIR, "GSEA_result.csv"), row.names = FALSE)

gsea_plot_df <- GSEA_table %>%
  mutate(Pathway = gsub(" - .*$", "", Description),
         logP    = -log10(pvalue)) %>%
  filter(pvalue < 0.05) %>%
  arrange(NES)

write.csv(gsea_plot_df, file.path(RES_DIR, "gsea_plot_df.csv"), row.names = FALSE)

PATHWAY_LABELS <- c("Two-component system"            = "Two-component system for environmental sensing",
                    "Phosphotransferase system (PTS)" = "Phosphotransferase system",
                    "Carbon fixation by Calvin cycle" = "Carbon fixation",
                    "Ribosome"                        = "Ribosome-associated protein synthesis")

gsea_raw <- read.csv(file.path(RES_DIR, "GSEA_result.csv"), check.names = FALSE)

gsea_cleaned <- data.frame(pathway   = trimws(sub(" - Vibrio cholerae.*$", "", gsea_raw$Description)),
                           NES       = gsea_raw$NES,
                           qvalue    = gsea_raw$qvalue,
                           coregenes = lengths(strsplit(gsea_raw$core_enrichment, "/")),
                           setSize   = gsea_raw$setSize,
                           pvalue    = gsea_raw$pvalue,
                           p.adjust  = gsea_raw$p.adjust,
                           group     = gsea_raw$Group) %>%
  mutate(pathway = ifelse(pathway %in% names(PATHWAY_LABELS), PATHWAY_LABELS[pathway], pathway))

write.table(gsea_cleaned, file.path(RES_DIR, "GSEA_cleaned.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

gsea_fig4 <- read.delim(file.path(RES_DIR, "GSEA_cleaned.tsv"), quote = "", check.names = FALSE) %>%
  filter(qvalue < 0.05) %>%
  mutate(neg_log10_q = -log10(qvalue)) %>%
  arrange(NES) %>%
  mutate(pathway = factor(pathway, levels = pathway))

table(gsea_fig4$group)

GSEA_BASE <- 16

fig_gsea <- ggplot(gsea_fig4, aes(NES, pathway, size = coregenes, colour = neg_log10_q)) +
  geom_point() +
  scale_size_continuous(name = "Core genes", range = c(2, 10)) +
  scale_colour_gradientn(name = expression(-log[10](italic(q) * "-value")),
                         colours = c("#e3ebf7", "#8fb0dc", "#3a64a8", "#0a1f5c")) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  labs(x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_minimal(base_size = GSEA_BASE, base_family = FONT) +
  theme(panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4),
        panel.grid.minor   = element_blank(),
        axis.text.y        = element_text(size = GSEA_BASE * 0.75),
        axis.text.x        = element_text(size = GSEA_BASE * 0.8125),
        axis.title.x       = element_text(size = GSEA_BASE * 0.9375),
        plot.margin        = margin(t = 30, r = 10, b = 10, l = 10)) +
  coord_cartesian(clip = "off") +
  annotate("text", x = min(gsea_fig4$NES) / 2, y = nrow(gsea_fig4) + 1.5, label = "Vomit",
           fontface = "bold", family = FONT, size = GSEA_BASE * 0.375) +
  annotate("text", x = max(gsea_fig4$NES) / 2, y = nrow(gsea_fig4) + 1.5, label = "Stool",
           fontface = "bold", family = FONT, size = GSEA_BASE * 0.375) +
  guides(size = guide_legend(order = 1), colour = guide_colourbar(order = 2))

FIG4_W <- max(nchar(as.character(gsea_fig4$pathway))) * 0.085 + 6.3
FIG4_H <- 0.3 * nrow(gsea_fig4) + 2.2

save_figure(fig_gsea, file.path(RES_DIR, "Fig4_GSEA.png"), width = FIG4_W, height = FIG4_H)
save_submission_figure(fig_gsea, "Figure_4", width = FIG4_W, height = FIG4_H)

print(fig_gsea)
