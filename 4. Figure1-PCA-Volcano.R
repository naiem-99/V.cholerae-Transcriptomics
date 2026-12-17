# 8. Figure 1A: PCA with PERMANOVA ---------------------------------------------

pca_out <- prcomp(t(v$E), center = TRUE, scale. = FALSE)
var_pct <- round(100 * summary(pca_out)$importance[2, ], 1)

pca_df <- data.frame(PC1       = pca_out$x[, 1],
                     PC2       = pca_out$x[, 2],
                     Sample    = Paired_Sample$Sample,
                     Condition = factor(Paired_Sample$Sample_type, levels = c("Vomit", "Stool")),
                     Patient   = Paired_Sample$Patient)

set.seed(123)
perm <- how(blocks = Paired_Sample$Patient, nperm = 999)
permanova_result <- adonis2(t(v$E) ~ Sample_type, data = Paired_Sample,
                            permutations = perm, method = "euclidean")
print(permanova_result)

perm_R2 <- round(permanova_result$R2[1], 3)
perm_p  <- round(permanova_result$`Pr(>F)`[1], 3)

fig_pca_base <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  stat_ellipse(aes(group = Condition, fill = Condition), geom = "polygon", type = "norm",
               level = 0.95, alpha = 0.20, colour = NA, show.legend = FALSE) +
  stat_ellipse(aes(group = Condition), geom = "path", type = "norm",
               level = 0.95, linewidth = 0.3, colour = "black", show.legend = FALSE) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "black") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "black") +
  geom_point(aes(fill = Condition), shape = 21, colour = "black", stroke = 0.3, size = 2.8) +
  geom_text_repel(aes(label = Sample), family = FONT, size = pt_to_mm(FS_LABEL),
                  colour = "black", box.padding = 0.3, point.padding = 0.2,
                  segment.size = 0.25, segment.colour = "grey40",
                  max.overlaps = Inf, seed = 42, show.legend = FALSE) +
  scale_fill_manual(values = c("Stool" = COL_STOOL, "Vomit" = COL_VOMIT), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 2.8, alpha = 1))) +
  labs(x = paste0("PC1 (", var_pct[1], "% variance)"),
       y = paste0("PC2 (", var_pct[2], "% variance)")) +
  theme_ms() +
  theme(panel.grid.major = element_blank())

fig_pca <- fig_pca_base +
  annotate("text", x = Inf, y = Inf, hjust = 1.08, vjust = 1.5,
           label = sprintf('italic(R)^2*" = %.3f"', perm_R2), parse = TRUE,
           family = FONT, size = pt_to_mm(FS_LABEL), colour = "black") +
  annotate("text", x = Inf, y = Inf, hjust = 1.08, vjust = 3.2,
           label = sprintf('italic(p)*" = %.3f"', perm_p), parse = TRUE,
           family = FONT, size = pt_to_mm(FS_LABEL), colour = "black")

save_figure(fig_pca_base, file.path(RES_DIR, "Fig1_PCA.png"),       width = 3.3, height = 3.9)
save_figure(fig_pca,      file.path(RES_DIR, "Fig1_PCA_p_val.png"), width = 3.3, height = 3.9)

print(fig_pca_base)
print(fig_pca)


# 9. Figure 1B: volcano plot ---------------------------------------------------

label_vomit <- DE_results %>%
  filter(Expression == "Increased in Vomit") %>%
  arrange(adj.P.Val, P.Value) %>%
  head(1) %>%
  mutate(neg_log10_fdr = -log10(adj.P.Val))

label_stool <- DE_results %>%
  filter(Expression == "Increased in Stool") %>%
  arrange(adj.P.Val, P.Value) %>%
  head(10 - nrow(label_vomit)) %>%
  mutate(neg_log10_fdr = -log10(adj.P.Val))

stack_labels <- function(d, side, x_text, y_first, y_step) {
  d <- d[order(d$logFC, decreasing = (side == "right")), , drop = FALSE]
  d$lab_x <- x_text
  d$lab_y <- y_first + (seq_len(nrow(d)) - 1) * y_step
  d$lab_h <- ifelse(side == "left", 1, 0)
  d$seg_x <- x_text + ifelse(side == "left", 0.08, -0.08)
  d$seg_y <- d$lab_y
  d
}

y_first   <- max(label_stool$neg_log10_fdr) + 0.16
y_step    <- 0.115
stool_mid <- median(label_stool$logFC)

volcano_labels <- bind_rows(
  stack_labels(filter(label_stool, logFC <= stool_mid), "left",
               x_text = min(label_stool$logFC) - 0.45, y_first = y_first, y_step = y_step),
  stack_labels(filter(label_stool, logFC > stool_mid), "right",
               x_text = max(label_stool$logFC) + 0.45, y_first = y_first, y_step = y_step),
  label_vomit %>%
    mutate(lab_x = logFC, lab_y = neg_log10_fdr + 0.24, lab_h = 0.5,
           seg_x = logFC, seg_y = neg_log10_fdr + 0.19))

volcano_df <- DE_results %>%
  mutate(Expression = factor(as.character(Expression), levels = EXPRESSION_LEVELS)) %>%
  arrange(Expression != "NS")

fig_volcano <- ggplot(volcano_df, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_hline(yintercept = -log10(FDR_CUTOFF), linewidth = 0.3, linetype = "dashed") +
  geom_segment(data = volcano_labels,
               aes(x = logFC, y = neg_log10_fdr, xend = seg_x, yend = seg_y),
               linewidth = 0.25, colour = "grey35") +
  geom_point(aes(fill = Expression, alpha = Expression),
             shape = 21, colour = "black", stroke = 0.25, size = 1.9) +
  geom_text(data = volcano_labels,
            aes(x = lab_x, y = lab_y, label = `Gene Symbol`, hjust = lab_h),
            family = FONT, fontface = "italic", size = pt_to_mm(FS_LABEL), colour = "black") +
  scale_fill_manual(values = EXPRESSION_COLS, breaks = EXPRESSION_LEVELS, name = NULL) +
  scale_alpha_manual(values = c("Increased in Vomit" = 1, "NS" = 0.5, "Increased in Stool" = 1),
                     guide = "none") +
  guides(fill = guide_legend(override.aes = list(shape = 21, alpha = 1, size = 2.4,
                                                 colour = "black"))) +
  scale_x_continuous(breaks = seq(-6, 6, 2), limits = c(-6, 7.6)) +
  scale_y_continuous(breaks = seq(0, 2.5, 0.5),
                     limits = c(0, max(volcano_labels$lab_y) + 0.1),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = expression(log[2] * " Fold Change"),
       y = expression("\u2212" * log[10] * " adj. " * italic(P))) +
  theme_ms()

save_figure(fig_volcano, file.path(RES_DIR, "Fig2_Volcano.png"), width = 4.2, height = 3.9)

print(fig_volcano)


# 10. Figure 1: panels A and B -------------------------------------------------

fig1 <- (fig_pca + fig_volcano) +
  plot_layout(widths = c(1, 1.35)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag          = element_text(family = FONT, face = "bold", size = FS_TAG),
        plot.tag.position = c(0, 1))

save_submission_figure(fig1, "Figure_1", width = FIG_W, height = 3.9)

print(fig1)
