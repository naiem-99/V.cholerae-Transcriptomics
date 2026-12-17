# 14. Figure S1: virulence gene expression -------------------------------------

vir_labels <- c("VC_1457" = "ctxA", "VC_1456" = "ctxB", "VC_0828" = "tcpA", "VC_0838" = "toxT")

patient_cols <- c("P01" = "#2ca02c", "P02" = "#1f77b4", "P03" = "#ff7f0e",
                  "P04" = "#9467bd", "P05" = "#17becf")

vir_df <- Merged_Data2 %>%
  dplyr::select(GENEID, all_of(samples), GeneName_Merged) %>%
  filter(GENEID %in% names(vir_labels)) %>%
  mutate(across(S01:V05, ~ log2(. + 1))) %>%
  tidyr::pivot_longer(cols = -c(GENEID, GeneName_Merged), names_to = "Sample", values_to = "log2count") %>%
  left_join(Paired_Sample, by = "Sample") %>%
  mutate(Gene      = factor(vir_labels[GENEID], levels = vir_labels),
         Condition = factor(Sample_type, levels = c("Vomit", "Stool")))

vir_stats <- vir_df %>%
  group_by(Gene) %>%
  summarise(p_value    = wilcox.test(log2count[Condition == "Vomit"],
                                     log2count[Condition == "Stool"],
                                     paired = TRUE, exact = FALSE)$p.value,
            mean_Vomit = mean(log2count[Condition == "Vomit"]),
            mean_Stool = mean(log2count[Condition == "Stool"]),
            .groups    = "drop") %>%
  mutate(p_label = case_when(p_value < 0.001 ~ "***",
                             p_value < 0.01  ~ "**",
                             p_value < 0.05  ~ "*",
                             TRUE            ~ paste0("p = ", round(p_value, 2))),
         p_plot  = if_else(p_value < 0.05,
                           paste0('"', p_label, '"'),
                           sprintf('italic(p)*" = %.2f"', p_value)))

print(vir_stats)

fig_virulence_base <- ggplot(vir_df, aes(x = Condition, y = log2count, colour = Patient, group = Patient)) +
  geom_line(colour = "black", linewidth = 0.35, alpha = 0.7) +
  geom_point(aes(shape = Condition), size = 2.6, alpha = 0.95) +
  scale_shape_manual(values = c("Vomit" = 17, "Stool" = 16), guide = "none") +
  scale_colour_manual(values = patient_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.14))) +
  facet_wrap(~ Gene, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = expression("Expression (" * log[2] * "[count + 1])")) +
  theme_ms() +
  theme(panel.grid.major = element_blank(),
        strip.text       = element_text(size = FS_TITLE, face = "italic"),
        strip.background = element_blank(),
        legend.position  = "none")

fig_virulence <- fig_virulence_base +
  geom_text(data = vir_stats, aes(x = 1.5, y = Inf, label = p_plot), parse = TRUE,
            inherit.aes = FALSE, family = FONT, size = pt_to_mm(FS_TEXT),
            vjust = 1.6, colour = "black")

save_figure(fig_virulence_base, file.path(RES_DIR, "FigS1_Virulence_Genes01.png"), width = FIG_W, height = 3.1)
save_figure(fig_virulence,      file.path(RES_DIR, "FigS1_Virulence_Genes.png"),   width = FIG_W, height = 3.1)
save_submission_figure(fig_virulence, "Figure_S1", width = FIG_W, height = 3.1)

print(fig_virulence_base)
print(fig_virulence)

list.files(SUB_DIR)
