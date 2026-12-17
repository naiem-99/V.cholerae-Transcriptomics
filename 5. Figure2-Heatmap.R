# 11. Figure 2: heatmap of the top 20 DEGs -------------------------------------

hm_genes <- DE_results %>% arrange(adj.P.Val) %>% head(20)

write.csv(hm_genes, file.path(RES_DIR, "hm_genes_20_overall.csv"),
          row.names = FALSE, fileEncoding = CSV_ENC)

hm_data <- Merged_Data2 %>%
  dplyr::select(GENEID, all_of(samples), `N16961 annotation`) %>%
  distinct(GENEID, .keep_all = TRUE) %>%
  filter(GENEID %in% hm_genes$GENEID) %>%
  left_join(hm_genes %>% dplyr::select(GENEID, Expression, Symbol, Heatmap_Gene_Name,
                                       `Gene Symbol`, `NCBI Protein Search`), by = "GENEID") %>%
  left_join(gene_symbols %>% dplyr::select(GENEID, Description), by = "GENEID")

expr_raw <- hm_data %>%
  column_to_rownames("GENEID") %>%
  dplyr::select(V01, V02, V03, V04, V05, S01, S02, S03, S04, S05) %>%
  as.matrix()

expr_scaled <- t(scale(t(log2(expr_raw + 1))))
zmax        <- max(abs(expr_scaled), na.rm = TRUE)

col_fun <- colorRamp2(c(-zmax, -zmax / 2, 0, zmax / 2, zmax),
                      c("#053061", "#2c7bb6", "#ffffff", "#ff8080", "#ff0000"))

col_group <- factor(ifelse(grepl("^V", colnames(expr_scaled)), "Vomit", "Stool"),
                    levels = c("Vomit", "Stool"))

hm_row_labels <- gt_render(sprintf("*%s*, %s", hm_data$`Gene Symbol`,
                                   trimws(hm_data$`NCBI Protein Search`, whitespace = "[\\h\\v]")))

ht <- Heatmap(
  expr_scaled,
  name                  = "expr",
  col                   = col_fun,
  column_split          = col_group,
  column_title_gp       = gpar(fontsize = FS_TITLE, fontface = "bold", fontfamily = FONT),
  column_gap            = unit(0, "mm"),
  cluster_column_slices = FALSE,
  row_split             = hm_data$Expression,
  row_title             = NULL,
  cluster_rows          = TRUE,
  cluster_columns       = FALSE,
  show_row_dend         = FALSE,
  show_column_dend      = FALSE,
  row_labels            = hm_row_labels,
  row_names_side        = "right",
  row_names_gp          = gpar(fontsize = FS_LABEL, fontfamily = FONT),
  row_names_max_width   = max_text_width(hm_row_labels,
                                         gp = gpar(fontsize = FS_LABEL, fontfamily = FONT)),
  column_names_rot      = 0,
  column_names_centered = TRUE,
  column_names_gp       = gpar(fontsize = FS_TEXT, fontfamily = FONT),
  border                = TRUE,
  rect_gp               = gpar(col = "white", lwd = 0.6),
  width                 = unit(7.4 * ncol(expr_scaled), "mm"),
  height                = unit(5.4 * nrow(expr_scaled), "mm"),
  heatmap_legend_param  = list(
    title          = gt_render("Gene expression<br>(scaled log<sub>2</sub>[count + 1])"),
    title_gp       = gpar(fontsize = FS_TEXT, fontfamily = FONT),
    labels_gp      = gpar(fontsize = FS_TEXT, fontfamily = FONT),
    at             = c(-zmax, 0, zmax),
    labels         = c("Low", "Mid", "High"),
    direction      = "horizontal",
    legend_width   = unit(4, "cm"),
    title_position = "topcenter"))

draw_heatmap <- function() {
  draw(ht, heatmap_legend_side = "bottom", padding = unit(c(2, 2, 2, 2), "mm"))
  divider <- function() grid.lines(x = unit(c(1, 1), "npc"), y = unit(c(0, 1), "npc"),
                                   gp = gpar(col = "black", lwd = 1.5))
  for (rs in seq_along(unique(hm_data$Expression)))
    decorate_heatmap_body("expr", divider(), row_slice = rs, column_slice = 1)
  decorate_column_title("expr", divider(), slice = 1)
}

save_figure(draw_heatmap, file.path(RES_DIR, "Fig3_Heatmap.png"), width = FIG_W, height = 5.55)
save_submission_figure(draw_heatmap, "Figure_2", width = FIG_W, height = 5.55)

draw_heatmap()
