# 12. Figure 3: genomic position of DEGs ---------------------------------------

gtf_genes <- import(file.path(RAW_DIR, "GCA_013085075.1_ASM1308507v1_genomic.gtf"))
gtf_genes <- gtf_genes[gtf_genes$type == "gene"]

gene_coords <- data.frame(Chr      = as.character(seqnames(gtf_genes)),
                          Start    = start(gtf_genes),
                          Stop     = end(gtf_genes),
                          Width    = width(gtf_genes),
                          Strand   = as.character(strand(gtf_genes)),
                          Mid_gene = (start(gtf_genes) + end(gtf_genes)) / 2,
                          as.data.frame(mcols(gtf_genes))) %>%
  dplyr::rename(Geneid = gene_id)

gene_coords_full <- Merged_Data2 %>%
  dplyr::select(Geneid, GENEID) %>%
  inner_join(gene_coords, by = "Geneid")

res_genome <- DE_results %>%
  left_join(gene_coords_full, by = "GENEID") %>%
  filter(!is.na(Mid_gene)) %>%
  mutate(Expression = factor(as.character(Expression), levels = EXPRESSION_LEVELS))

write.csv(res_genome, file.path(RES_DIR, "res_genome.csv"), row.names = FALSE, fileEncoding = CSV_ENC)
res_genome <- read.csv(file.path(RES_DIR, "res_genome.csv"), check.names = FALSE, fileEncoding = CSV_ENC)

label_genome <- res_genome %>%
  filter(Expression %in% c("Increased in Stool", "Increased in Vomit")) %>%
  group_by(`Gene Symbol`) %>%
  mutate(Label = if (n() > 1) paste0(`Gene Symbol`, " (", GENEID, ")") else `Gene Symbol`) %>%
  ungroup()

boundary_genes <- c("VC_0817", "VC_0818", "VC_0846", "VC_0847",
                    "VC_1758", "VC_1759", "VC_1808", "VC_1809",
                    "VC_0175", "VC_0176", "VC_0184", "VC_0185",
                    "VC_0490", "VC_0491", "VC_0515", "VC_0516")

res_genome_island <- res_genome %>%
  filter(GENEID %in% boundary_genes) %>%
  dplyr::select(GENEID, Chr, Start, Stop, `Pathogenicity Island`) %>%
  arrange(GENEID)

write.csv(res_genome_island, file.path(RES_DIR, "res_genome_island.csv"), row.names = FALSE)

islands <- data.frame(
  Chr            = "CP047295.1",
  Island         = factor(c("VPI-I", "VPI-II", "VSP-I", "VSP-II")),
  Locus_tags     = c("VC0817-VC0846", "VC1758-VC1809", "VC0175-VC0185", "VC0490-VC0516"),
  Size_kb        = c(41.3, 57.3, 16.0, 27.0),
  Insertion      = c("tmRNA(ssrA)", "tRNA-serine", "VC0174/VC0186", "tRNA-methionine"),
  Boundary_start = c("VC_0846", "VC_1809", "VC_0184", "VC_0516"),
  Boundary_end   = c("VC_0817", "VC_1758", "VC_0175", "VC_0490"),
  xmin           = c(2219669, 1129597, 2948154, 2580596),
  xmax           = c(2257361, 1186335, 2960979, 2607114)) %>%
  mutate(x = (xmin + xmax) / 2)

write.csv(islands, file.path(RES_DIR, "islands.csv"), row.names = FALSE)

PANEL_W_IN   <- 6.15
LABEL_GAP_IN <- 0.145
LABEL_ANGLE  <- 60
RAIL_Y       <- 6.4
Y_MAX        <- 11.3
X_EXPAND     <- c(0.01, 0.02)

chr_view <- function(chr) {
  xr <- range(res_genome$Mid_gene[res_genome$Chr == chr])
  c(xr[1] - X_EXPAND[1] * diff(xr), xr[2] + X_EXPAND[2] * diff(xr))
}
bp_per_inch <- function(chr) diff(chr_view(chr)) / PANEL_W_IN

spread_along_axis <- function(x, gap, lo, hi) {
  n <- length(x)
  if (n == 0) return(numeric(0))
  blocks <- as.list(seq_len(n))
  centre <- function(b) {
    half <- (length(b) - 1) * gap / 2
    min(max(mean(x[b]), lo + half), hi - half)
  }
  repeat {
    merged <- FALSE
    i <- 1
    while (i < length(blocks)) {
      b1 <- blocks[[i]]
      b2 <- blocks[[i + 1]]
      right1 <- centre(b1) + (length(b1) - 1) * gap / 2
      left2  <- centre(b2) - (length(b2) - 1) * gap / 2
      if (left2 - right1 < gap) {
        blocks[[i]] <- c(b1, b2)
        blocks[[i + 1]] <- NULL
        merged <- TRUE
      } else {
        i <- i + 1
      }
    }
    if (!merged) break
  }
  pos <- numeric(n)
  for (b in blocks) pos[b] <- centre(b) + (seq_along(b) - (length(b) + 1) / 2) * gap
  pos
}

lines_cross <- function(x1, y1, x2, y2, x3, y3, x4, y4) {
  side <- function(ax, ay, bx, by, cx, cy) (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
  side(x1, y1, x2, y2, x3, y3) * side(x1, y1, x2, y2, x4, y4) < 0 &&
    side(x3, y3, x4, y4, x1, y1) * side(x3, y3, x4, y4, x2, y2) < 0
}

rail_layout <- function(d, x_lo, x_hi, gap, rail_y) {
  d     <- d[order(d$Mid_gene), , drop = FALSE]
  slots <- spread_along_axis(d$Mid_gene, gap, x_lo, x_hi)
  n     <- nrow(d)
  use   <- seq_len(n)
  if (n > 1) repeat {
    swapped <- FALSE
    for (i in 1:(n - 1)) for (j in (i + 1):n) {
      if (lines_cross(d$Mid_gene[i], d$logFC[i], slots[use[i]], rail_y,
                      d$Mid_gene[j], d$logFC[j], slots[use[j]], rail_y)) {
        use[c(i, j)] <- use[c(j, i)]
        swapped <- TRUE
      }
    }
    if (!swapped) break
  }
  d$rail_x <- slots[use]
  d
}

label_rail <- label_genome %>%
  filter(logFC > 0) %>%
  group_split(Chr) %>%
  lapply(function(d) {
    chr <- d$Chr[1]
    rail_layout(d,
                x_lo   = chr_view(chr)[1] + 0.05 * bp_per_inch(chr),
                x_hi   = chr_view(chr)[2] - 0.25 * bp_per_inch(chr),
                gap    = LABEL_GAP_IN * bp_per_inch(chr),
                rail_y = RAIL_Y)
  }) %>%
  bind_rows()

label_side <- label_genome %>%
  filter(logFC < 0) %>%
  mutate(seg_xend = Mid_gene + 0.30 * sapply(Chr, bp_per_inch),
         lab_x    = Mid_gene + 0.34 * sapply(Chr, bp_per_inch))

CHR_LABELS <- c("CP047295.1" = "Chromosome I", "CP047296.1" = "Chromosome II")

ISLAND_COLS <- c("VPI-I" = "#fbb4d4", "VPI-II" = "#e7298a",
                 "VSP-I" = "#b3cde3", "VSP-II" = "#1874cd")

fig_genome <- ggplot(res_genome, aes(x = Mid_gene, y = logFC, colour = Expression)) +
  geom_rect(data = islands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Island),
            inherit.aes = FALSE, alpha = 0.30, colour = NA) +
  geom_vline(data = islands, aes(xintercept = xmin), inherit.aes = FALSE,
             linewidth = 0.25, colour = "grey40", alpha = 0.65) +
  geom_vline(data = islands, aes(xintercept = xmax), inherit.aes = FALSE,
             linewidth = 0.25, colour = "grey40", alpha = 0.65) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey50") +
  geom_point(size = 0.7, alpha = 0.6) +
  geom_segment(data = label_rail, aes(x = Mid_gene, y = logFC, xend = rail_x, yend = RAIL_Y),
               inherit.aes = FALSE, linewidth = 0.25, colour = "grey35") +
  geom_text(data = label_rail, aes(x = rail_x, y = RAIL_Y + 0.18, label = Label),
            inherit.aes = FALSE, family = FONT, fontface = "italic", size = pt_to_mm(FS_LABEL),
            colour = "black", angle = LABEL_ANGLE, hjust = 0, vjust = 0.5) +
  geom_segment(data = label_side, aes(x = Mid_gene, y = logFC, xend = seg_xend, yend = logFC),
               inherit.aes = FALSE, linewidth = 0.25, colour = "grey35") +
  geom_text(data = label_side, aes(x = lab_x, y = logFC, label = Label),
            inherit.aes = FALSE, family = FONT, fontface = "italic", size = pt_to_mm(FS_LABEL),
            colour = "black", hjust = 0, vjust = 0.5) +
  geom_point(data = label_genome, aes(fill = Expression), shape = 21, colour = "black",
             size = 2, stroke = 0.3, show.legend = FALSE) +
  scale_colour_manual(name = "Expression", limits = EXPRESSION_LEVELS,
                      breaks = EXPRESSION_LEVELS, values = EXPRESSION_COLS,
                      guide = guide_legend(order = 1,
                                           override.aes = list(size = 2, alpha = 1, shape = 16))) +
  scale_fill_manual(name   = "Pathogenicity Island",
                    values = c(ISLAND_COLS,
                               "Increased in Stool" = COL_STOOL,
                               "Increased in Vomit" = COL_VOMIT),
                    breaks = names(ISLAND_COLS),
                    guide  = guide_legend(order = 2,
                                          override.aes = list(alpha = 0.5, colour = NA,
                                                              size = 3.5, shape = 22))) +
  scale_x_continuous(breaks = function(x) if (max(x, na.rm = TRUE) < 1.5e6) seq(0, 1e6, 0.2e6)
                                          else seq(0, 3e6, 0.5e6),
                     labels = function(x) paste0(x / 1e6, " Mb"),
                     expand = expansion(mult = X_EXPAND)) +
  scale_y_continuous(breaks = seq(-5, 5, 2.5), limits = c(-5, Y_MAX),
                     expand = expansion(mult = c(0.02, 0.01))) +
  facet_wrap(~ Chr, scales = "free_x", ncol = 1, labeller = as_labeller(CHR_LABELS)) +
  labs(x = "Genomic position", y = expression(log[2] * " Fold Change")) +
  theme_ms() +
  theme(panel.spacing    = unit(0.5, "lines"),
        strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.5),
        legend.box       = "vertical",
        legend.box.just  = "center",
        legend.spacing.y = unit(0.05, "cm"))

save_figure(fig_genome, file.path(RES_DIR, "Fig5_GenomicPosition.png"), width = FIG_W, height = 7)
save_submission_figure(fig_genome, "Figure_3", width = FIG_W, height = 7)

print(fig_genome)
