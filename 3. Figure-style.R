# 7. Figure style and export ---------------------------------------------------

FONT <- "Arial"
if (!"Arial" %in% names(pdfFonts()))
  pdfFonts(Arial = Type1Font("Arial", pdfFonts()$Helvetica$metrics))

FIG_DPI  <- 600
FIG_W    <- 6.875
FS_TITLE <- 10
FS_TEXT  <- 9
FS_LABEL <- 8
FS_TAG   <- 12

pt_to_mm <- function(pt) pt / .pt

COL_STOOL <- "#FF1493"
COL_VOMIT <- "#26b3ff"
COL_NS    <- "#BDBDBD"

EXPRESSION_LEVELS <- c("Increased in Vomit", "NS", "Increased in Stool")
EXPRESSION_COLS   <- c("Increased in Vomit" = COL_VOMIT,
                       "NS"                 = COL_NS,
                       "Increased in Stool" = COL_STOOL)

theme_ms <- function() {
  theme_bw(base_size = FS_TEXT, base_family = FONT) +
    theme(text               = element_text(family = FONT, colour = "black"),
          axis.title         = element_text(size = FS_TITLE, colour = "black"),
          axis.text          = element_text(size = FS_TEXT, colour = "black"),
          axis.ticks         = element_line(colour = "black", linewidth = 0.3),
          legend.title       = element_text(size = FS_TEXT, colour = "black"),
          legend.text        = element_text(size = FS_TEXT, colour = "black"),
          legend.position    = "bottom",
          legend.key.size    = unit(0.35, "cm"),
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0.15, "cm"),
          strip.text         = element_text(size = FS_TEXT, colour = "black"),
          panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          panel.grid.major   = element_line(colour = "grey92", linewidth = 0.3),
          panel.grid.minor   = element_blank(),
          plot.tag           = element_text(size = FS_TAG, face = "bold", colour = "black"),
          plot.margin        = margin(4, 6, 4, 4))
}

save_figure <- function(fig, file, width, height) {
  ext <- tools::file_ext(file)
  if (ext == "png") agg_png(file, width = width, height = height, units = "in",
                            res = FIG_DPI, background = "white")
  if (ext == "tif") agg_tiff(file, width = width, height = height, units = "in",
                             res = FIG_DPI, background = "white", compression = "lzw")
  if (ext == "pdf") cairo_pdf(file, width = width, height = height, family = FONT, bg = "white")
  if (is.function(fig)) fig() else print(fig)
  invisible(dev.off())
}

save_submission_figure <- function(fig, name, width, height) {
  for (ext in c("pdf", "tif", "png"))
    save_figure(fig, file.path(SUB_DIR, paste0(name, ".", ext)), width, height)
}
