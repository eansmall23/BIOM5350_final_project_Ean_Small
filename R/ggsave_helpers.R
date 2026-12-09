# Shared helpers for the ggplot2 figures: font and PDF + PNG + SVG export.
#
# Works on macOS with or without XQuartz and on Linux:
#   PDF  cairo_pdf if R has cairo, else Quartz (macOS), else pdf()
#   PNG  ragg if installed, else cairo, else Quartz
#   SVG  svglite
# Font: env FIG_FONT (default Arial on macOS, "sans" elsewhere).

FIG_FONT <- Sys.getenv("FIG_FONT",
                       if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "sans")

.open_pdf <- function(file, width, height) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(file, width = width, height = height)
  } else if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = file, width = width, height = height)
  } else {
    grDevices::pdf(file, width = width, height = height)
  }
}

.open_png <- function(file, width, height, dpi) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = width, height = height, units = "in",
                  res = dpi, background = "white")
  } else if (capabilities("cairo")) {
    grDevices::png(file, width = width, height = height, units = "in",
                   res = dpi, type = "cairo", bg = "white")
  } else {
    grDevices::png(file, width = width, height = height, units = "in",
                   res = dpi, type = "quartz", bg = "white")
  }
}

save_all <- function(p, out, width, height, dpi = 300) {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  .open_pdf(paste0(out, ".pdf"), width, height); print(p); grDevices::dev.off()
  .open_png(paste0(out, ".png"), width, height, dpi); print(p); grDevices::dev.off()
  svglite::svglite(paste0(out, ".svg"), width = width, height = height)
  print(p); grDevices::dev.off()
  invisible(out)
}
