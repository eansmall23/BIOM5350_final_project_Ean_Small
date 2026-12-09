# Shared helpers for the ggplot2 figures: font and PDF + PNG + SVG export.
#
# Each format tries several graphics devices and keeps the first that can
# actually draw the plot. (R can report cairo as available when it can't
# render text, e.g. CRAN R on macOS without XQuartz -> "invalid font type".)
#   PDF  cairo_pdf -> Quartz (macOS) -> pdf()
#   PNG  ragg -> cairo -> Quartz
#   SVG  svglite
# Font: env FIG_FONT (default Arial on macOS, "sans" elsewhere).

FIG_FONT <- Sys.getenv("FIG_FONT",
                       if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "sans")

.try_devices <- function(p, file, openers) {
  for (open_dev in openers) {
    ok <- tryCatch({
      open_dev(file)
      print(p)
      grDevices::dev.off()
      TRUE
    }, error = function(e) {
      if (grDevices::dev.cur() > 1) grDevices::dev.off()
      FALSE
    })
    if (ok) return(invisible(TRUE))
  }
  stop("no working graphics device for ", file)
}

save_all <- function(p, out, width, height, dpi = 300) {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  mac <- capabilities("aqua")
  .try_devices(p, paste0(out, ".pdf"), c(
    if (capabilities("cairo")) list(function(f) grDevices::cairo_pdf(f, width = width, height = height)),
    if (mac) list(function(f) grDevices::quartz(type = "pdf", file = f, width = width, height = height)),
    list(function(f) grDevices::pdf(f, width = width, height = height, family = "sans"))))
  .try_devices(p, paste0(out, ".png"), c(
    if (requireNamespace("ragg", quietly = TRUE)) list(function(f) ragg::agg_png(f, width = width, height = height, units = "in", res = dpi, background = "white")),
    if (capabilities("cairo")) list(function(f) grDevices::png(f, width = width, height = height, units = "in", res = dpi, type = "cairo", bg = "white")),
    if (mac) list(function(f) grDevices::png(f, width = width, height = height, units = "in", res = dpi, type = "quartz", bg = "white"))))
  .try_devices(p, paste0(out, ".svg"), list(
    function(f) svglite::svglite(f, width = width, height = height)))
  invisible(out)
}
