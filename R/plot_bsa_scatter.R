# Top vs second most-buried region (raw BSA, A^2), framework (FR1-4 summed)
# counted as a region, coloured by the most-buried region in the structure colour scheme.
# No titles or captions: axis labels, a small legend and an unlabelled y = x line;
# thin black point outlines to match the bar plots.
#
#   Rscript R/plot_bsa_scatter.R [points.csv] [out_prefix]
#   colours: env BSA_COLORS="CDR1=#66c2a5,CDR2=#fdae61,CDR3=#3288bd,Framework=#d53e4f"

suppressPackageStartupMessages(library(ggplot2))
source("R/ggsave_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else "results/bsa/region_ranking.csv"
out <- if (length(args) >= 2) args[2] else "results/bsa/bsa_top2_ggplot"

cols <- c(CDR1 = "#66c2a5", CDR2 = "#fdae61", CDR3 = "#3288bd",
          Framework = "#d53e4f")
env <- Sys.getenv("BSA_COLORS")
if (nzchar(env)) {
  kv <- strsplit(strsplit(env, ",")[[1]], "=")
  for (p in kv) cols[[p[1]]] <- p[2]
}

d <- read.csv(src)
d$top <- factor(d$top, levels = c("CDR1", "CDR2", "CDR3", "Framework"))
# draw the big CDR3 group first so the smaller groups sit on top of it
d <- d[order(d$top == "CDR3", decreasing = TRUE), ]

ink <- "#2b2b2b"
lim <- ceiling(max(d$top_val, d$second_val) / 100) * 100   # same range both axes
p <- ggplot(d, aes(top_val, second_val, fill = top)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.4,
              linetype = "dashed") +   # y = x, unlabelled
  geom_point(shape = 21, size = 2.6, stroke = 0.2, colour = "black",
             alpha = 0.95) +
  scale_fill_manual(values = cols, name = NULL,
                    labels = c(CDR1 = "CDR1", CDR2 = "CDR2", CDR3 = "CDR3",
                               Framework = "Framework")) +
  scale_x_continuous(limits = c(0, lim), breaks = seq(0, lim, 200),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(limits = c(0, lim), breaks = seq(0, lim, 200),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_fixed() +
  labs(x = "Most-buried region BSA (\u00c5\u00b2)",
       y = "Second most-buried region BSA (\u00c5\u00b2)") +
  guides(fill = guide_legend(override.aes = list(size = 3.6, alpha = 1))) +
  theme_classic(base_size = 13, base_family = FIG_FONT) +
  theme(
    axis.line = element_line(colour = ink, linewidth = 0.45),
    axis.ticks = element_line(colour = ink, linewidth = 0.45),
    axis.ticks.length = unit(4, "pt"),
    axis.text = element_text(colour = ink, size = 11),
    axis.title = element_text(colour = ink, size = 13),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    legend.position = "inside",
    legend.position.inside = c(0.03, 0.97),
    legend.justification = c(0, 1),
    legend.text = element_text(colour = ink, size = 11),
    legend.key.height = unit(15, "pt"),
    legend.background = element_blank(),
    plot.margin = margin(12, 16, 10, 10)
  )

save_all(p, out, width = 5.6, height = 5.6)
cat("wrote", out, ".pdf/.png/.svg (", nrow(d), "points )\n")
