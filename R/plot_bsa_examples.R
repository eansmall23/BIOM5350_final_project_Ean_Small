# Example complexes: % of nanobody BSA per region, one panel per complex,
# structure colour scheme, thin black bar outlines. No titles/caption;
# panels are in the order of `examples` below (left to right).
#
#   Rscript R/plot_bsa_examples.R [out_prefix]
#   colours: env BSA_COLORS="CDR1=#66c2a5,CDR2=#fdae61,CDR3=#3288bd,Framework=#d53e4f"

suppressPackageStartupMessages(library(ggplot2))
source("R/ggsave_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "results/bsa/bsa_examples_ggplot"

# complexes left to right; env EXAMPLES (space-separated ids) overrides
ids <- strsplit(trimws(Sys.getenv("EXAMPLES", "3g9a_B 8h5u_B 9fww_B 8k33_B")), " +")[[1]]
examples <- setNames(toupper(substr(ids, 1, 4)), ids)
cols <- c(CDR1 = "#66c2a5", CDR2 = "#fdae61", CDR3 = "#3288bd",
          Framework = "#d53e4f")
env <- Sys.getenv("BSA_COLORS")
if (nzchar(env)) {
  for (p in strsplit(strsplit(env, ",")[[1]], "=")) cols[[p[1]]] <- p[2]
}

b <- read.csv("results/bsa/cdr_bsa.csv")
b <- b[match(names(examples), b$id), ]
regions <- c(CDR1 = "bsa_CDR1", CDR2 = "bsa_CDR2", CDR3 = "bsa_CDR3",
             Framework = "bsa_framework")
d <- do.call(rbind, lapply(names(regions), function(r)
  data.frame(id = b$id, region = r, pct = 100 * b[[regions[r]]] / b$bsa_nanobody)))
d$region <- factor(d$region, levels = names(regions))
d$panel <- factor(examples[d$id], levels = examples)

ink <- "#2b2b2b"
p <- ggplot(d, aes(region, pct, fill = region)) +
  geom_col(width = 0.72, colour = "black", linewidth = 0.2) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Region", y = "% of nanobody BSA") +
  theme_classic(base_size = 13, base_family = FIG_FONT) +
  theme(
    axis.line = element_line(colour = ink, linewidth = 0.45),
    axis.ticks = element_line(colour = ink, linewidth = 0.45),
    axis.ticks.length = unit(4, "pt"),
    axis.text = element_text(colour = ink, size = 10.5),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.title = element_text(colour = ink, size = 13),
    axis.title.x = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 10)),
    strip.background = element_blank(),
    strip.text = element_blank(),          # no panel titles
    panel.spacing = unit(14, "pt"),
    plot.margin = margin(10, 12, 8, 10)
  )

save_all(p, out, width = 9, height = 3.6)
cat("wrote", out, ".pdf/.png/.svg\n")
