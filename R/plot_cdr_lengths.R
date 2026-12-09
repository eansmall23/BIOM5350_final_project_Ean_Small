# CDR1/2/3 length distributions (IMGT) for the 439 VHH-protein complexes used
# in the BSA analysis (ids from the BSA points file; IMGT CDR sequence lengths
# from SAbDab),
# one histogram per CDR in the structure colour scheme, thin black bar
# outlines, no titles.
#
#   Rscript R/plot_cdr_lengths.R [ids.csv] [out_prefix]
#   colours: env BSA_COLORS="CDR1=#66c2a5,CDR2=#fdae61,CDR3=#3288bd,..."

suppressPackageStartupMessages(library(ggplot2))
source("R/ggsave_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else
  "results/bsa/region_ranking.csv"          # the 439 complexes
out <- if (length(args) >= 2) args[2] else "results/bsa/cdr_length_histograms"

cols <- c(CDR1 = "#66c2a5", CDR2 = "#fdae61", CDR3 = "#3288bd")
env <- Sys.getenv("BSA_COLORS")
if (nzchar(env)) {
  for (p in strsplit(strsplit(env, ",")[[1]], "=")) {
    if (p[1] %in% names(cols)) cols[[p[1]]] <- p[2]
  }
}

ids <- read.csv(src)$id
b <- read.csv("results/bsa/cdr_bsa.csv")
raw <- b[match(ids, b$id), ]
stopifnot(!anyNA(raw$id))
# Use SEQUENCE lengths (SAbDab's IMGT CDR-H1/H2/H3), not residues modelled in
# the crystal structure: 11/439 structures have disordered CDR3 residues, which
# would undercount. Fall back to the structure length if SAbDab has none.
sab <- read.csv("data/sd_summary.tsv")
sab <- sab[sab$type == "SD-H", ]
sab_key <- paste(tolower(substring(sab$PDB, nchar(sab$PDB) - 3)), sab$Hchain)
key <- paste(raw$pdb, raw$chain)
m <- match(key, sab_key)
seq_len <- function(col, fallback) {
  v <- nchar(sab[[col]][m]); v[is.na(v) | v == 0] <- fallback[is.na(v) | v == 0]; v
}
d <- rbind(
  data.frame(cdr = "CDR1", len = seq_len("CDR.H1", raw$CDR1_len)),
  data.frame(cdr = "CDR2", len = seq_len("CDR.H2", raw$CDR2_len)),
  data.frame(cdr = "CDR3", len = seq_len("CDR.H3", raw$CDR3_len)))
cat("matched to SAbDab sequences:", sum(!is.na(m)), "of", nrow(raw), "\n")
d <- d[!is.na(d$len), ]
d$cdr <- factor(d$cdr, levels = names(cols))
cat("structures:", nrow(raw), "| non-missing lengths:",
    paste(names(table(d$cdr)), table(d$cdr), collapse = ", "), "\n")

ink <- "#2b2b2b"
theme_bsa <- theme_classic(base_size = 13, base_family = FIG_FONT) +
  theme(
    axis.line = element_line(colour = ink, linewidth = 0.45),
    axis.ticks = element_line(colour = ink, linewidth = 0.45),
    axis.ticks.length = unit(4, "pt"),
    axis.text = element_text(colour = ink, size = 11),
    axis.title = element_text(colour = ink, size = 13),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.margin = margin(10, 12, 12, 10))

tick_step <- function(span) if (span > 30) 10 else if (span > 12) 4 else 2

hist_one <- function(dd, fill, xlab) {
  rng <- range(dd$len)
  step <- tick_step(diff(rng))
  ggplot(dd, aes(len)) +
    geom_histogram(binwidth = 1, boundary = 0.5, fill = fill,
                   colour = "black", linewidth = 0.2) +
    scale_x_continuous(breaks = seq(floor(rng[1] / step) * step, rng[2], step)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = "Count") +
    theme_bsa
}

# combined: three panels; the strips sit below each panel as its x-axis title
lab <- c(CDR1 = "CDR1 length (residues)", CDR2 = "CDR2 length (residues)",
         CDR3 = "CDR3 length (residues)")
p <- ggplot(d, aes(len, fill = cdr)) +
  geom_histogram(binwidth = 1, boundary = 0.5, colour = "black",
                 linewidth = 0.2) +
  facet_wrap(~cdr, nrow = 1, scales = "free", strip.position = "bottom",
             labeller = as_labeller(lab)) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_continuous(breaks = function(l) {
    s <- tick_step(diff(l))
    seq(ceiling(l[1] / s) * s, floor(l[2]), s)
  }) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Count") +
  theme_bsa +
  theme(strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(colour = ink, size = 13,
                                  margin = margin(t = 6, b = 4)),
        strip.clip = "off",
        panel.spacing = unit(42, "pt"))
save_all(p, out, width = 11, height = 3.6)

# individual panels
for (k in names(cols)) {
  save_all(hist_one(d[d$cdr == k, ], cols[[k]], lab[[k]]),
           paste0(out, "_", k), width = 4, height = 3.4)
}
cat("wrote", out, "(+ _CDR1/_CDR2/_CDR3) .pdf/.png/.svg\n")
