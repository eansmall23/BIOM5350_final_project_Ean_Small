# CDR3 length (IMGT, from the full SAbDab sequence) grouped by the most-buried
# region, for the 439 VHH-protein complexes. Box + jittered points in the
# structure colours, thin black outlines, no titles. Prints the stats.
#
#   Rscript R/plot_cdr3_length_by_region.R
#   colours: env BSA_COLORS="CDR1=#66c2a5,CDR2=#fdae61,CDR3=#3288bd,Framework=#d53e4f"

suppressPackageStartupMessages(library(ggplot2))
source("R/ggsave_helpers.R")

cols <- c(CDR1 = "#66c2a5", CDR2 = "#fdae61", CDR3 = "#3288bd",
          Framework = "#d53e4f")
env <- Sys.getenv("BSA_COLORS")
if (nzchar(env)) for (p in strsplit(strsplit(env, ",")[[1]], "=")) cols[[p[1]]] <- p[2]

d <- read.csv("results/bsa/embedding/sequence_embedding.csv")[, c("id", "top", "CDR3_len")]
d$top <- factor(d$top, levels = names(cols))
n <- table(d$top)
labs_n <- setNames(sprintf("%s\n(n = %d)", names(n), as.integer(n)), names(n))

# stats
cat("median CDR3 length by most-buried region:\n")
print(tapply(d$CDR3_len, d$top, median))
cat("Kruskal-Wallis p =", signif(kruskal.test(CDR3_len ~ top, d)$p.value, 3), "\n")
pw <- pairwise.wilcox.test(d$CDR3_len, d$top, p.adjust.method = "holm", exact = FALSE)
cat("pairwise Mann-Whitney (Holm):\n"); print(signif(pw$p.value, 3))
write.csv(d, "results/bsa/cdr3_length_by_region.csv", row.names = FALSE)

ink <- "#2b2b2b"
# opaque pale box fills (35% colour on white) so the whisker line stays hidden
pale <- sapply(cols, function(h) colorRampPalette(c("white", h))(100)[35])
set.seed(42)
p <- ggplot(d, aes(top, CDR3_len, fill = top)) +
  stat_boxplot(geom = "errorbar", width = 0.22, linewidth = 0.3,
               colour = "black") +                       # whisker caps
  geom_boxplot(aes(fill = I(pale[as.character(top)])), width = 0.55,
               outlier.shape = NA, linewidth = 0.3, colour = "black") +
  geom_point(position = position_jitter(width = 0.18, height = 0.25),
             shape = 21, size = 1.9, stroke = 0.2, colour = "black", alpha = 0.9) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_x_discrete(labels = labs_n) +
  scale_y_continuous(breaks = seq(4, 28, 4), limits = c(3, 29), expand = c(0, 0)) +
  labs(x = "Most-buried region", y = "CDR3 length (residues)") +
  theme_classic(base_size = 13, base_family = FIG_FONT) +
  theme(axis.line = element_line(colour = ink, linewidth = 0.45),
        axis.ticks = element_line(colour = ink, linewidth = 0.45),
        axis.ticks.length = unit(4, "pt"),
        axis.text = element_text(colour = ink, size = 11),
        axis.title = element_text(colour = ink, size = 13),
        axis.title.x = element_text(margin = margin(t = 8)),
        axis.title.y = element_text(margin = margin(r = 8)),
        plot.margin = margin(10, 12, 8, 10))
save_all(p, "results/bsa/cdr3_length_by_region", width = 4.6, height = 4.4)
cat("wrote results/bsa/cdr3_length_by_region.{pdf,png,svg}\n")
