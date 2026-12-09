# UMAP of the 439 VHH sequences (from sequence_embedding.py), ggplot2,
# same style as the BSA figures: thin black point outlines, axis labels and a
# small legend only, no titles.
#
#   Rscript R/plot_sequence_embedding.R

suppressPackageStartupMessages(library(ggplot2))
source("R/ggsave_helpers.R")

d <- read.csv("results/bsa/embedding/sequence_embedding.csv")
out <- "results/bsa/embedding/"

# hallmark tetrad (IMGT 42/49/50/52): the three commonest, rest grouped
hm_top <- names(sort(table(d$hallmark_42_49_50_52), decreasing = TRUE))[1:3]
d$hallmark <- factor(ifelse(d$hallmark_42_49_50_52 %in% hm_top,
                            d$hallmark_42_49_50_52, "Other"),
                     levels = c(hm_top, "Other"))
hm_cols <- setNames(c("#5e4fa2", "#f46d43", "#abdda4", "#d6d3cb"),
                    levels(d$hallmark))

ink <- "#2b2b2b"
theme_emb <- theme_classic(base_size = 13, base_family = FIG_FONT) +
  theme(
    axis.line = element_line(colour = ink, linewidth = 0.45),
    axis.ticks = element_line(colour = ink, linewidth = 0.45),
    axis.ticks.length = unit(4, "pt"),
    axis.text = element_text(colour = ink, size = 11),
    axis.title = element_text(colour = ink, size = 13),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    legend.text = element_text(colour = ink, size = 10.5),
    legend.title = element_text(colour = ink, size = 10.5),
    legend.key.height = unit(13, "pt"),
    legend.background = element_blank(),
    plot.margin = margin(10, 12, 8, 10))

pt <- function(...) geom_point(shape = 21, size = 2.3, stroke = 0.2,
                               colour = "black", alpha = 0.95, ...)

emb_plot <- function(dd, x, y, xlab, ylab, fill_scale, fill_var,
                     legend_title = NULL) {
  ggplot(dd, aes(.data[[x]], .data[[y]], fill = .data[[fill_var]])) +
    pt() + fill_scale +
    labs(x = xlab, y = ylab, fill = legend_title) +
    guides(fill = if (is.numeric(dd[[fill_var]])) "colourbar" else
      guide_legend(override.aes = list(size = 3.2))) +
    theme_emb + theme(legend.position = "right")
}

# panels d and e: UMAP of the full sequences, coloured by CDR3 length and
# by hallmark tetrad
save_all(emb_plot(d, "full_UMAP1", "full_UMAP2", "UMAP 1", "UMAP 2",
                  scale_fill_gradient(low = "#eaf2fa", high = "#08306b",
                                      name = "CDR3\nlength"),
                  "CDR3_len"),
         paste0(out, "umap_full_by_cdr3_length"), width = 6.2, height = 5)
save_all(emb_plot(d, "full_UMAP1", "full_UMAP2", "UMAP 1", "UMAP 2",
                  scale_fill_manual(values = hm_cols, name = "Hallmark\n42/49/50/52"),
                  "hallmark"),
         paste0(out, "umap_full_by_hallmark"), width = 6.4, height = 5)
cat("wrote embedding plots to", out, "\n")
