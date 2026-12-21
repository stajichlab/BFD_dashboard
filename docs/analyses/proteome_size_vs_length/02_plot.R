# Usage: Rscript 02_plot.R genome_protein_stats.tsv outdir
suppressMessages({library(ggplot2); library(data.table)})
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "rho_helper.R"))
a <- commandArgs(TRUE); x <- fread(a[1]); od <- a[2]
x <- x[!is.na(SUBPHYLUM) & SUBPHYLUM != ""]
n <- x[, .N, by = SUBPHYLUM][order(-N)]
big <- n[N >= 50, SUBPHYLUM]               # facet only subphyla with >= 50 genomes
y <- x[SUBPHYLUM %in% big]
y[, SUBPHYLUM := factor(SUBPHYLUM, levels = big)]
y[, lab := paste0(SUBPHYLUM, " (n=", .N, ")"), by = SUBPHYLUM]
y[, lab := factor(lab, levels = unique(lab[order(SUBPHYLUM)]))]
ps <- panel_stats(y, "n_proteins", "mean_len")
p <- ggplot(y, aes(n_proteins, mean_len)) +
  geom_point(alpha = .35, size = .8, colour = "#2c6e9b") +
  geom_smooth(method = "lm", se = FALSE, colour = "#c0392b", linewidth = .6) +
  geom_label(data = ps, aes(x = Inf, y = Inf, label = txt), hjust = 1, vjust = 1, size = 2.8, lineheight = .9, fill = "white", alpha = .75, linewidth = 0, inherit.aes = FALSE) +
  facet_wrap(~lab, scales = "free_x") +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = "Number of predicted proteins per genome", y = "Mean protein length (aa)",
       title = "Proteome size vs mean protein length, by subphylum",
       subtitle = paste0("One point per genome; subphyla with >= 50 genomes (", nrow(y), " of ", nrow(x), " genomes)\nSpearman rho; q = Benjamini-Hochberg adjusted p across the panels; red = linear fit")) +
  theme_bw(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(od, "proteins_vs_meanlen_facet.png"), p, width = 12, height = 9, dpi = 200)
ggsave(file.path(od, "proteins_vs_meanlen_facet.pdf"), p, width = 12, height = 9)
# single panel, coloured by subphylum
q <- ggplot(y, aes(n_proteins, mean_len, colour = SUBPHYLUM)) +
  geom_point(alpha = .4, size = .8) + scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = "Number of predicted proteins per genome", y = "Mean protein length (aa)", colour = NULL) +
  theme_bw(base_size = 11)
ggsave(file.path(od, "proteins_vs_meanlen_colour.png"), q, width = 9, height = 6, dpi = 200)
# correlations per subphylum (Spearman) for the record
r <- y[, .(n_genomes = as.numeric(.N), spearman = cor(n_proteins, mean_len, method = "spearman"),
           median_n = median(as.numeric(n_proteins)), median_meanlen = median(mean_len)), by = SUBPHYLUM]
r <- merge(r, ps[, .(SUBPHYLUM = sub(" \\(n=.*", "", lab), p, q)], by = "SUBPHYLUM")[order(-n_genomes)]
fwrite(r, file.path(od, "subphylum_summary.tsv"), sep = "\t"); print(r)
