# Usage: Rscript 04_plot_density.R genome_protein_stats.tsv genome_density_stats.tsv outdir
suppressMessages({library(ggplot2); library(data.table)})
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "rho_helper.R"))
a <- commandArgs(TRUE); od <- a[3]
x <- merge(fread(a[1]), fread(a[2]), by = "LOCUSTAG")
x <- x[!is.na(SUBPHYLUM) & SUBPHYLUM != "" & total_length_bp > 0]
x[, gene_density := n_proteins / (total_length_bp / 1e6)]   # proteins per Mb of assembly
big <- x[, .N, by = SUBPHYLUM][N >= 50][order(-N), SUBPHYLUM]
y <- x[SUBPHYLUM %in% big]
y[, lab := paste0(SUBPHYLUM, " (n=", .N, ")"), by = SUBPHYLUM]
y[, lab := factor(lab, levels = unique(lab[order(factor(SUBPHYLUM, levels = big))]))]
th <- theme_bw(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
mk <- function(xv, xl, ttl, logx, f) {
  ps <- panel_stats(y, xv, "mean_len")
  assign(paste0("ps_", xv), ps, envir = .GlobalEnv)
  p <- ggplot(y, aes(.data[[xv]], mean_len)) +
    geom_point(alpha = .35, size = .8, colour = "#2c6e9b") +
    geom_smooth(method = "loess", se = FALSE, colour = "#c0392b", linewidth = .6, formula = y ~ x) +
    geom_label(data = ps, aes(x = Inf, y = Inf, label = txt), hjust = 1, vjust = 1, size = 2.8, lineheight = .9, fill = "white", alpha = .75, linewidth = 0, inherit.aes = FALSE) +
    facet_wrap(~lab, scales = "free_x") +
    labs(x = xl, y = "Mean protein length (aa)", title = ttl,
         subtitle = paste0("One point per genome; subphyla with >= 50 genomes (", nrow(y), " genomes); Spearman rho; q = BH-adjusted p across panels; red = loess")) + th
  if (logx) p <- p + scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale()))
  ggsave(file.path(od, paste0(f, ".png")), p, width = 12, height = 9, dpi = 200)
  ggsave(file.path(od, paste0(f, ".pdf")), p, width = 12, height = 9)
}
mk("gene_density", "Gene density (proteins per Mb of assembly, log scale)",
   "Mean protein length vs gene density, by subphylum", TRUE, "meanlen_vs_gene_density_facet")
mk("median_igd", "Median intergenic distance between adjacent genes (bp, log scale)",
   "Mean protein length vs intergenic distance, by subphylum", TRUE, "meanlen_vs_intergenic_facet")
r <- y[, .(n_genomes = as.numeric(.N),
           rho_len_vs_gene_density = cor(mean_len, gene_density, method = "spearman"),
           rho_len_vs_median_igd = cor(mean_len, median_igd, method = "spearman"),
           median_gene_density = median(gene_density), median_igd = median(as.numeric(median_igd))), by = SUBPHYLUM]
ad <- function(s, nm) s[, .(SUBPHYLUM = sub(" \\(n=.*", "", lab), p, q)][, setNames(.SD, c("SUBPHYLUM", paste0(c("p_", "q_"), nm)))]
r <- merge(merge(r, ad(ps_gene_density, "gene_density"), by = "SUBPHYLUM"), ad(ps_median_igd, "median_igd"), by = "SUBPHYLUM")
fwrite(r[order(-n_genomes)], file.path(od, "subphylum_density_summary.tsv"), sep = "\t")
print(r[order(-n_genomes)])
cat("all genomes in plot: rho(len,density)=", cor(y$mean_len, y$gene_density, method="spearman"),
    " rho(len,igd)=", cor(y$mean_len, y$median_igd, method="spearman"), "\n")
cat("n merged:", nrow(x), " n plotted:", nrow(y), "\n")
