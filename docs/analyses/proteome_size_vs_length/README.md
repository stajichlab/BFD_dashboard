# Proteome size vs mean protein length, by subphylum

One point per genome (not per species). Data: `Fungi_BFD_runs/tables/gene_proteins.parquet` (253,877,499 rows) joined to `species.parquet` on LOCUSTAG = `split_part(protein_id,'_',1)`.

## Steps
1. `01_aggregate.py TABLES_DIR OUT.tsv` runs the aggregation (count, mean and median of `length`) in DuckDB. Run it in a Slurm job. It took one `srun -p short -c 4 --mem=10g` job.
2. `02_plot.R genome_protein_stats.tsv .` makes the ggplot figures and `subphylum_summary.tsv`.

## Results
- 24,354 genomes have protein rows. 24,337 also have a subphylum. 24,243 are in the 13 subphyla with at least 50 genomes. The facet plot shows only those.
- `SUBPHYLUM` in `species.parquet` is filled for 24,586 of 24,608 genomes. The comment in `sql/bfd_compat_views.sql` says it is mostly empty. That comment is out of date for this table.
- Spearman correlation (count vs mean length) is negative in most subphyla (Wallemiomycotina -0.91, Pucciniomycotina -0.79, Pezizomycotina -0.55). It is near zero in Microsporidiomycotina, Ustilaginomycotina and Glomeromycotina. It is +0.19 in Kickxellomycotina. The cause is not tested. Fragmented or over-predicted gene sets may contribute.

## Files
- `proteins_vs_meanlen_facet.png/.pdf`: faceted plot.
- `proteins_vs_meanlen_colour.png`: single panel, coloured by subphylum.
- `subphylum_summary.tsv`, `genome_protein_stats.tsv`: tables.

## Gene density and intergenic distance (added)
- `03_aggregate_density.py` computes per-genome assembly length (`asm_stats.total_length_bp`) and intergenic distance stats (count, mean, median, fraction of negative distances) from `gene_intergenic_distances.parquet` (242M rows). It writes `genome_density_stats.tsv`.
- `04_plot_density.R` merges that table with `genome_protein_stats.tsv` and makes two faceted plots (loess line):
  - `meanlen_vs_gene_density_facet.png/.pdf`: gene density = proteins per Mb of assembly (log x axis).
  - `meanlen_vs_intergenic_facet.png/.pdf`: median distance between adjacent genes in bp (log x axis).
- `subphylum_density_summary.tsv` has Spearman correlations per subphylum.
- Gene density uses the protein count, not the gene count. Genes with several proteins count more than once. Assembly length includes gaps (N bases). Assembly length is the whole assembly, so unannotated contigs lower the density.
- Over all 24,243 plotted genomes, Spearman rho is +0.25 (mean length vs gene density) and -0.31 (mean length vs median intergenic distance). The sign differs between subphyla (see the summary table), so the pooled values mix taxon effects.
- The fraction of gene pairs with negative distance (overlap) is about 1.6e-7 on average, so the distances are non-negative in practice.

## Per-panel statistics on the facet plots (added)
- Each panel shows Spearman rho, n, and q. `rho_helper.R` computes them with `cor.test(method = "spearman", exact = FALSE)`. The asymptotic p-value is used because the data have ties.
- q is the Benjamini-Hochberg adjusted p-value. The family is the 13 panels of one figure, so each of the three figures is adjusted separately. The three figures are not adjusted together.
- q is shown instead of p because 13 subphyla are tested per figure. The tables have both p and q (`subphylum_summary.tsv`: `p`, `q`; `subphylum_density_summary.tsv`: `p_*`, `q_*`).
- For Pezizomycotina (protein count vs mean length), p underflows to 0 in double precision. The plot shows `q = <1e-300`. The table value is 0.
- With n in the thousands, q is very small even for small rho (for example rho = 0.04, n = 13,492, q = 1.7e-05 for intergenic distance). Use rho for effect size, not q.
- The tests treat each genome as independent. Genomes from the same genus or species share ancestry and are not independent. The q-values are therefore too small. No phylogenetic correction was applied.
