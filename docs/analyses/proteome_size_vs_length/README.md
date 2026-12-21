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
