"""Per-genome assembly size and intergenic distance stats -> TSV.
Usage: 03_aggregate_density.py TABLES_DIR OUT_TSV
Gene density is computed later as n_proteins / assembly Mb (n_proteins from 01_aggregate.py)."""
import sys, duckdb
tables, out = sys.argv[1], sys.argv[2]
con = duckdb.connect()
con.execute("SET threads=4; SET memory_limit='8GB'")
con.execute(f"""
COPY (
  SELECT s.LOCUSTAG, a.total_length_bp, g.n_pairs, g.mean_igd, g.median_igd, g.frac_overlap
  FROM (SELECT species_prefix AS LOCUSTAG, count(*) AS n_pairs, avg(distance) AS mean_igd,
               median(distance) AS median_igd, avg((distance < 0)::INT) AS frac_overlap
        FROM read_parquet('{tables}/gene_intergenic_distances.parquet') GROUP BY 1) g
  JOIN read_parquet('{tables}/species.parquet') s USING (LOCUSTAG)
  JOIN read_parquet('{tables}/asm_stats.parquet') a USING (ASMID)
) TO '{out}' (HEADER, DELIMITER '\t')
""")
