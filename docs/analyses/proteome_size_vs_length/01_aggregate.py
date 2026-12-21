"""Per-genome protein count and mean protein length (aa) -> TSV. Usage: 01_aggregate.py TABLES_DIR OUT_TSV"""
import sys, duckdb
tables, out = sys.argv[1], sys.argv[2]
con = duckdb.connect()
con.execute("SET threads=4; SET memory_limit='8GB'")
con.execute(f"""
COPY (
  SELECT s.ASMID, s.LOCUSTAG, s.PHYLUM, s.SUBPHYLUM, s.CLASS, s.SPECIES,
         p.n_proteins, p.mean_len, p.median_len
  FROM (SELECT split_part(protein_id,'_',1) AS LOCUSTAG,
               count(*) AS n_proteins, avg(length) AS mean_len, median(length) AS median_len
        FROM read_parquet('{tables}/gene_proteins.parquet') GROUP BY 1) p
  JOIN read_parquet('{tables}/species.parquet') s USING (LOCUSTAG)
) TO '{out}' (HEADER, DELIMITER '\t')
""")
