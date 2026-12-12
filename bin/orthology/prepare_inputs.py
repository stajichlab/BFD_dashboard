#!/usr/bin/env python3
"""Build OrthoFinder and intronfate inputs for a genome list (a core set TSV with a LOCUSTAG column).
Creates under <dir>:
  proteomes/<LOCUSTAG>.faa        decompressed proteins; internal '*' replaced by X (OrthoFinder input)
  proteomes_orig/<LOCUSTAG>.faa.gz  symlink to the original protein file (make_families, intronfate)
  genomes/<LOCUSTAG>.gff.gz, genomes/<LOCUSTAG>.protein.faa.gz   symlinks (intronfate)
  input_map.tsv                   LOCUSTAG, out, proteins, stop_lines
The input folder name is SPECIES with spaces as '_', plus '_' and STRAIN when a strain exists. This rule matched
the recorded names of all 1,997 Tier A and B genomes. A genome whose files are missing stops the script.
Usage: prepare_inputs.py --list docs/orthology/core_set_v2.tsv --dir <analysis dir>
"""
import argparse, gzip, os, re
import duckdb
import pandas as pd

R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
ap = argparse.ArgumentParser()
ap.add_argument("--list", required=True); ap.add_argument("--dir", required=True)
a = ap.parse_args()
L = pd.read_csv(a.list, sep="\t").LOCUSTAG.tolist()
con = duckdb.connect(); con.execute("set memory_limit='2GB'")
sp = con.execute(f"select LOCUSTAG,SPECIES,STRAIN from read_parquet('{R}/tables/species.parquet')").df().set_index("LOCUSTAG")
for d in ("proteomes", "proteomes_orig", "genomes"):
    os.makedirs(f"{a.dir}/{d}", exist_ok=True)
rows = []
for g in L:
    s = sp.loc[g]
    out = re.sub(r"\s+", "_", s.SPECIES + (("_" + s.STRAIN) if isinstance(s.STRAIN, str) and s.STRAIN else ""))
    pep, gff = f"{R}/input/pep/{out}.proteins.fa.gz", f"{R}/input/gff3/{out}.gff3.gz"
    for p in (pep, gff):
        if not os.path.exists(p):
            raise SystemExit(f"missing file for {g}: {p}")
    for dst, src in ((f"{a.dir}/genomes/{g}.gff.gz", gff), (f"{a.dir}/genomes/{g}.protein.faa.gz", pep),
                     (f"{a.dir}/proteomes_orig/{g}.faa.gz", pep)):
        if not os.path.lexists(dst):
            os.symlink(src, dst)
    n = stops = 0
    with gzip.open(pep, "rt") as f, open(f"{a.dir}/proteomes/{g}.faa", "w") as o:
        for line in f:
            if line[0] == ">":
                n += 1
            elif "*" in line:
                stops += 1
                line = line.replace("*", "X")
            o.write(line)
    rows.append((g, out, n, stops))
pd.DataFrame(rows, columns=["LOCUSTAG", "out", "proteins", "stop_lines"]).to_csv(f"{a.dir}/input_map.tsv", sep="\t", index=False)
print(f"{len(rows)} genomes, {sum(r[2] for r in rows):,} proteins, {sum(r[3] for r in rows)} sequence lines with internal stops")
