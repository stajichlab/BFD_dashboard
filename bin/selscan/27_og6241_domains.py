#!/usr/bin/env python3
"""Pfam domain hits and gene location for the OG0006241 members (pyarrow only)."""
import pyarrow.parquet as pq, pyarrow.dataset as ds
T = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/tables"
D = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53"
ids = [l.split()[1].split("|")[1] for l in open(f"{D}/secretome/aln/OG0006241.names")]
ids += [l[1:].split()[0].split("|")[1] for l in open(f"{D}/secretome/og/OG0006241.prot.fa") if l.startswith(">")]
ids = sorted(set(ids)); sp = sorted({i.split("_")[0] for i in ids})
for name in ("pfam", "gene_info"):
    f = ds.dataset(f"{T}/{name}.parquet")
    print("##", name, f.schema.names)
    cols = f.schema.names
    fld = "protein_id" if "protein_id" in cols else ("species_prefix" if "species_prefix" in cols else cols[0])
    t = f.to_table(filter=(ds.field("protein_id").isin(ids) if fld == "protein_id" else ds.field(fld).isin(sp)))
    rows = t.to_pylist()
    key = [c for c in t.schema.names if "protein" in c or c in ("gene_id", "id", "transcript_id")]
    print("key cols", key, len(rows))
    sel = [r for r in rows if any(str(r.get(k)) in ids for k in key)]
    sel.sort(key=lambda r: (str(r.get(key[0])), r.get("ali_from") or r.get("start") or 0))
    for r in sel: print({k: v for k, v in r.items() if k not in ("species_prefix",) and not str(k).startswith("_")})
