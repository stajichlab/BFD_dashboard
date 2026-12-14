#!/usr/bin/env python3
"""Summarise the intron Rfam scan (bin/intron_ncrna_scan.py): real vs dinucleotide-shuffled control. Run with /usr/bin/python3.12.
Rule fixed before results: a family is 'supported' when it has >= 3 real hits and 0 control hits. Hits marked as lower-scoring overlaps (olp '^' ) are dropped.
Output: <out>/ncrna_family_summary.tsv and ncrna_report.md; supported hits are listed in ncrna_supported_hits.tsv (intron id, genome, family, score, position)."""
import glob, os, sys
import pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/ncrna"
OUT = sys.argv[2] if len(sys.argv) > 2 else "docs/intron_survey/2026-12-11/ncrna"
os.makedirs(OUT, exist_ok=True)
def load(kind):
    rows = []
    for f in sorted(glob.glob(f"{D}/tierA_*.{kind}.tblout")):
        for line in open(f):
            if line.startswith("#") or not line.strip(): continue
            p = line.split(None, 26)
            if p[19] == "^": continue
            rows.append(dict(family=p[1], acc=p[2], intron=p[3], genome=p[3].split("_")[0], seq_from=int(p[9]), seq_to=int(p[10]), strand=p[11], score=float(p[16]), evalue=float(p[17])))
    return pd.DataFrame(rows, columns=["family", "acc", "intron", "genome", "seq_from", "seq_to", "strand", "score", "evalue"])
R, C = load("real"), load("ctrl")
nint = sum(1 for _ in [])  # introns scanned are counted from the FASTA by the scan; report hit counts only
fam = R.groupby(["acc", "family"]).agg(real_hits=("intron", "size"), real_genomes=("genome", "nunique")).reset_index().merge(
      C.groupby("acc").size().rename("ctrl_hits").reset_index(), on="acc", how="left").fillna({"ctrl_hits": 0})
fam["supported"] = (fam.real_hits >= 3) & (fam.ctrl_hits == 0)
fam.sort_values("real_hits", ascending=False).to_csv(f"{OUT}/ncrna_family_summary.tsv", sep="\t", index=False)
sup = R[R.acc.isin(fam[fam.supported].acc)]; sup.to_csv(f"{OUT}/ncrna_supported_hits.tsv", sep="\t", index=False)
L = [f"# Intronic Rfam hits, Tier A pilot scan", "", f"Real hits: {len(R)} in {R.intron.nunique()} introns of {R.genome.nunique()} genomes. Control (shuffled) hits: {len(C)}.",
     f"Families with real hits: {len(fam)}. Supported (>= 3 real hits, 0 control hits): {int(fam.supported.sum())}.", "",
     "| Rfam | family | real hits | genomes | control hits | supported |", "|---|---|---|---|---|---|"]
for r in fam.sort_values("real_hits", ascending=False).head(40).itertuples():
    L.append(f"| [{r.acc}](https://rfam.org/family/{r.acc}) | {r.family} | {r.real_hits} | {r.real_genomes} | {int(r.ctrl_hits)} | {'yes' if r.supported else 'no'} |")
open(f"{OUT}/ncrna_report.md", "w").write("\n".join(L) + "\n"); print("\n".join(L[:20]))
