#!/usr/bin/env python3
"""Phase 2 calibration summary: false-positive rate of the branch-site test on null-simulated alignments (no positive selection)."""
import glob, os, pandas as pd
D = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53"
d = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(f"{D}/ony30sim_bs/codeml_res/s_*.tsv") if os.path.getsize(f) > 0])
for c in ("LRT", "p", "w2_fg", "p2a", "p2b"): d[c] = pd.to_numeric(d[c], errors="coerce")
rows = []
for fg, g in d.groupby("fg"):
    o = g[g.status == "ok"]
    rows.append((fg, len(g), len(o), int((o.p < 0.05).sum()), round((o.p < 0.05).mean(), 3), int((o.p < 0.01).sum()), round((o.LRT > 10).mean(), 3), round(o.LRT.median(), 2), round(o.w2_fg.median(), 2), dict(g.status.value_counts())))
S = pd.DataFrame(rows, columns=["fg", "rows", "ok", "p<0.05", "rate", "p<0.01", "LRT>10", "median_LRT", "median_w2", "status"])
out = S.to_string(index=False); print(out)
open(f"{D}/ony30sim_bs/summary.txt", "w").write(out + "\n")
