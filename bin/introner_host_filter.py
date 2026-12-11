#!/usr/bin/env python3
"""Host-gene filter and null comparison for candidate introner families. Run with /usr/bin/python3.12 from the repo root.
Inputs: introner_<name>_{summary,members}.tsv for the real run (sub_real) and the shuffled-intron null (sub_shuf), and pfam.parquet.
FIXED BEFORE RESULTS (2026-12-11):
  * Null: the same clustering run on dinucleotide-shuffled introns. False-positive proxy = families and introns in families in the shuffled run.
  * Host filter (a proxy, not a homology search): a family is 'host-shared' when its most frequent Pfam accession (domain i-evalue <= 1e-5)
    occurs in >= 50% of the member transcripts that have at least one Pfam domain, and at least 3 such transcripts exist. Otherwise 'host-diverse'.
    A family with fewer than 3 annotated transcripts is 'host-unknown'.
  * Report per genome: families, host-diverse families, introns in host-diverse families, and the same for the null run.
Limit: Pfam sharing misses paralogs without a shared Pfam hit and flags unrelated genes that share a common domain."""
import duckdb, pandas as pd, sys
D = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/introners"
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables"; OUT = "docs/intron_survey/2026-12-11/introners"
c = duckdb.connect(); c.execute("set threads=2; set memory_limit='4GB'")
res = {}
for name in ("sub_real", "sub_shuf"):
    m = pd.read_csv(f"{D}/introner_{name}_members.tsv", sep="\t"); s = pd.read_csv(f"{D}/introner_{name}_summary.tsv", sep="\t")
    tr = m.transcript_id.unique().tolist()
    c.execute("create or replace temp table t(tid varchar)"); c.executemany("insert into t values (?)", [(x,) for x in tr])
    pf = c.execute(f"select distinct protein_id tid, pfam_acc from read_parquet('{R}/pfam.parquet') where domain_i_evalue<=1e-5 and protein_id in (select tid from t)").df()
    dom = pf.groupby("tid").pfam_acc.apply(set).to_dict()
    rows = []
    for (g, k), grp in m.groupby(["genome", "cluster"]):
        trs = grp.transcript_id.unique(); ann = [dom[t] for t in trs if t in dom]
        if len(ann) < 3: cls = "host-unknown"
        else:
            cnt = {}
            for st in ann:
                for a in st: cnt[a] = cnt.get(a, 0) + 1
            cls = "host-shared" if cnt and max(cnt.values()) >= 0.5 * len(ann) else "host-diverse"
        rows.append(dict(genome=g, cluster=k, n_members=len(grp), n_transcripts=len(trs), host_class=cls))
    F = pd.DataFrame(rows); F.to_csv(f"{OUT}/families_{name}_hostclass.tsv", sep="\t", index=False)
    res[name] = (s, F)
sel = pd.read_csv("docs/intron_survey/2026-12-11/introners/subset_genomes.tsv", sep="\t").set_index("LOCUSTAG").selection
lines = ["| selection | run | genomes | introns clustered | families | introns in families | frac in families | families host-diverse | host-shared | host-unknown | introns in host-diverse families |", "|---|---|---|---|---|---|---|---|---|---|---|"]
for name, (s, F) in res.items():
    s = s.assign(sel=s.genome.map(sel))
    for sv, sg in s.groupby("sel"):
        f = F[F.genome.isin(sg.genome)]
        lines.append(f"| {sv} | {name} | {len(sg)} | {sg.n_introns.sum()} | {sg.n_families.sum()} | {sg.n_introns_in_families.sum()} | {sg.n_introns_in_families.sum()/sg.n_introns.sum():.4f} | "
                     f"{(f.host_class=='host-diverse').sum()} | {(f.host_class=='host-shared').sum()} | {(f.host_class=='host-unknown').sum()} | {f[f.host_class=='host-diverse'].n_members.sum()} |")
open(f"{OUT}/introner_null_hostfilter.md", "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
