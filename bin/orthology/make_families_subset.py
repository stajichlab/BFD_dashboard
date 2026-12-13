#!/usr/bin/env python3
"""Ortholog families for a SUBSET of the species in an OrthoFinder run (tiers A, B, C as in intronfate's make_families.py).
Same rules as make_families.py, applied after each orthogroup / HOG is restricted to the subset:
single-copy means one protein per subset species; MIN and S count subset species only. Species outside the subset are ignored.
This differs from running make_families.py, which reads every species of the run. Reuses its helpers (read_fasta, proteome, split, groups).
Usage: make_families_subset.py --of Results_x --proteomes dir --species-list core_set_nonasco.tsv --min 17 --out families
"""
import argparse, csv, glob, importlib.util, os, sys
MF = "/bigdata/stajichlab/jstajich/projects/intronfate_main/scripts/make_families.py"
spec = importlib.util.spec_from_file_location("mf", MF); mf = importlib.util.module_from_spec(spec); spec.loader.exec_module(mf)

ap = argparse.ArgumentParser()
ap.add_argument("--of", required=True); ap.add_argument("--proteomes", required=True)
ap.add_argument("--species-list", required=True, help="TSV with a LOCUSTAG column")
ap.add_argument("--min", type=int, required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
keep_sp = {r["LOCUSTAG"] for r in csv.DictReader(open(a.species_list), delimiter="\t")}
S = len(keep_sp)
restrict = lambda m: {k: v for k, v in m.items() if k in keep_sp}
fams = {"A_strict": {}, "B_partial": {}, "C_hog": {}}
og_table = os.path.join(a.of, "Orthogroups", "Orthogroups.tsv")
og_multi = set()
for og, _, m0 in mf.groups(og_table, 1):
    m = restrict(m0)
    if not m: continue
    if mf.single_copy(m):
        if len(m) == S: fams["A_strict"][og] = m
        elif len(m) >= a.min: fams["B_partial"][og] = m
    else:
        og_multi.add(og)
hogs = sorted(glob.glob(os.path.join(a.of, "Phylogenetic_Hierarchical_Orthogroups", "N*.tsv")), key=lambda p: int(os.path.basename(p)[1:-4]))
done_og = set()
for p in hogs:
    found = set()
    for hog, og, m0 in mf.groups(p, 3, 0, "OG"):
        m = restrict(m0)
        if og in og_multi and og not in done_og and len(m) >= a.min and mf.single_copy(m):
            fams["C_hog"][hog] = m; found.add(og)
    done_og |= found
labels = sorted({l for t in fams.values() for m in t.values() for l in m})
prot = {l: mf.read_fasta(mf.proteome(a.proteomes, l)) for l in labels}
rows = []; dropped_stop = 0
for tier, table in fams.items():
    tdir = os.path.join(a.out, tier); os.makedirs(os.path.join(tdir, "families"), exist_ok=True)
    n_fam = n_seq = 0; per = {}
    with open(os.path.join(tdir, "taxon_map.tsv"), "w") as tm:
        for fid, m in sorted(table.items()):
            keep = []
            for lab, genes in sorted(m.items()):
                s = prot[lab].get(genes[0])
                if s is None: sys.exit(f"{genes[0]} ({lab}) is not in the proteome of {lab}")
                if "*" in s.rstrip("*"): dropped_stop += 1; continue
                keep.append((lab, genes[0], s.rstrip("*")))
            if len(keep) < a.min: continue
            with open(os.path.join(tdir, "families", f"{fid}.faa"), "w") as out:
                for lab, g, s in keep:
                    out.write(f">{g}\n{s}\n"); tm.write(f"{g}\t{lab}\n")
            n_fam += 1; n_seq += len(keep); per[len(keep)] = per.get(len(keep), 0) + 1
    rows.append((tier, n_fam, n_seq, ";".join(f"{k}:{v}" for k, v in sorted(per.items()))))
with open(os.path.join(a.out, "summary.tsv"), "w") as f:
    f.write("tier\tfamilies\tsequences\tspecies_per_family\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
print(open(os.path.join(a.out, "summary.tsv")).read(), end="")
print(f"S={S} MIN={a.min}; proteins dropped for an internal stop: {dropped_stop}")
