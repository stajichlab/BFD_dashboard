#!/usr/bin/env python3
"""Phase 1 step 8: annotate the screen results (all genes) and add artefact-check columns for the candidate hits.
Input : <res>/site_model_results.tsv.gz (07_collect.py), <ony>/ony30/aln (names, phy), <ony>/screen/og (protein fasta), BFD.duckdb
Output: <res>/og_annotation.tsv.gz  (one row per OG: reference protein, Swiss-Prot best hit, Pfam domains)
        <res>/hits_candidates.tsv   (q_M7_M8 < 0.05 or q_M1a_M2a < 0.05, with the QC columns below)
Reference protein per OG = the member from the first of these taxa that is present: F0DD1005 (Histoplasma capsulatum), F9C2A7FB (Blastomyces),
        FCEA440F (Coccidioides immitis), otherwise the first member in the alignment.
QC columns for hits: n_taxa, n_codons, mean masked codons per sequence (from 04), fraction of sequences with any mask, reference masked codons,
        BEB sites (P > 0.95) mapped to reference-protein residue numbers by matching a 5-residue gap-free window (unmapped if not unique),
        and the fraction of the alignment covered by the best Swiss-Prot hit.
Hits are CANDIDATES. This script does not test them for gene-model errors; that needs the per-hit review (README step 8).
"""
import argparse, os, re
import duckdb, pandas as pd

CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
REF_ORDER = ["F0DD1005", "F9C2A7FB", "FCEA440F"]
ap = argparse.ArgumentParser()
ap.add_argument("--res", required=True); ap.add_argument("--ony", required=True)
ap.add_argument("--db", default="/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/db/BFD.duckdb")
a = ap.parse_args()
R = pd.read_csv(f"{a.res}/site_model_results.tsv.gz", sep="\t")


def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].strip(); d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


rows = []
for og in R.OG:
    nm = [l.rstrip("\n").split("\t") for l in open(f"{a.ony}/ony30/aln/{og}.names")]
    taxa = {x[1].split("|")[0]: (x[0], x[1].split("|")[1], int(x[2])) for x in nm}
    ref = next((t for t in REF_ORDER if t in taxa), nm[0][1].split("|")[0])
    s, pid, rm = taxa[ref]
    masked = [int(x[2]) for x in nm]
    rows.append(dict(OG=og, ref_taxon=ref, ref_protein=pid, ref_row=s, ref_masked=rm,
                     mean_masked=sum(masked) / len(masked), frac_seq_masked=sum(m > 0 for m in masked) / len(masked)))
ann = pd.DataFrame(rows)
con = duckdb.connect(a.db, read_only=True); con.execute("set memory_limit='12GB'; set threads=4")
con.register("p", ann[["ref_protein"]].drop_duplicates())
sp = con.execute("""select b.protein_id ref_protein, b.entry_name sp_entry, b.protein_name sp_name, b.pident_x10/10.0 sp_pident,
                    b.qcov_x10/10.0 sp_qcov from swissprot_best b semi join p on p.ref_protein = b.protein_id""").df()
pf = con.execute("""select f.protein_id ref_protein, f.pfam_id, f.pfam_acc, f.ali_from from pfam f semi join p on p.ref_protein = f.protein_id
                    where f.domain_i_evalue < 1e-3 order by f.protein_id, f.ali_from""").df()
pfs = pf.groupby("ref_protein").apply(lambda g: ";".join(f"{x}({y.split('.')[0]})" for x, y in zip(g.pfam_id, g.pfam_acc))).rename("pfam").reset_index()
ann = ann.merge(sp, on="ref_protein", how="left").merge(pfs, on="ref_protein", how="left")
ann.to_csv(f"{a.res}/og_annotation.tsv.gz", sep="\t", index=False)
print(len(ann), "annotated;", ann.sp_entry.notna().sum(), "with a Swiss-Prot hit;", ann.pfam.notna().sum(), "with Pfam")

H = R[(R.q_M7_M8 < 0.05) | (R.q_M1a_M2a < 0.05)].merge(ann, on="OG", how="left")


def map_sites(r):
    if not isinstance(r.BEB_sites_M8, str) or not r.BEB_sites_M8: return ""
    L = open(f"{a.ony}/ony30/aln/{r.OG}.codon.phy").read().split("\n")[1:]
    row = next(x.split(None, 1)[1].strip() for x in L if x.strip() and x.split(None, 1)[0] == r.ref_row)
    cod = [row[i:i + 3] for i in range(0, len(row), 3)]
    prot = read_fa(f"{a.ony}/screen/og/{r.OG}.prot.fa")[f"{r.ref_taxon}|{r.ref_protein}"]
    out = []
    for s in r.BEB_sites_M8.split(";"):
        m = re.match(r"(\d+)([A-Z*]):([\d.]+)", s)
        if not m: continue
        j = int(m.group(1)) - 1
        w = cod[max(0, j - 2): j + 3]
        if len(w) < 5 or any(c == "---" for c in w): out.append(f"{s}->unmapped"); continue
        aa = "".join(CODON.get(c, "X") for c in w)
        k = [x.start() for x in re.finditer(re.escape(aa), prot)]
        out.append(f"{s}->{prot[k[0] + 2]}{k[0] + 3}" if len(k) == 1 else f"{s}->unmapped")
    return ";".join(out)


H["BEB_mapped"] = H.apply(map_sites, axis=1)
keep = ["OG", "n_taxa", "n_codons", "omega_M0", "tree_length_dS", "LRT_M7_M8", "p_M7_M8", "q_M7_M8", "LRT_M1a_M2a", "q_M1a_M2a", "M2a_w2", "M8_w", "M8_p1",
        "beb_n", "BEB_mapped", "ref_taxon", "ref_protein", "sp_entry", "sp_name", "sp_pident", "sp_qcov", "pfam", "ref_masked", "mean_masked",
        "frac_seq_masked", "optimizer_failure"]
H[keep].sort_values("q_M7_M8").to_csv(f"{a.res}/hits_candidates.tsv", sep="\t", index=False)
print(len(H), "candidate hits written")
