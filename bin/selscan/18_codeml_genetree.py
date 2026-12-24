#!/usr/bin/env python3
"""Phase 3: codeml site models (M0 then M1a/M2a/M7/M8, same two-stage scheme as 06) on orthogroups with paralogs, using a per-gene tree.
Per OG: translate the codon alignment, build a protein tree with FastTree (-lg), unroot (trifurcation), then run 06's stages.
Why a gene tree: a multi-copy orthogroup has no species-tree topology. The M7-M8 and M1a-M2a tests are pervasive-selection tests and use the whole gene tree.
Usage: 18_codeml_genetree.py --dir <secretome dir> --ogs <list>   (needs <dir>/aln/<OG>.codon.phy and .names; module fasttree and paml)
"""
import argparse, gzip, importlib.util, os, re, shutil, subprocess, sys, tempfile, time
spec = importlib.util.spec_from_file_location("s06", os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "06_codeml_sites.py"))
s06 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s06)
CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
ap = argparse.ArgumentParser(); ap.add_argument("--dir", required=True); ap.add_argument("--ogs", required=True); a = ap.parse_args()
os.makedirs(f"{a.dir}/codeml_out", exist_ok=True); os.makedirs(f"{a.dir}/codeml_res", exist_ok=True); os.makedirs(f"{a.dir}/trees", exist_ok=True)
res_f = f"{a.dir}/codeml_res/{os.path.basename(a.ogs)}.tsv"
done = {l.split("\t")[0] for l in open(res_f)} if os.path.exists(res_f) else set()
out = open(res_f, "a")
if not done: out.write("\t".join(s06.COLS) + "\n")
for og in [l.strip() for l in open(a.ogs) if l.strip()]:
    if og in done: continue
    f_aln = f"{a.dir}/aln/{og}.codon.phy"
    if not os.path.exists(f_aln):
        out.write("\t".join([og] + [""] * (len(s06.COLS) - 2) + ["no alignment"]) + "\n"); out.flush(); continue
    L = [x.split(None, 1) for x in open(f_aln).read().split("\n")[1:] if x.strip()]
    r = dict(OG=og, n_taxa=len(L), n_codons=len(L[0][1].strip()) // 3)
    with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
        shutil.copy(f_aln, f"{tmp}/aln.phy")
        with open(f"{tmp}/p.fa", "w") as g:
            for k, s in L:
                s = s.strip(); g.write(f">{k}\n" + "".join(CODON.get(s[i:i + 3], "X") if s[i:i + 3] != "---" else "-" for i in range(0, len(s), 3)) + "\n")
        p = subprocess.run(["FastTree", "-lg", "-quiet", f"{tmp}/p.fa"], capture_output=True, text=True)
        if p.returncode or not p.stdout.strip().endswith(";"):
            r["status"] = "fasttree failed"; out.write("\t".join(str(r.get(c, "")) for c in s06.COLS) + "\n"); out.flush(); continue
        root = s06.parse(p.stdout.strip().rstrip(";"))
        if len(root.ch) == 2:
            x, y = root.ch
            if y.ch: y.bl += x.bl; root.ch = y.ch + [x]
            elif x.ch: x.bl += y.bl; root.ch = x.ch + [y]
        ident = {k: k for k, _ in L}
        tree = s06.write(root, ident) + ";\n"
        open(f"{tmp}/tree.nwk", "w").write(tree)
        open(f"{a.dir}/trees/{og}.fasttree.nwk", "w").write(tree)
        t0 = time.time()
        open(f"{tmp}/c1.ctl", "w").write(s06.CTL1.replace("outfile = out.txt", "outfile = out1.txt"))
        try: p1 = subprocess.run(["codeml", "c1.ctl"], cwd=tmp, capture_output=True, text=True, timeout=s06.T1)
        except subprocess.TimeoutExpired: p1 = None
        txt1 = open(f"{tmp}/out1.txt").read() if os.path.exists(f"{tmp}/out1.txt") else ""
        m = re.search(r"tree length =\s+[\d.]+\n\n(?:\(.*\);\n\n)?(\(.*s\d{3}:.*\);)", txt1)
        if not m: r["status"] = "timeout stage 1" if p1 is None else "codeml stage 1 failed"
        else:
            open(f"{tmp}/tree.nwk", "w").write(m.group(1) + "\n")
            open(f"{tmp}/c2.ctl", "w").write(s06.CTL2.replace("outfile = out.txt", "outfile = out2.txt"))
            try: p2 = subprocess.run(["codeml", "c2.ctl"], cwd=tmp, capture_output=True, text=True, timeout=s06.T2)
            except subprocess.TimeoutExpired: p2 = None
            txt2 = open(f"{tmp}/out2.txt").read() if os.path.exists(f"{tmp}/out2.txt") else ""
            r["seconds"] = round(time.time() - t0)
            with gzip.open(f"{a.dir}/codeml_out/{og}.out.txt.gz", "wt") as g: g.write(txt1 + "\n" + txt2)
            r.update(s06.parse_out(txt1, txt2)); r["status"] = ("ok" if "lnL8" in r else "incomplete") if p2 is not None else "timeout stage 2"
    out.write("\t".join(str(r.get(c, "")) for c in s06.COLS) + "\n"); out.flush()
