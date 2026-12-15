#!/usr/bin/env python3
"""Phase 2: codeml branch-site test (model A, Zhang et al. 2005) per gene and per foreground clade.
For each OG in --ogs: stage 1 = M0 on the trimmed alignment (branch lengths estimated, method = 1, as in 06). Then for every foreground in --fg
(name, genera, mode): mark the foreground branches (#1), run model A with omega2 free (alt) and with omega2 = 1 (null), both with branch lengths
fixed (fix_blength = 2). LRT = 2 (lnL_alt - lnL_null), 1 df, p = chi-square 1 df (conservative; the 50:50 mixture would halve it).
Foreground modes: stem = only the stem branch of the clade (same tip requirements as clade); clade = stem branch of the clade plus every branch inside it (needs >= 3 foreground tips present and the tips monophyletic in
the pruned gene tree); terminal = the terminal branch of the single genus.
Output: one row per OG x foreground in <out>/codeml_res/<list name>.tsv; raw output gzipped in <out>/codeml_out/<OG>.bs.out.txt.gz.
Usage: 13_codeml_branchsite.py --src <trimmed dir> --out <dir> --tree <species tree> --taxa <taxa_codeml.tsv> --fg <foregrounds.tsv> --ogs <list>
"""
import argparse, csv, gzip, importlib.util, math, os, re, shutil, subprocess, sys, tempfile, time
spec = importlib.util.spec_from_file_location("s06", os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "06_codeml_sites.py"))
s06 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s06)

def leaves(n): return {n.name} if not n.ch else set().union(*(leaves(c) for c in n.ch))
def find(n, target):
    if leaves(n) == target: return n
    for c in n.ch:
        r = find(c, target)
        if r: return r
    return None
def subtree_ids(n): return {id(n)} | set().union(*(subtree_ids(c) for c in n.ch)) if n.ch else {id(n)}
def write_marked(n, marked, top=True):
    s = "(" + ",".join(write_marked(c, marked, False) for c in n.ch) + ")" if n.ch else n.name
    if top: return s
    return s + f":{max(n.bl, 1e-6):.6f}" + (" #1" if id(n) in marked else "")
def chi2_sf1(x): return math.erfc(math.sqrt(max(x, 0) / 2))

CTL = """seqfile = aln.phy
treefile = tree.nwk
outfile = @OUT@
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
model = 2
NSsites = 2
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = @FO@
omega = @OM@
getSE = 0
RateAncestor = 0
Small_Diff = 5e-7
cleandata = 0
fix_blength = 2
method = 1
"""
TB = 3600
COLS = ["OG", "fg", "n_taxa", "n_fg_tips", "n_codons", "lnL_alt", "lnL_null", "LRT", "p", "p0", "p1", "p2a", "p2b", "w0_bg", "w2_fg", "BEB_fg_sites", "seconds", "status"]

def run(tmp, tag, fo, om, tout):
    open(f"{tmp}/{tag}.ctl", "w").write(CTL.replace("@OUT@", f"{tag}.out").replace("@FO@", str(fo)).replace("@OM@", str(om)))
    try: subprocess.run(["codeml", f"{tag}.ctl"], cwd=tmp, capture_output=True, text=True, timeout=tout)
    except subprocess.TimeoutExpired: return None
    return open(f"{tmp}/{tag}.out").read() if os.path.exists(f"{tmp}/{tag}.out") else ""

def lnl(t): 
    m = re.findall(r"lnL\(ntime:\s*\d+\s+np:\s*\d+\):\s+(-?[\d.]+)", t or "")
    return float(m[0]) if m else None

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("src", "out", "tree", "taxa", "fg", "ogs"): ap.add_argument("--" + k, required=True)
    a = ap.parse_args()
    fgs = list(csv.DictReader(open(a.fg), delimiter="\t"))
    g2l = {}
    for r in csv.DictReader(open(a.taxa), delimiter="\t"): g2l[r["GENUS"]] = r["LOCUSTAG"]
    tree_txt = open(a.tree).read().strip().rstrip(";")
    os.makedirs(f"{a.out}/codeml_out", exist_ok=True); os.makedirs(f"{a.out}/codeml_res", exist_ok=True)
    res_f = f"{a.out}/codeml_res/{os.path.basename(a.ogs)}.tsv"
    done = set()
    if os.path.exists(res_f): done = {tuple(l.split("\t")[:2]) for l in open(res_f)}
    out = open(res_f, "a")
    if not done: out.write("\t".join(COLS) + "\n")
    for og in [l.strip() for l in open(a.ogs) if l.strip()]:
        if all((og, f["name"]) in done for f in fgs): continue
        f_aln = f"{a.src}/aln/{og}.codon.phy"
        if not os.path.exists(f_aln):
            for f in fgs: out.write("\t".join([og, f["name"]] + [""] * (len(COLS) - 3) + ["no alignment"]) + "\n")
            out.flush(); continue
        tax = {x[0]: x[1].split("|")[0] for x in (l.rstrip("\n").split("\t") for l in open(f"{a.src}/aln/{og}.names"))}
        root = s06.prune(s06.parse(tree_txt), set(tax.values()))
        if len(root.ch) == 2:
            x, y = root.ch
            if y.ch: y.bl += x.bl; root.ch = y.ch + [x]
        inv = {t: s for s, t in tax.items()}
        raw = []
        with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
            shutil.copy(f_aln, f"{tmp}/aln.phy"); nc = int(open(f_aln).readline().split()[1]) // 3
            open(f"{tmp}/tree.nwk", "w").write(s06.write(root, inv) + ";\n")
            open(f"{tmp}/c1.ctl", "w").write(s06.CTL1.replace("outfile = out.txt", "outfile = out1.txt"))
            try: subprocess.run(["codeml", "c1.ctl"], cwd=tmp, capture_output=True, text=True, timeout=s06.T1)
            except subprocess.TimeoutExpired: pass
            txt1 = open(f"{tmp}/out1.txt").read() if os.path.exists(f"{tmp}/out1.txt") else ""
            m = re.search(r"tree length =\s+[\d.]+\n\n(?:\(.*\);\n\n)?(\(.*s\d{3}:.*\);)", txt1)
            for f in fgs:
                if (og, f["name"]) in done: continue
                r = dict(OG=og, fg=f["name"], n_taxa=len(tax), n_codons=nc)
                if not m: r["status"] = "stage 1 failed"
                else:
                    t = s06.parse(m.group(1).replace(" ", "").rstrip(";"))
                    want = {inv[g2l[g]] for g in f["genera"].split(",") if g in g2l and g2l[g] in inv}
                    r["n_fg_tips"] = len(want)
                    need = 1 if f["mode"] == "terminal" else 3
                    node = find(t, want) if len(want) >= need else None
                    if len(want) < need: r["status"] = "too few foreground tips"
                    elif node is None: r["status"] = "foreground not monophyletic in pruned tree"
                    else:
                        open(f"{tmp}/tree.nwk", "w").write(write_marked(t, {id(node)} if f["mode"] == "stem" else subtree_ids(node)) + ";\n")
                        t0 = time.time(); alt = run(tmp, f"alt_{f['name']}", 0, 1.5, TB); nul = run(tmp, f"nul_{f['name']}", 1, 1, TB)
                        r["seconds"] = round(time.time() - t0)
                        raw.append(f"##{f['name']} ALT\n{alt or ''}\n##{f['name']} NULL\n{nul or ''}\n")
                        r["lnL_alt"], r["lnL_null"] = lnl(alt), lnl(nul)
                        if alt is None or nul is None: r["status"] = "timeout"
                        elif r["lnL_alt"] is None or r["lnL_null"] is None: r["status"] = "incomplete"
                        else:
                            r["status"] = "ok"; r["LRT"] = max(2 * (r["lnL_alt"] - r["lnL_null"]), 0); r["p"] = chi2_sf1(r["LRT"])
                            pp = re.search(r"proportion\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", alt)
                            if pp: r["p0"], r["p1"], r["p2a"], r["p2b"] = pp.groups()
                            bw = re.search(r"background w\s+([\d.]+)", alt); fw = re.search(r"foreground w\s+[\d.]+\s+[\d.]+\s+([\d.]+)", alt)
                            if bw: r["w0_bg"] = bw.group(1)
                            if fw: r["w2_fg"] = fw.group(1)
                            sites = []
                            b = alt.split("Positive sites for foreground lineages")
                            if len(b) > 1:
                                for l in b[1].split("\n")[1:]:
                                    mm = re.match(r"\s+(\d+)\s+(\S)\s+([\d.]+)", l)
                                    if mm and float(mm.group(3)) > 0.95: sites.append(f"{mm.group(1)}{mm.group(2)}:{mm.group(3)}")
                                    elif not l.strip() and sites: break
                            r["BEB_fg_sites"] = ";".join(sites)
                out.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n"); out.flush()
        if raw:
            with gzip.open(f"{a.out}/codeml_out/{og}.bs.out.txt.gz", "wt") as g: g.write("\n".join(raw))
