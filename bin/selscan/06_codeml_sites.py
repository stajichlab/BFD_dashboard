#!/usr/bin/env python3
"""Phase 1 step 6: codeml site models per orthogroup on a fixed species tree.

For each OG in --ogs (needs <dir>/aln/<OG>.codon.phy and .names): prune the species tree to the taxa present, relabel the tips
s000..., unroot (trifurcation), write a control file and run ONE codeml run with NSsites = 0 1 2 7 8
(M0 one ratio; M1a nearly neutral; M2a positive selection; M7 beta; M8 beta&omega>1), CodonFreq F3x4, ncatG 10, cleandata 0.\nTwo stages for speed: M0 estimates the branch lengths; M1a, M2a, M7 and M8 then run with those branch lengths fixed (fix_blength = 2).
Gaps and masked codons are treated as missing data. The topology is fixed (species tree). Free branch lengths under every model took over 1 h per gene in a benchmark. method = 1 (branch-by-branch update) gave the same M0 lnL as method = 0 (-28898.695 vs -28898.699, OG0001924, 30 taxa) in 1.5 min instead of about 29 min.
Results per OG: lnL and np for every model, M0 omega and tree length, M2a (p2, omega2), M8 (p1, omega_s), LRTs
M1a-M2a (2 df) and M7-M8 (2 df), BEB sites with P > 0.95 under M8.  Raw out.txt is kept compressed in <dir>/codeml_out/.
Usage: 06_codeml_sites.py --dir <analysis dir> --tree <species tree newick> --ogs <list file>
"""
import argparse, gzip, math, os, re, shutil, subprocess, tempfile, time


class N:
    def __init__(s): s.ch = []; s.name = None; s.bl = 0.0


def parse(txt):
    pos = 0
    def node():
        nonlocal pos
        n = N()
        if txt[pos] == "(":
            pos += 1
            while True:
                n.ch.append(node())
                if txt[pos] == ",": pos += 1; continue
                if txt[pos] == ")": pos += 1; break
            m = re.match(r"[^:,();]*", txt[pos:]); pos += m.end()
        else:
            m = re.match(r"[^:,();]+", txt[pos:]); n.name = m.group(0); pos += m.end()
        if pos < len(txt) and txt[pos] == ":":
            m = re.match(r":([0-9.eE+-]+)", txt[pos:]); n.bl = float(m.group(1)); pos += m.end()
        return n
    return node()


def prune(n, keep):
    if not n.ch: return n if n.name in keep else None
    ch = [c for c in (prune(c, keep) for c in n.ch) if c]
    if not ch: return None
    if len(ch) == 1:
        c = ch[0]; c.bl += n.bl; return c
    n.ch = ch; return n


def write(n, rename, top=True):
    s = "(" + ",".join(write(c, rename, False) for c in n.ch) + ")" if n.ch else rename[n.name]
    return s if top else s + f":{max(n.bl, 1e-6):.6f}"


def chi2_sf2(x):            # chi-square survival function, 2 df: exp(-x/2)
    return math.exp(-max(x, 0) / 2)


def parse_out(txt1, txt2):
    """txt1 = M0 run (free branch lengths); txt2 = NSsites 1 2 7 8 run (branch lengths fixed)."""
    r = {}
    m0 = re.findall(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s+(-?[\d.]+)", txt1)
    if m0: r["np0"] = int(m0[0][0]); r["lnL0"] = float(m0[0][1])
    w = re.search(r"omega \(dN/dS\) =\s+([\d.]+)", txt1); tl = re.search(r"tree length =\s+([\d.]+)", txt1)
    ds = re.search(r"tree length for dS:\s+([\d.]+)", txt1)
    r["omega_M0"] = float(w.group(1)) if w else None; r["tree_length"] = float(tl.group(1)) if tl else None
    r["tree_length_dS"] = float(ds.group(1)) if ds else None
    parts = re.split(r"\nNSsites Model (\d+):", "\n" + txt2)
    sec = {int(parts[i]): parts[i + 1] for i in range(1, len(parts), 2)}
    for m in (1, 2, 7, 8):
        mm = re.findall(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s+(-?[\d.]+)", sec.get(m, ""))
        if mm: r[f"np{m}"] = int(mm[0][0]); r[f"lnL{m}"] = float(mm[0][1])
    if 2 in sec:
        m2 = re.search(r"\np:\s+([\d. ]+)\nw:\s+([\d. ]+)", sec[2])
        if m2:
            p = m2.group(1).split(); w2 = m2.group(2).split(); r["M2a_p2"] = float(p[2]); r["M2a_w2"] = float(w2[2])
    if 8 in sec:
        m8 = re.search(r"p0 =\s*([\d.]+)\s+p =\s*([\d.]+)\s+q =\s*([\d.]+)\s*\n\s*\(p1 =\s*([\d.]+)\)\s+w =\s*([\d.]+)", sec[8])
        if m8: r["M8_p1"] = float(m8.group(4)); r["M8_w"] = float(m8.group(5))
        b = sec[8].split("Bayes Empirical Bayes (BEB) analysis")
        sites = []
        if len(b) > 1:
            for l in b[1].split("\n"):
                m = re.match(r"\s+(\d+)\s+(\S)\s+([\d.]+)(\*+)?", l)
                if m and float(m.group(3)) > 0.95: sites.append(f"{m.group(1)}{m.group(2)}:{m.group(3)}")
        r["BEB_sites_M8"] = ";".join(sites)
    if "lnL1" in r and "lnL2" in r:
        r["LRT_M1a_M2a"] = 2 * (r["lnL2"] - r["lnL1"]); r["p_M1a_M2a"] = chi2_sf2(r["LRT_M1a_M2a"])
    if "lnL7" in r and "lnL8" in r:
        r["LRT_M7_M8"] = 2 * (r["lnL8"] - r["lnL7"]); r["p_M7_M8"] = chi2_sf2(r["LRT_M7_M8"])
    return r


CTL_T = """seqfile = aln.phy
treefile = tree.nwk
outfile = out.txt
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
model = 0
NSsites = @NS@
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = 0.4
ncatG = 10
getSE = 0
RateAncestor = 0
Small_Diff = 5e-7
cleandata = 0
fix_blength = @FB@
method = 1
"""
CTL1 = CTL_T.replace("@NS@", "0").replace("@FB@", "0")
CTL2 = CTL_T.replace("@NS@", "1 2 7 8").replace("@FB@", "2")

T1, T2 = 3 * 3600, 2 * 3600   # seconds: M0 stage, site-model stage. Median gene needs 2 min and 20 min; some stage-2 runs did not converge in > 9 h.
COLS = ["OG", "n_taxa", "n_codons", "tree_length", "tree_length_dS", "omega_M0", "lnL0", "lnL1", "lnL2", "lnL7", "lnL8", "np1", "np2", "np7", "np8",
        "M2a_p2", "M2a_w2", "M8_p1", "M8_w", "LRT_M1a_M2a", "p_M1a_M2a", "LRT_M7_M8", "p_M7_M8", "BEB_sites_M8", "seconds", "status"]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True); ap.add_argument("--tree", required=True); ap.add_argument("--ogs", required=True)
    a = ap.parse_args()
    tree_txt = open(a.tree).read().strip().rstrip(";")
    os.makedirs(f"{a.dir}/codeml_out", exist_ok=True); os.makedirs(f"{a.dir}/codeml_res", exist_ok=True)
    ogs = [l.strip() for l in open(a.ogs) if l.strip()]
    res_f = f"{a.dir}/codeml_res/{os.path.basename(a.ogs)}.tsv"
    done = set()
    if os.path.exists(res_f): done = {l.split("\t")[0] for l in open(res_f)}
    out = open(res_f, "a")
    if not done: out.write("\t".join(COLS) + "\n")
    for og in ogs:
        if og in done: continue
        f_aln, f_nm = f"{a.dir}/aln/{og}.codon.phy", f"{a.dir}/aln/{og}.names"
        if not os.path.exists(f_aln):
            out.write("\t".join([og] + [""] * (len(COLS) - 2) + ["no alignment"]) + "\n"); out.flush(); continue
        nm = [l.rstrip("\n").split("\t") for l in open(f_nm)]
        tax = {x[0]: x[1].split("|")[0] for x in nm}
        root = prune(parse(tree_txt), set(tax.values()))
        if len(root.ch) == 2:
            x, y = root.ch
            if y.ch: y.bl += x.bl; root.ch = y.ch + [x]
        inv = {t: s for s, t in tax.items()}
        r = dict(OG=og, n_taxa=len(tax))
        with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
            shutil.copy(f_aln, f"{tmp}/aln.phy")
            open(f"{tmp}/tree.nwk", "w").write(write(root, inv) + ";\n")
            r["n_codons"] = int(open(f_aln).readline().split()[1]) // 3
            t0 = time.time()
            # stage 1: M0, branch lengths estimated
            open(f"{tmp}/c1.ctl", "w").write(CTL1.replace("outfile = out.txt", "outfile = out1.txt"))
            try: p = subprocess.run(["codeml", "c1.ctl"], cwd=tmp, capture_output=True, text=True, timeout=T1)
            except subprocess.TimeoutExpired: p = None
            txt1 = open(f"{tmp}/out1.txt").read() if os.path.exists(f"{tmp}/out1.txt") else ""
            m = re.search(r"tree length =\s+[\d.]+\n\n(?:\(.*\);\n\n)?(\(.*s\d{3}:.*\);)", txt1)
            if not m:
                r["status"] = "timeout stage 1" if p is None else "codeml stage 1 failed: " + (p.stderr or p.stdout or txt1)[-80:].replace("\n", " ")
            else:
                open(f"{tmp}/tree.nwk", "w").write(m.group(1) + "\n")
                open(f"{tmp}/c2.ctl", "w").write(CTL2.replace("outfile = out.txt", "outfile = out2.txt"))
                try: p = subprocess.run(["codeml", "c2.ctl"], cwd=tmp, capture_output=True, text=True, timeout=T2)
                except subprocess.TimeoutExpired: p = None
                txt2 = open(f"{tmp}/out2.txt").read() if os.path.exists(f"{tmp}/out2.txt") else ""
                r["seconds"] = round(time.time() - t0)
                with gzip.open(f"{a.dir}/codeml_out/{og}.out.txt.gz", "wt") as g: g.write(txt1 + "\n" + txt2)
                r.update(parse_out(txt1, txt2)); r["status"] = ("ok" if "lnL8" in r else "incomplete") if p is not None else "timeout stage 2"
        out.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n"); out.flush()
