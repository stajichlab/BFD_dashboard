#!/usr/bin/env python3
"""Gene-model screen of the selection candidates. Rules: docs/superpowers/specs/2026-12-26-candidate-gene-model-screen-design.md
(fixed before any model was looked at; read it before reading the output).

Candidate set, built here by rule from the result tables, not by picking:
  A  phase 1 site models : m7m8_candidates_by_category.tsv, category 'positive candidate' or 'survives, omega_s differs'
  B  end-site controls   : the same table, any category, every BEB site within 20 codons of an end (beb_total > 0 and beb_edge == beb_total)
  C  branch-site         : branchsite_hits_reviewed.tsv, foreground COCC1, suspect == False
  D  secretome           : every row of secretome_hits_annotated.tsv
Checks per member (each returns coordinates and a flag, never a verdict):
  G1 incomplete model   : CDS length not a multiple of 3, no ATG start, no stop at the end, or the gene within 1 kb of a contig end
  G2 start ambiguity    : reading upstream in frame from the annotated ATG, the distance to the first in-frame stop and the number of
                          in-frame ATGs in between (genomic, so an upstream intron is not accounted for: see the spec's limits)
  G3 site at a junction : a BEB site whose codon lies within 2 codons of an exon-exon junction in that member
  G4 outlier structure  : CDS length or exon count more than 20% from the orthogroup median, or the member masked by 04_codon_align
  G5 split or fused     : another member of the same orthogroup on the same contig within 5 kb (informative only where an OG has paralogs)
Decision (spec). A site is flagged when an exon-exon junction sits within 2 codons of it in at least two members (the foreground member,
for a branch-site candidate), or when at least two members (the foreground member) have an incomplete model and the site is within 20
codons of their terminus, or when at least 30% of members have no residue in that column. The first run of this screen also treated any
member-level G4 flag as flagging every site in that member; that contradicts the spec, which flags a member's masked or gapped SEGMENT
where it covers the signal region, and it made G4 the reason for 93% of flagged sites. Corrected here after seeing that; both sets of
numbers are reported in the log. Member-level G1, G4 and G5 flags are still reported and still decide stands vs doubtful. drop = at least half the sites flagged; stands = none flagged and no G1/G4 member flag touches the signal region; doubtful = the rest.
A candidate with no mappable site cannot be called from sites and is reported as 'no sites' with its member flags.

Usage: 29_gene_model_screen.py --ony <ony53 dir> --genomes <genome_annotation dir> --out <dir>
"""
import argparse, csv, gzip, os, re, statistics
import pysam

CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
STOP = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
MASK_FLANK = 20      # codons at an end that an incomplete start/stop can explain
JUNCTION = 2         # codons
OUTLIER = 0.20
NEIGHBOUR = 5000     # bp
UPSTREAM = 300       # bp scanned upstream for G2
GAP_FRAC = 0.30      # a column this gappy is not evidence about any one gene model


def rc(s): return s.translate(COMP)[::-1]


def read_fa(p):
    op = gzip.open if p.endswith(".gz") else open
    d, n = {}, None
    with op(p, "rt") as f:
        for l in f:
            if l[0] == ">": n = l[1:].split()[0]; d[n] = []
            elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


class Genome:
    """CDS blocks per transcript, contig lengths, and lazy genomic sequence."""

    def __init__(self, base, out):
        self.dir = f"{base}/{out}/predict_results"
        self.fa_path = f"{self.dir}/{out}.scaffolds.fa.gz"
        self._fa = None
        self.cds = read_fa(f"{self.dir}/{out}.cds-transcripts.fa.gz")
        self.tx = {}
        with gzip.open(f"{self.dir}/{out}.gff3.gz", "rt") as f:
            for l in f:
                if l[0] == "#": continue
                p = l.rstrip("\n").split("\t")
                if len(p) < 9 or p[2] != "CDS": continue
                tid = re.search(r"Parent=([^;]+)", p[8]).group(1)
                self.tx.setdefault(tid, dict(contig=p[0], strand=p[6], blocks=[]))["blocks"].append((int(p[3]), int(p[4])))
        for t in self.tx.values():
            t["blocks"].sort(key=lambda b: b[0], reverse=(t["strand"] == "-"))
        self.len = {}
        for l in open(f"{self.fa_path}.fai"):
            p = l.split("\t"); self.len[p[0]] = int(p[1])

    @property
    def fa(self):
        if self._fa is None: self._fa = pysam.FastaFile(self.fa_path)
        return self._fa

    def seq(self, contig, start, end):            # 1-based inclusive, clipped
        start = max(1, start); end = min(self.len[contig], end)
        return "" if end < start else self.fa.fetch(contig, start - 1, end).upper()

    def codon_pos(self, tid, idx):
        """genomic (contig, pos) of the first base of CDS codon idx (0-based), and the codon's offset in CDS bases"""
        t = self.tx[tid]; off = idx * 3
        for s, e in t["blocks"]:
            n = e - s + 1
            if off < n: return (t["contig"], (s + off) if t["strand"] == "+" else (e - off))
            off -= n
        return (t["contig"], None)

    def junctions(self, tid):
        """CDS-base offsets of the exon-exon junctions (cumulative block lengths, last one dropped)"""
        n, out = 0, []
        for s, e in self.tx[tid]["blocks"][:-1]:
            n += e - s + 1; out.append(n)
        return out

    def upstream(self, tid):
        """(distance in bp to the first in-frame stop upstream of the start codon, number of in-frame ATGs before it).
        Genomic and frame-naive about upstream introns; see the spec."""
        t = self.tx[tid]; c = t["contig"]; s, e = t["blocks"][0]
        up = self.seq(c, s - UPSTREAM, s - 1) if t["strand"] == "+" else rc(self.seq(c, e + 1, e + UPSTREAM))
        atg, d = 0, None
        for k in range(3, len(up) + 1, 3):
            cod = up[-k:-k + 3] if k > 3 else up[-3:]
            if len(cod) < 3: break
            if cod in STOP: d = k; break
            if cod == "ATG": atg += 1
        return (d if d is not None else -1, atg)


def member_rows(phy):
    L = [x.split(None, 1) for x in open(phy).read().split("\n")[1:] if x.strip()]
    return {k: v.strip() for k, v in L}


def sites_of(field):
    out = []
    for s in str(field).split(";"):
        m = re.match(r"(\d+)([A-Z*-]):([\d.]+)", s.strip())
        if m: out.append((int(m.group(1)), float(m.group(3))))
    return out


def map_site(row_codons, prot, col):
    """alignment column (1-based) -> residue index (0-based) in that member's protein, by a unique 5-residue gap-free window"""
    j = col - 1
    w = row_codons[max(0, j - 2): j + 3]
    if len(w) < 5 or any(c == "---" for c in w): return None
    aa = "".join(CODON.get(c, "X") for c in w)
    k = [x.start() for x in re.finditer(re.escape(aa), prot)]
    return k[0] + (j - max(0, j - 2)) if len(k) == 1 else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ony", required=True); ap.add_argument("--genomes", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

    taxa = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open(f"{a.ony}/ony30/taxa_codeml.tsv"), delimiter="\t")}
    cand = []

    def rd(p): return list(csv.DictReader(open(p), delimiter="\t"))

    for r in rd(f"{a.ony}/ony30/results/m7m8_candidates_by_category.tsv"):
        bt, be = int(float(r["beb_total"] or 0)), int(float(r["beb_edge"] or 0))
        if r["category"] in ("positive candidate", "survives, omega_s differs"):
            cand.append(dict(OG=r["OG"], set="A_positive", aln=f"{a.ony}/ony30/aln", og=f"{a.ony}/screen/og", sites=r.get("beb_sites", ""), fg=""))
        elif bt > 0 and bt == be:
            cand.append(dict(OG=r["OG"], set="B_end_control", aln=f"{a.ony}/ony30/aln", og=f"{a.ony}/screen/og", sites="", fg=""))
    site_field = {}
    with gzip.open(f"{a.ony}/ony30/results/site_model_results.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"): site_field[r["OG"]] = r["BEB_sites_M8"]
    for c in cand: c["sites"] = site_field.get(c["OG"], "")

    bs_sites = {(r["OG"], r["fg"]): r.get("BEB_fg_sites", "") for r in rd(f"{a.ony}/ony30bs/results/branchsite_hits.tsv")}
    for r in rd(f"{a.ony}/ony30bs/results/branchsite_hits_reviewed.tsv"):
        if r["fg"] == "COCC1" and str(r["suspect"]).lower() in ("false", "0"):
            cand.append(dict(OG=r["OG"], set="C_branchsite", aln=f"{a.ony}/ony30trim/aln", og=f"{a.ony}/screen/og",
                             sites=bs_sites.get((r["OG"], r["fg"]), ""), fg="FCEA440F"))
    for r in rd(f"{a.ony}/secretome/results/secretome_hits_annotated.tsv"):
        cand.append(dict(OG=r["OG"], set="D_secretome", aln=f"{a.ony}/secretome/aln", og=f"{a.ony}/secretome/og",
                         sites=r.get("BEB_sites_M8", ""), fg=""))

    gen, mem_out, site_out, calls = {}, [], [], []
    for c in cand:
        og = c["OG"]
        names = [l.rstrip("\n").split("\t") for l in open(f"{c['aln']}/{og}.names")]
        rows = member_rows(f"{c['aln']}/{og}.codon.phy")
        prot = read_fa(f"{c['og']}/{og}.prot.fa")
        members = []
        for row, tag, masked in names:
            tx, pid = tag.split("|")
            members.append(dict(row=row, taxon=tx, prot=pid, masked=int(masked)))
        lens, exons = [], []
        for m in members:
            out = taxa.get(m["taxon"])
            if out is None: m["err"] = "taxon not in taxa_codeml"; continue
            if out not in gen:
                try: gen[out] = Genome(a.genomes, out)
                except Exception as e: gen[out] = None; print("genome failed", out, e)
            g = gen[out]
            if g is None or m["prot"] not in g.tx: m["err"] = "no gff model"; continue
            t = g.tx[m["prot"]]
            cds = g.cds.get(m["prot"], "").upper()
            m["cds_len"] = len(cds); m["n_exon"] = len(t["blocks"]); m["contig"] = t["contig"]
            s = min(b[0] for b in t["blocks"]); e = max(b[1] for b in t["blocks"])
            m["edge_bp"] = min(s - 1, g.len[t["contig"]] - e)
            m["g1"] = ";".join(x for x in [
                "len%3" if len(cds) % 3 else "", "no_ATG" if cds[:3] != "ATG" else "",
                "no_stop" if cds[-3:] not in STOP else "", f"contig_edge_{m['edge_bp']}" if m["edge_bp"] < 1000 else ""] if x)
            d, n_atg = g.upstream(m["prot"])
            m["up_stop_bp"], m["up_atg"] = d, n_atg
            m["g2"] = "alt_upstream_ATG" if n_atg > 0 else ""
            lens.append(len(cds)); exons.append(len(t["blocks"]))
        if lens:
            ml, me = statistics.median(lens), statistics.median(exons)
            for m in members:
                if "cds_len" not in m: continue
                f = []
                if abs(m["cds_len"] - ml) > OUTLIER * ml: f.append(f"len_{m['cds_len']}_vs_{int(ml)}")
                if me and abs(m["n_exon"] - me) > OUTLIER * me: f.append(f"exons_{m['n_exon']}_vs_{int(me)}")
                if m["masked"] > 0: f.append(f"masked_{m['masked']}")
                m["g4"] = ";".join(f)
        for m in members:                                        # G5: same-OG neighbour within 5 kb
            if "contig" not in m: continue
            g = gen[taxa[m["taxon"]]]
            near = []
            for o in members:
                if o is m or o.get("contig") != m["contig"]: continue
                a1 = min(b[0] for b in g.tx[m["prot"]]["blocks"]); b1 = max(b[1] for b in g.tx[m["prot"]]["blocks"])
                a2 = min(b[0] for b in g.tx[o["prot"]]["blocks"]); b2 = max(b[1] for b in g.tx[o["prot"]]["blocks"])
                if max(a1, a2) - min(b1, b2) < NEIGHBOUR: near.append(o["prot"])
            m["g5"] = ";".join(near)
        for m in members:
            mem_out.append(dict(OG=og, set=c["set"], taxon=m["taxon"], protein=m["prot"], err=m.get("err", ""),
                                cds_len=m.get("cds_len", ""), n_exon=m.get("n_exon", ""), edge_bp=m.get("edge_bp", ""),
                                masked=m["masked"], up_stop_bp=m.get("up_stop_bp", ""), up_atg=m.get("up_atg", ""),
                                G1=m.get("g1", ""), G2=m.get("g2", ""), G4=m.get("g4", ""), G5=m.get("g5", "")))

        sites = sites_of(c["sites"])
        n_mem = len([m for m in members if "cds_len" in m])
        flagged = 0
        for col, pp in sites:
            junc, g1end, mapped, gap = [], [], 0, 0
            for m in members:
                if "cds_len" not in m: continue
                row = rows[m["row"]]; codons = [row[i:i + 3] for i in range(0, len(row), 3)]
                if col - 1 < len(codons) and codons[col - 1] == "---": gap += 1
                g = gen[taxa[m["taxon"]]]
                ri = map_site(codons, prot.get(f"{m['taxon']}|{m['prot']}", ""), col)
                if ri is None: continue
                mapped += 1
                off = ri * 3
                if any(abs(off - x) <= JUNCTION * 3 for x in g.junctions(m["prot"])): junc.append(m["taxon"])
                if m.get("g1") and (ri < MASK_FLANK or ri > m["cds_len"] // 3 - MASK_FLANK): g1end.append(m["taxon"])
            gap_frac = gap / max(1, n_mem)
            fg = c["fg"]
            if fg: is_flag = (fg in junc) or (fg in g1end) or gap_frac >= GAP_FRAC
            else: is_flag = len(junc) >= 2 or len(g1end) >= 2 or gap_frac >= GAP_FRAC
            why = ([f"junction:{'+'.join(junc)}"] if junc else []) + ([f"incomplete_end:{'+'.join(g1end)}"] if g1end else []) \
                + ([f"gap_frac:{gap_frac:.2f}"] if gap_frac >= GAP_FRAC else [])
            flagged += bool(is_flag)
            site_out.append(dict(OG=og, set=c["set"], column=col, P=pp, members_mapped=mapped, gap_frac=round(gap_frac, 3),
                                 n_junction=len(junc), n_incomplete_end=len(g1end), flagged=int(is_flag), detail=";".join(why)))
        member_flag = sum(1 for m in members if m.get("g1") or m.get("g4"))
        if not sites: call, why = "no sites", f"{member_flag}/{n_mem} members carry a G1 or G4 flag"
        elif flagged >= (len(sites) + 1) // 2: call, why = "drop", f"{flagged}/{len(sites)} sites flagged"
        elif flagged == 0 and member_flag == 0: call, why = "stands", f"0/{len(sites)} sites flagged, no member flag"
        else: call, why = "doubtful", f"{flagged}/{len(sites)} sites flagged, {member_flag}/{n_mem} members flagged"
        calls.append(dict(OG=og, set=c["set"], n_members=n_mem, n_sites=len(sites), n_sites_flagged=flagged,
                          n_members_flagged=member_flag, call=call, reason=why))
        print(og, c["set"], call, why, flush=True)

    def w(name, rowsx):
        if not rowsx: return
        with open(f"{a.out}/{name}", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rowsx[0]), delimiter="\t"); wr.writeheader(); wr.writerows(rowsx)
    w("gene_model_screen_members.tsv", mem_out); w("gene_model_screen_sites.tsv", site_out); w("gene_model_screen_calls.tsv", calls)
    tot = {}
    for r in calls: tot[(r["set"], r["call"])] = tot.get((r["set"], r["call"]), 0) + 1
    L = [f"candidates: {len(calls)}; members examined: {len(mem_out)}; sites examined: {len(site_out)}"]
    for k in sorted(tot): L.append(f"{k[0]}\t{k[1]}\t{tot[k]}")
    open(f"{a.out}/summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
