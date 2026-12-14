#!/usr/bin/env python3
"""Summarize how gene-prediction parameters were trained for each BFD genome.

Per genome it reads, by exact path (never listing genome_annotation/):
  genome_annotation/<out>/predict_results/*.parameters.json   -> 'source' of augustus and snap entries
  genome_annotation/<out>/logfiles/training_decisions.tsv     -> final_training_source rows and the initial-mode reason
  rnaseq_data/<Species_name>.trinity-GG.fasta                 -> species-level Trinity assembly, size > 0
<out> is built from samples.csv as in Fungi_BFD nextflow/modules/common/utils.nf (makeSampleTag).

Training class (from the augustus and snap sources in parameters.json):
  PASA                   source starts with 'PASA' (RNA-seq trained)
  PASA+ab-initio-reuse   both appear
  BUSCO                  'BUSCO <lineage>' (also the misspelling 'BUCSCO')
  own-reuse-BUSCO        'own-reuse BUSCO ...'
  ab-initio-reuse        parameters reused from another genome of the species
  pretrained             'augustus pre-trained' only
  other                  anything else (raw text kept in raw_sources)
  no_parameters_json     predict_results exists but no parameters file
  no_predict_results     no predict_results folder
Outputs in --outdir: training_source_by_genome.tsv, training_source_summary.tsv, training_source_by_phylum.tsv
"""
import argparse, csv, glob, json, os, re, collections
from concurrent.futures import ThreadPoolExecutor
import duckdb

ap = argparse.ArgumentParser()
ap.add_argument("--runs", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs")
ap.add_argument("--outdir", required=True)
ap.add_argument("--threads", type=int, default=16)
a = ap.parse_args()
R = a.runs
os.makedirs(a.outdir, exist_ok=True)

def clean_strain(s):
    s = (s or "").strip().replace("'", "").replace('"', "").split(";")[0].strip().replace(":", " ")
    s = re.sub(r"^\s*\*+", "", s); s = re.sub(r"\*+\s*$", "", s); s = re.sub(r"\s*\*+\s*", "-", s)
    return re.sub(r"[&`$|<>()]+", " ", s).strip()
def out_name(species, strain):
    sp = (species or "").strip().replace("'", "").replace('"', "")
    return re.sub(r"[\s/#\[\]?{}]+", "_", "_".join(x for x in (sp, clean_strain(strain)) if x))

con = duckdb.connect()
rows = con.execute(f"""select sp.LOCUSTAG, sp.ASMID, sm.SPECIES, sm.STRAIN, sp.PHYLUM, sp.CLASS
  from '{R}/tables/species.parquet' sp join read_csv('{R}/samples.csv',header=true,all_varchar=true) sm using(ASMID)""").fetchall()

def classify(srcs):
    raw = sorted(set(srcs))
    pasa = any(s.startswith("PASA") for s in raw)
    reuse = any(s == "ab-initio-reuse" for s in raw)
    busco = any(re.match(r"BU[SC]{2}CO", s) for s in raw)
    own = any(s.startswith("own-reuse") for s in raw)
    pre = any("pre-trained" in s for s in raw)
    if pasa and reuse: return "PASA+ab-initio-reuse", raw
    if pasa: return "PASA", raw
    if own: return "own-reuse-BUSCO", raw
    if busco: return "BUSCO", raw
    if reuse: return "ab-initio-reuse", raw
    if pre: return "pretrained", raw
    return "other", raw

def one(r):
    loc, asmid, sp, st, phy, cls = r
    o = out_name(sp, st)
    d = f"{R}/genome_annotation/{o}"
    tri = f"{R}/rnaseq_data/{(sp or '').strip().replace(' ', '_')}.trinity-GG.fasta"
    try: trinity = int(os.path.getsize(tri) > 0)
    except OSError: trinity = 0
    res = dict(LOCUSTAG=loc, ASMID=asmid, out=o, PHYLUM=phy, CLASS=cls, trinity_nonempty=trinity,
               training_class="", raw_sources="", final_training_source="", initial_mode_reason="", decisions_file=0)
    pj = glob.glob(f"{d}/predict_results/*.parameters.json")
    if not pj:
        res["training_class"] = "no_parameters_json" if os.path.isdir(f"{d}/predict_results") else "no_predict_results"
    else:
        try:
            j = json.load(open(pj[0]))
            srcs = [str(e.get("source", "?")) for k in ("augustus", "snap") for e in j.get(k, []) if e]
            res["training_class"], raw = classify(srcs)
            res["raw_sources"] = "; ".join(re.sub(r"^PASA: .*", "PASA: <path>", x) for x in raw)
        except Exception as e:
            res["training_class"] = "parameters_json_unreadable"; res["raw_sources"] = str(e)[:80]
    td = f"{d}/logfiles/training_decisions.tsv"
    if os.path.exists(td):
        res["decisions_file"] = 1
        try:
            fin, init = [], ""
            for row in csv.DictReader(open(td), delimiter="\t"):
                if row.get("stage") == "final_training_source" or row.get("decision") == "final_training_source":
                    fin.append((row.get("value") or row.get("outcome") or "").strip())
                if (row.get("stage") == "training_mode_initial" or row.get("decision") == "training_mode_initial") and not init:
                    init = (row.get("reason") or "").strip()
            res["final_training_source"] = ",".join(sorted(set(x for x in fin if x)))
            res["initial_mode_reason"] = init[:160]
        except Exception as e:
            res["initial_mode_reason"] = "unreadable: " + str(e)[:60]
    return res

with ThreadPoolExecutor(a.threads) as ex:
    out = list(ex.map(one, rows))
cols = list(out[0].keys())
with open(f"{a.outdir}/training_source_by_genome.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in out: f.write("\t".join(str(r[c]) for c in cols) + "\n")

con.execute(f"create table g as select * from read_csv('{a.outdir}/training_source_by_genome.tsv',delim='\t',header=true,all_varchar=true)")
con.execute(f"""copy (select training_class, trinity_nonempty, count(*) n,
   round(100.0*count(*)/(select count(*) from g),1) pct from g group by 1,2 order by n desc)
   to '{a.outdir}/training_source_summary.tsv' (delimiter '\t', header true)""")
con.execute(f"""copy (select PHYLUM, count(*) n_genomes,
   count(*) filter (where training_class like 'PASA%') n_pasa,
   count(*) filter (where training_class in ('BUSCO','own-reuse-BUSCO')) n_busco,
   count(*) filter (where training_class='ab-initio-reuse') n_reuse,
   count(*) filter (where training_class in ('no_parameters_json','no_predict_results','other','pretrained','parameters_json_unreadable')) n_other_or_none
   from g group by 1 order by n_genomes desc) to '{a.outdir}/training_source_by_phylum.tsv' (delimiter '\t', header true)""")
print(f"genomes={len(out)}")
for r in con.execute("select training_class, count(*) n, round(100.0*count(*)/(select count(*) from g),1) from g group by 1 order by n desc").fetchall(): print(r)
print("BUSCO/own-reuse-BUSCO with non-empty Trinity:", con.execute("select count(*) from g where training_class in ('BUSCO','own-reuse-BUSCO') and trinity_nonempty='1'").fetchone()[0])
