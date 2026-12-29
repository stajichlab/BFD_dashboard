#!/usr/bin/env python3
"""IDR detail tables for genus representatives (SLURM job; read-only on BFD.duckdb). Usage: 03_build_detail.py OUTDIR [REPO]
Outputs (parquet, zstd) in OUTDIR:
  pfam_fbin.parquet      Pfam family x IDR-fraction bin x length bin: protein counts (acc 'NO_PFAM' = proteins with no domain at e<=1e-5)
  fbin_totals.parquet    protein counts per IDR-fraction bin x length bin (the denominators)
  seg_placement.parquet  per genome x length bin x region (N-terminal, C-terminal, internal, whole): segments and residues
  seg_pos_hist.parquet   per genome: histogram of segment midpoints (20 bins of relative position), segments and residues
  seg_len_hist.parquet   per genome: histogram of segment length (log2 bins)
  domain_context.parquet per Pfam family: relative position of the domain and whether an IDR lies within 30 aa on the N side, C side
  segments_reps.parquet  segments of genus representatives (for the composition job)
Fraction bins: 0 = no idp_summary row; (0,0.1], ..., (0.9,1.0]. Length bins: <100, 100-299, 300-999, 1000+.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parents[2]
sys.path.insert(0, str(REPO / "lib"))
LB = "case when length < 100 then 'a_<100' when length < 300 then 'b_100-299' when length < 1000 then 'c_300-999' else 'd_1000+' end"

def main():
    import bfd_connect
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    con = bfd_connect.connect(scratch=False, threads=32, memory="200GB", tmp=str(out / "tmp"))
    ex = con.execute
    cp = lambda q, n: ex(f"copy ({q}) to '{out}/{n}.parquet' (format parquet, compression zstd)")
    ex("create temp table g as select LOCUSTAG species_prefix, PHYLUM, CLASS from v_genome_labels where is_genus_rep and annotation_status='annotated'")
    ex("create temp table p as select p.species_prefix, p.protein_id, p.length from gene_proteins p join g using (species_prefix)")
    ex("create temp table i as select i.species_prefix, i.protein_id, i.IDP_fraction f from idp_summary i join g using (species_prefix)")
    ex(f"""create temp table prot as select p.species_prefix, p.protein_id, p.length, {LB} lbin,
           case when i.f is null then 0 else least(10, greatest(1, ceil(i.f*10)::int)) end fbin from p left join i using (species_prefix, protein_id)""")
    print("reps", ex("select count(*) from g").fetchone(), "proteins", ex("select count(*) from prot").fetchone(), flush=True)
    cp("select fbin, lbin, count(*) n from prot group by 1,2", "fbin_totals")
    ex("""create temp table pf as select x.species_prefix, x.protein_id, split_part(x.pfam_acc,'.',1) acc, any_value(x.pfam_id) pname
          from pfam x join g using (species_prefix) where x.domain_i_evalue <= 1e-5 group by 1,2,3""")
    cp("""select acc, any_value(pname) pname, fbin, lbin, count(*) n from (
            select pf.acc, pf.pname, prot.fbin, prot.lbin from pf join prot using (species_prefix, protein_id)
            union all select 'NO_PFAM', 'no domain', fbin, lbin from prot where not exists
              (select 1 from pf where pf.species_prefix=prot.species_prefix and pf.protein_id=prot.protein_id)) group by acc, fbin, lbin""", "pfam_fbin")
    print("pfam_fbin done", flush=True)
    ex("""create temp table sg as select s.species_prefix, s.protein_id, s.IDP_start a, s.IDP_end b, s.IDP_length l, prot.length, prot.lbin
          from idp s join g using (species_prefix) join prot using (species_prefix, protein_id)""")
    ex("create temp table sgr as select *, case when l >= 0.9*length then 'whole' when a <= 10 then 'N-terminal' when b >= length-9 then 'C-terminal' else 'internal' end region, ((a+b)/2.0)/length mid from sg")
    cp("select species_prefix, lbin, region, count(*) n_seg, sum(l) residues from sgr group by 1,2,3", "seg_placement")
    cp("select species_prefix, least(19, floor(mid*20)::int) pbin, count(*) n_seg, sum(l) residues from sgr group by 1,2", "seg_pos_hist")
    cp("select species_prefix, floor(log2(greatest(l,1)))::int lbin2, count(*) n_seg from sgr group by 1,2", "seg_len_hist")
    cp("select * from sg", "segments_reps")
    print("segments done", flush=True)
    ex("""create temp table dom as select x.species_prefix, x.protein_id, split_part(x.pfam_acc,'.',1) acc, any_value(x.pfam_id) pname,
           min(x.ali_from) a0, max(x.ali_to) a1 from pfam x join g using (species_prefix) where x.domain_i_evalue <= 1e-5 group by 1,2,3, x.domain_num""")
    cp("""select acc, any_value(pname) pname, count(*) n, avg(((a0+a1)/2.0)/length) rel_pos, avg((a0 <= 30)::int) at_nterm, avg((a1 >= length-29)::int) at_cterm,
            avg(n_up::int) idr_upstream, avg(n_dn::int) idr_downstream, avg((n_up and n_dn)::int) idr_both, avg((n_ov)::int) overlaps_idr
          from (select d.*, p.length,
                  exists (select 1 from idp s where s.species_prefix=d.species_prefix and s.protein_id=d.protein_id and s.IDP_end < d.a0 and s.IDP_end >= d.a0-30) n_up,
                  exists (select 1 from idp s where s.species_prefix=d.species_prefix and s.protein_id=d.protein_id and s.IDP_start > d.a1 and s.IDP_start <= d.a1+30) n_dn,
                  exists (select 1 from idp s where s.species_prefix=d.species_prefix and s.protein_id=d.protein_id and s.IDP_start <= d.a1 and s.IDP_end >= d.a0) n_ov
                from dom d join prot p using (species_prefix, protein_id)) group by acc having count(*) >= 50""", "domain_context")
    print("domain_context done", flush=True)

main()
