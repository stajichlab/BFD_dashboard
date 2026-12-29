#!/usr/bin/env python3
"""IDR summary tables from BFD.duckdb (run as a SLURM job; read-only on the database).
Usage: 01_build_tables.py OUTDIR [REPO]
Outputs (parquet, zstd):
  genome_idr.parquet   one row per annotated genome: proteins, share with an IDR row, share with fraction >= 0.3 / 0.5,
                       mean fraction (no row = 0), segments per protein, mean segment length, Pfam-free share, taxonomy.
  genome_len_bin.parquet  the same shares per genome and length bin (under 100, 100-299, 300-999, 1000+).
  pfam_idr.parquet     per Pfam family (genus representatives): proteins, genomes, mean fraction, share >= 0.3,
                       length-bin-adjusted excess (observed minus the bin baseline), domain residues inside an IDR segment.
Definitions: an "IDR protein" has a row in idp_summary. A protein with no row counts as fraction 0 (not confirmed against the
predictor's rules; see docs/analyses/deeploc_idp/README.md). Segment rows come from the idp table.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parents[2]
sys.path.insert(0, str(REPO / "lib"))
BIN = "case when length < 100 then 'a_<100' when length < 300 then 'b_100-299' when length < 1000 then 'c_300-999' else 'd_1000+' end"

def main():
    import bfd_connect
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    con = bfd_connect.connect(scratch=False, threads=32, memory="200GB", tmp=str(out / "tmp"))
    ex = lambda q: con.execute(q)
    ex("""create temp table g as select LOCUSTAG as species_prefix, PHYLUM, SUBPHYLUM, CLASS, ORDER_ as ORDER_NAME, FAMILY, GENUS, SPECIES,
          gc_pct, busco_complete, is_genus_rep, primary_lifestyle from v_genome_labels where annotation_status = 'annotated'""")
    print("genomes", ex("select count(*) from g").fetchone(), flush=True)
    ex("create temp table p as select p.species_prefix, p.protein_id, p.length from gene_proteins p join g using (species_prefix)")
    print("proteins", ex("select count(*) from p").fetchone(), flush=True)
    ex("create temp table i as select i.species_prefix, i.protein_id, i.IDP_fraction f from idp_summary i join g using (species_prefix)")
    ex("create temp table pf as select distinct species_prefix, protein_id from pfam join g using (species_prefix)")
    ex("create temp table sg as select s.species_prefix, s.protein_id, count(*) n_seg, sum(IDP_length) seg_res from idp s join g using (species_prefix) group by 1,2")
    ex(f"""create temp table prot as select p.species_prefix, p.protein_id, p.length, {BIN} as lbin, coalesce(i.f,0) f, i.f is not null has_row,
            pf.protein_id is not null has_pfam, coalesce(sg.n_seg,0) n_seg, coalesce(sg.seg_res,0) seg_res
          from p left join i using (species_prefix, protein_id) left join pf using (species_prefix, protein_id)
               left join sg using (species_prefix, protein_id)""")
    agg = """count(*) n_prot, avg(has_row::int) pct_row, avg((f>=0.3)::int) pct_ge30, avg((f>=0.5)::int) pct_ge50, avg(f) mean_f_all0,
             avg(n_seg) segs_per_prot, sum(seg_res)/nullif(sum(n_seg),0) mean_seg_len, avg((not has_pfam)::int) pct_no_pfam,
             avg(case when not has_pfam then f end) mean_f_no_pfam, avg(case when has_pfam then f end) mean_f_pfam,
             avg((f>=0.5 and not has_pfam)::int) pct_disordered_no_pfam, median(length) median_len"""
    ex(f"copy (select g.*, a.* exclude (species_prefix) from g join (select species_prefix, {agg} from prot group by 1) a using (species_prefix)) "
       f"to '{out}/genome_idr.parquet' (format parquet, compression zstd)")
    ex(f"copy (select species_prefix, lbin, {agg} from prot group by 1,2) to '{out}/genome_len_bin.parquet' (format parquet, compression zstd)")
    print("genome tables done", flush=True)
    # Pfam families on genus representatives
    ex("create temp table rp as select prot.* from prot join g using (species_prefix) where g.is_genus_rep")
    ex("create temp table base as select lbin, avg(f) bf, avg((f>=0.3)::int) b30 from rp group by 1")
    ex("""create temp table dom as select x.species_prefix, x.protein_id, split_part(x.pfam_acc,'.',1) acc, any_value(x.pfam_id) pname,
            min(x.ali_from) a0, max(x.ali_to) a1, count(*) n_copy from pfam x join g using (species_prefix) where g.is_genus_rep
            and x.domain_i_evalue <= 1e-5 group by 1,2,3""")
    # domain residues inside an IDR segment (union of segments overlaps; segments are non-overlapping per protein)
    ex("""create temp table ov as select d.species_prefix, d.protein_id, d.acc,
            coalesce(sum(case when s.IDP_start is null then 0 else greatest(0, least(d.a1, s.IDP_end) - greatest(d.a0, s.IDP_start) + 1) end),0) in_idr, (d.a1-d.a0+1) dlen
          from dom d left join idp s on s.species_prefix=d.species_prefix and s.protein_id=d.protein_id and s.IDP_end>=d.a0 and s.IDP_start<=d.a1
          group by d.species_prefix, d.protein_id, d.acc, d.a0, d.a1""")
    ex(f"""copy (select d.acc, any_value(d.pname) pname, count(*) n_prot, count(distinct d.species_prefix) n_genomes,
            avg(r.f) mean_f, avg((r.f>=0.3)::int) pct_ge30, avg(r.f - b.bf) excess_f, avg((r.f>=0.3)::int - b.b30) excess_ge30,
            sum(o.in_idr)/nullif(sum(o.dlen),0) dom_frac_in_idr, avg(r.length) mean_len
          from dom d join rp r using (species_prefix, protein_id) join base b on b.lbin=r.lbin join ov o using (species_prefix, protein_id, acc)
          group by 1 having count(*) >= 50) to '{out}/pfam_idr.parquet' (format parquet, compression zstd)""")
    ex(f"copy (select * from base) to '{out}/length_bin_baseline.parquet' (format parquet, compression zstd)")
    print("pfam table done", flush=True)

main()
