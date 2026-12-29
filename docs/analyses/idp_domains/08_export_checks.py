#!/usr/bin/env python3
"""Export compact tables for the follow-up checks (CHECKS_DESIGN.md). SLURM job; read-only on BFD.duckdb. Usage: 08_export_checks.py OUTDIR [REPO]
Outputs in OUTDIR: prot_flags.parquet (A), introns_reps.parquet (B), paralog_pairs.parquet (C), tf_proteins.parquet (E)."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parents[2]
sys.path.insert(0, str(REPO / "lib"))
LB = "case when length < 100 then 'a_<100' when length < 300 then 'b_100-299' when length < 1000 then 'c_300-999' else 'd_1000+' end"

def main():
    import bfd_connect
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    con = bfd_connect.connect(scratch=False, threads=32, memory="200GB", tmp=str(out / "tmp")); ex = con.execute
    cp = lambda q, n: ex(f"copy ({q}) to '{out}/{n}.parquet' (format parquet, compression zstd)")
    ex("create temp table g as select LOCUSTAG species_prefix, PHYLUM, CLASS from v_genome_labels where is_genus_rep and annotation_status='annotated'")
    ex("create temp table p as select p.species_prefix, p.protein_id, p.transcript_id, p.length from gene_proteins p join g using (species_prefix)")
    ex("create temp table i as select i.species_prefix, i.protein_id, i.IDP_fraction f from idp_summary i join g using (species_prefix)")
    ex("""create temp table tr as select t.species_prefix, t.transcript_id, case when t.has_start and t.has_stop then 'complete' when t.has_start is null or t.has_stop is null then 'unknown' else 'incomplete' end model
          from v_gene_transcripts t join g using (species_prefix)""")
    ex("create temp table nt as select distinct species_prefix, protein_id from idp s join g using (species_prefix) where s.IDP_start <= 10")
    ex("""create temp table ct as select distinct s.species_prefix, s.protein_id from idp s join g using (species_prefix) join p using (species_prefix, protein_id) where s.IDP_end >= p.length - 9""")
    ex("create temp table sp as select distinct s.species_prefix, s.protein_id, min(s.peptide_start) ps, max(s.peptide_end) pe from signalp s join g using (species_prefix) where s.probability >= 0.9 group by 1,2")
    ex("create temp table mt as select d.species_prefix, d.protein_id from deeploc d join g using (species_prefix) where d.has_mito_transit_peptide")
    cp(f"""select p.species_prefix, p.protein_id, p.length, {LB} lbin, coalesce(i.f,0) f, i.f is not null has_row, tr.model,
            nt.protein_id is not null nterm_idr, ct.protein_id is not null cterm_idr, sp.protein_id is not null has_sp, mt.protein_id is not null has_mt,
            sp.ps sp_start, sp.pe sp_end
          from p left join i using (species_prefix, protein_id) left join tr using (species_prefix, transcript_id)
               left join nt using (species_prefix, protein_id) left join ct using (species_prefix, protein_id)
               left join sp using (species_prefix, protein_id) left join mt using (species_prefix, protein_id)""", "prot_flags")
    print("prot_flags done", flush=True)
    cp(f"""select p.species_prefix, p.protein_id, p.length, {LB} lbin, n.codon_position pos, n.codon_frame phase
           from gene_introns n join g using (species_prefix) join p using (species_prefix, transcript_id) where n.codon_position between 1 and p.length""", "introns_reps")
    print("introns done", flush=True)
    cp(f"""select w.species_prefix, w.gene1 protein1, w.gene2 protein2, w.dS, w."dN/dS" dnds, w.alignmentcoverage cov
           from wgd_ks w join g using (species_prefix) where w.status = 'ok' and w.giant_family = 0 and w.dS > 0.01 and w.dS <= 1.5 and w.alignmentcoverage >= 0.8""", "paralog_pairs")
    cp("""select t.species_prefix, t.protein_id, t.tf_family from tf_inventory t join g using (species_prefix) group by 1,2,3""", "tf_proteins")
    print("done", flush=True)

main()
