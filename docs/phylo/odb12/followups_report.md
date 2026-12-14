# odb12 tree follow-ups (2026-12-10)

Parts 4 and 5 (RF baseline and BUSCO-floor test) are filled in when the FastTree jobs finish (SLURM array 32926203; script `run_fasttree_followup.sh`).

## 1. Root: which clade branches first
Rooted on the five outgroups (they form one split, support 1.0). From the root, in order (all supports 1.0):
1. Microsporidia (30 tips) plus Rozellomycota (1 tip) form the first fungal clade (31 tips).
2. Aphelidiomycota (2 tips) is next, then a Chytridiomycota group (46 tips: Chytridiomycota, Neocallimastigomycota, Monoblepharomycota).
3. The rest (1,712 tips) holds Ascomycota, Basidiomycota, Mucoromycota and Mortierellomycota.
This is one FastTree tree. The deep order is not tested for stability here (see part 4 when it is done). Branch lengths to the outgroups are long, so long-branch attraction of Microsporidia to the root is possible. I did not test this.

## 2. Taxonomy outliers against marker occupancy
Both phylum failures come from one tip: F878B385 (*Agaricus bisporus*, occupancy 0.054). It sits inside the Ascomycota clade. Without it, Ascomycota and Basidiomycota are monophyletic in this tree. This is a low-occupancy placement, not evidence about taxonomy.
Of 13 tips outside their class clade, 4 have occupancy below 0.12 (F878B385, F2E51F58, FC1F22EB, F694138C). 9 have occupancy 0.68 to 0.90 and are not explained by low data. Seven are Ascomycota genera: four Dothideomycetes (Ramularia, Lichenothelia, Pasadenomyces, Emarellia), one Lecanoromycetes (Botryolepraria), one Pezizomycetes (Ascodesmis), one Sordariomycetes (Scortechinia). Two are Basidiomycota: *Meruliopsis* (F64028C5, Agaricomycetes) and *Phenoliferia* (F0B15B6C, Microbotryomycetes). I did not check whether the NCBI class labels or the tree are wrong for these nine.

## 3. Genomes with unexplained marker loss
All five have an incomplete annotated proteome, not a duplication problem.
| Tip | Species | Markers with hit | BUSCO complete | Proteins | Median protein length (aa) |
|---|---|---|---|---|---|
| FD6195C5 | Tricholoma bakamatsutake | 4 | 99.8 | 3,744 | 137 |
| FA9FBCE9 | Entoloma clypeatum | 12 | 98.4 | 1,412 | 117 |
| F7BFE534 | Lanmaoa asiatica | 105 | 98.9 | 3,134 | 148 |
| FF9A3D86 | Gautieria morchelliformis | 235 | 96.7 | 11,415 | 205 |
| FCF75579 | Massospora cicadina | 0 | 71.7 | 415 | 165 |
Reference: among 1,314 genomes with BUSCO >= 90%, duplication < 10% and >= 800 marker hits, the median is 11,005 proteins and the median protein length is 401 aa. Among the 4 genomes with those BUSCO and duplication limits but under 400 hits, the median length is 142.5 aa. No genome in the reference group has a median protein length under 200 aa.
The BUSCO scores are high while the proteome is small and short. So BUSCO in `busco_genome` was probably not run on these proteomes (I did not verify the BUSCO mode). The gene set in the database for these genomes is fragmentary. The proteins are the same in the DB (`gene_proteins`) and in the staged file, so this is not a staging error.
Action: flag these five as `annotation_incomplete` in the next tip map. Replacement needs a decision (see `missing_tips_report.md`).

## 4. RF noise baseline and 5. BUSCO floor test
Pending.

## 6. Manifest gaps
Closed in the candidate folder: `species_parquet` sha256 (`Fungi_BFD_runs/tables/species.parquet`, dated 2026-12-03) and `busco_complete` in `tip_map.tsv`.
