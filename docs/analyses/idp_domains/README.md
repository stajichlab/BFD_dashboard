# IDR landscape across the BFD proteomes (descriptive)

Status: first pass, 2026-12-12. Not pre-registered. Complements `docs/analyses/deeploc_idp/` (hypothesis tests on IDR and localization).
Unit: one genome per genus (`is_genus_rep`, annotated; 1,696 genomes). IDR data: `idp_summary` (per protein) and `idp` (segments). The predictor and its settings are not recorded here. A protein with no `idp_summary` row counts as IDR fraction 0 (not confirmed).

Scripts (run with `/usr/bin/python3.12`; SLURM wrappers `run_*.sh`; large tables stay in `Fungi_BFD_runs/analysis/idp_domains/`):
1. `01_build_tables.py` per-genome IDR tables and a Pfam-family table (`run_build_tables.sh`). A first version counted a domain with no IDR overlap as fully inside an IDR (DuckDB `greatest`/`least` ignore NULL); fixed before any result was used.
2. `02_figures.py` abundance figures and tables. 3. `03_build_detail.py` fraction-bin x Pfam counts, segment placement, domain context, segment table. 4. `04_composition.py` amino-acid counts inside and outside IDRs (needs the protein FASTA; maps LOCUSTAG to file via `docs/training_source/2026-12-07/training_source_by_genome.tsv`, present in the main checkout only).
5. `05_evolution.py` phylogenetic signal, independent contrasts and circular tree on the odb12 candidate tree (`Fungi_BFD_runs/resources/bfd_tree/v1_candidate/`).
6. `06_figures_detail.py` placement, Pfam sweep, domain context and composition figures. 7. `07_make_pages.py` writes `docs/quarto_summary/23_idr_abundance.qmd`, `24_idr_pfam.qmd`, `25_idr_placement_evolution.qmd`.
Figures and result tables: `docs/quarto_summary/figures/idr/`. Quarto is not installed on this machine, so the pages were not rendered.

Known limits: the tree has no noise baseline yet; Pfam enrichment q-values are rank adjustments, not permutation-checked; annotation quality varies by genome (see `docs/phylo/odb12/followups_report.md`).
