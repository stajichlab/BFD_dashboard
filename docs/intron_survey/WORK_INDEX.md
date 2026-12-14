# Intron survey work: index

Branches: `intron-analysis` (code, plans, reports; main checkout `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard`), `intron-menu` and `intron-menu-2` (site pages; both merged to `main` as PR #41 and #42). The IDR (disorder) work is separate: branch `idr-analysis`, worktree `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard_wt_idr`, index in `docs/idr/README.md` on that branch.

| Topic | Where |
|---|---|
| Spec and plan | `docs/superpowers/specs/2026-12-06-intron-survey-design.md`, `docs/superpowers/plans/2026-12-08-intron-survey.md` |
| Reports (trends, motifs, placement, ncRNA, introner null, gate) | `docs/intron_survey/2026-12-11/` (start with `intron_analysis_report.md`) |
| Phase 2 gate | `docs/intron_survey/2026-12-11/phase2_gate_report.md`. Failed condition 1 for both nulls. Encoder dropped by the spec rule. |
| Orthology and intronfate (64, 98 and 67 non-Ascomycota genomes, junction support) | `docs/orthology/` (plan with addenda and results: `intronfate_plan.md`) |
| Site pages | `docs/quarto_summary/23_` to `31_intron_*.qmd` (on `main`) |

## Open items (none started unless noted)
Gate follow-ups named in the gate report (limits section):
1. A different negative control (intergenic sequence, or introns from a clade without the signal). Needs a new dated section in the spec before it runs.
2. Pyrimidine tract or composition skew behind the strand asymmetry (C and T high, G and A low).
3. Why per-phylum AUROC is below 0.5 in Microsporidia (0.367) and near 0.5 in Glomeromycota and Mucoromycota.
4. Signals inside the masked splice-site and 60-nt regions.
5. The 13 genomes dropped from the 1,997-genome cut set (not listed).

Orthology and intronfate:
6. Choose a reference tree (the candidate tree is provisional; root fixed to Microsporidia + Rozellomycota).
7. Align the cached Trinity transcripts of the other core genomes for junction support (12 of 98 have alignments), then rerun intronfate on supported introns.
8. `--assign` scaling tests (about 500 and about 1,800 genomes), with a supplied species tree.
9. Drop *Antarctomyces pellizariae* (F4ABCCAB) from later sets (owner decision 2026-12-13); it stays in the finished 98-genome run.

State of the owner's decisions is in `docs/orthology/intronfate_plan.md` (addenda 2026-12-13).
