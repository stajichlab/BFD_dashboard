# Intron survey work: index

Branches: `intron-analysis` (code, plans, reports; main checkout `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard`), `intron-menu` and `intron-menu-2` (site pages; both merged to `main` as PR #41 and #42). The IDR (disorder) work is separate: branch `idr-analysis`, worktree `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard_wt_idr`, index in `docs/idr/README.md` on that branch.

| Topic | Where |
|---|---|
| Spec and plan | `docs/superpowers/specs/2026-12-06-intron-survey-design.md`, `docs/superpowers/plans/2026-12-08-intron-survey.md` |
| Reports (trends, motifs, placement, ncRNA, introner null, gate) | `docs/intron_survey/2026-12-11/` (start with `intron_analysis_report.md`) |
| Phase 2 gate | `docs/intron_survey/2026-12-11/phase2_gate_report.md`. Failed condition 1 for both nulls. Encoder dropped by the spec rule. |
| Orthology and intronfate (64, 98 and 67 non-Ascomycota genomes, junction support) | `docs/orthology/` (plan with addenda and results: `intronfate_plan.md`) |
| Intronic Rfam labels, all introns of the scanned genomes (2026-12-22) | `docs/intron_survey/2026-12-22/rfam_intron_join.md`. Join, not a new cmscan run. `infernal_rfam` now carries `species_prefix` (Fungi_BFD #150), so join it directly; the `v_infernal_rfam_tagged` workaround was removed 2026-12-24. |
| `codon_position` / `codon_frame` check, all introns (2026-12-22) | `docs/intron_survey/2026-12-22/codon_position_check.md`. Both columns are correct. |
| Site pages | `docs/quarto_summary/23_` to `31_intron_*.qmd` (on `main`) |

## Open items (none started unless noted)
Gate follow-ups (done 2026-12-14; rules in the spec section "Phase 2 gate follow-ups", report `docs/intron_survey/2026-12-14/gate_followup_report.md`, PR #47 and #50). The Phase 2 gate result did not change.
- Done: different negative control (intergenic), strand asymmetry (one pyrimidine-purine skew score, falls about 2.7-fold across the window), phyla at or below 0.5 (phylum-specific models score 0.59 to 0.64), masked regions (positive control, splice sites), the 13 dropped genomes (all Microsporidia, under 20 long introns).
- Still open from these results (not tested): why the skew declines across the window; why the skew sign differs in Microsporidia and Mucoromycota; what the intergenic signal against the shuffle null contains. Any new gate needs a new dated spec section and the owner's decision.

Orthology and intronfate:
6. (Owner) Choose a reference tree (the candidate tree is provisional; root fixed to Microsporidia + Rozellomycota).
7. Align the cached Trinity transcripts of the other core genomes for junction support (12 of 98 have alignments), then rerun intronfate on supported introns.
8. `--assign` scaling tests (about 500 and about 1,800 genomes), with a supplied species tree.
9. Drop *Antarctomyces pellizariae* (F4ABCCAB) from later sets (owner decision 2026-12-13); it stays in the finished 98-genome run.

State of the owner's decisions is in `docs/orthology/intronfate_plan.md` (addenda 2026-12-13).
