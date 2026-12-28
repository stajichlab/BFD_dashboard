# Intrinsic disorder (IDR/IDP) work: index

Branch: `idr-analysis` (worktree `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard_wt_idr`). The Introns work is separate: branch `intron-analysis` and `intron-menu`, main checkout `/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard`. Do not mix commits between the two branches.

| File | What it is |
|---|---|
| `plan-idr-disorder.md` | The plan: what exists, problems found, owner decisions, menu, pre-registration for the organization analysis, clustering design, order of work. The file `plans/plan-idr-disorder.md` in the main checkout is a link to this file. |
| `reviews/2026-12-14_menu_and_analysis_review.md` | Opus review of the menu and analysis, with data checks (verbatim, not re-run). |
| `reviews/2026-12-14_clustering_literature.md` | Opus literature report on best practice for clustering IDRs (verbatim, citations not re-checked). |
| `data/idr_297_files_not_merged.txt` | 297 genomes with AIUPred output files that are not in `idp_summary.parquet` (merge needed). |
| `data/idr_686_never_run.txt` | 686 genomes with no AIUPred output file. |

Earlier work (already in the repo): `docs/analyses/deeploc_idp/` (pre-registered DeepLoc and IDR report, 2026-11-16, post hoc 2026-11-21).

## State on 2026-12-28
- **The data freeze is met.** All 24,354 protein-coding genomes have AIUPred output and 24,353 are in
  the merged tables (rebuilt 2026-12-21); the single exclusion, `FC3CA7AA`, is on the curation
  suppress list. Counts, table versions and the manifest: `freeze_2026-12-28.md`. The
  pre-registered O1-O4 metrics and decision D2 may now run.
- The lists `data/idr_297_files_not_merged.txt` and `data/idr_686_never_run.txt` are superseded.

## State on 2026-12-14
- Owner decisions: (D1) run AIUPred on the unprocessed genomes through the BFD Nextflow pipelines; (D2) recompute the old IDR figures and tables in place, after D1.
- A live pipeline run (`Fungi_BFD_runs/BFD_function_full`, started 2026-12-12, `run_idp: true`, `skip_merge: true`) is producing IDP output. Do not start a second Nextflow run on the same `results/` folder while it is active. See section 10 of the plan.
- Nothing of the organization analysis or the clustering is built. No pre-registration file for the organization analysis is committed yet.

## How to resume
1. Read `plan-idr-disorder.md` sections 3, 4, 10 and 8.
2. Check whether the live run finished: `squeue -u $USER`, and the tail of `Fungi_BFD_runs/BFD_function_full/.nextflow.log`.
3. Recount genomes without AIUPred files, then follow section 10.


## Pre-registration (2026-12-14)
`preregistration_organization_2026-12-14.md` fixes the rules for the organization analysis. No metric runs before its data freeze (section 1).
