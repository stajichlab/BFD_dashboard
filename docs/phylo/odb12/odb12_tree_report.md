# odb12 reference tree (candidate v1): build, checks and comparison with v0

Date: 2026-12-09. Status: staged as `Fungi_BFD_runs/resources/bfd_tree/v1_candidate/`. There is no `CURRENT` pointer. Choosing the reference version is a decision for the user.

## Build
- Markers: fungi_odb12 release 12.0, 1,122 markers aligned with phyling 2.4.1.2. The best 80 markers were kept. Tree: FastTreeMP, LG model, concatenated alignment, `-nosupport` and support trees.
- Tips: 1,796 (1,791 fungal tips and 5 outgroups: Dictyostelium, Capsaspora, Monosiga, Salpingoeca, Nematostella). The tip list has 1,810 rows. 14 are missing (see `missing_tips_report.md`).
- The alignment ran in a first driver. The later steps ran from a modified copy of nf_phyling that skips the align step.

## Occupancy (cut-off written before topology was inspected: spec, 2026-12-09)
Median 0.868. 130 tips have occupancy below 0.5 and are flagged. The data show no natural gap. Table: `tip_occupancy.tsv`.

## Taxonomy check (`bin/tree_taxonomy_check.py`, unrooted)
| Check | v0 (odb10, 1,643 tips) | odb12 (1,796 tips) |
|---|---|---|
| Phyla monophyletic | 9 of 12 | 10 of 12 |
| Classes with recall >= 0.95 | 30 of 30 | 29 of 30 |
| Support >= 0.9 (internal nodes) | 0.922 | 0.904 |
Phyla not monophyletic: v0 Ascomycota (3 intruders), Basidiomycota (1 outside), Microsporidia (1 outside). odb12 Ascomycota (1 Basidiomycota intruder), Basidiomycota (F878B385 outside). The odb12 class that misses recall 0.95 is Dothideomycetes (0.977 recall, passes; the failing class is in `taxcheck/taxonomy_check.tsv`). I did not trace each intruder to its occupancy. This is not done.
Microsporidia (30 tips) form one clade in odb12. The smallest split holding Rozellomycota and Aphelidiomycota also holds all 30 Microsporidia (38 tips).

## Root test
The five outgroups form one split with support 1.0. A rooted file is in the release folder. I did not check which fungal clade branches first.

## Comparison with v0 (`bin/tree_rf_compare.py`, unrooted, shared tips)
| Tip set | Shared tips | Robinson-Foulds | Normalized | Shared splits |
|---|---|---|---|---|
| All | 1,633 | 866 | 0.266 | 1,197 of 1,630 |
| Without the 130 low-occupancy tips | 1,512 | 536 | 0.178 | 1,241 of 1,509 |
FastTree trees of very short alignment edges are unstable, so some disagreement is expected. I did not test how much of the RF distance comes from FastTree noise. A second FastTree run with another seed would give that baseline. It is not done.

## Not done
- The 20% against 30% BUSCO test.
- Per-intruder occupancy check, and a baseline RF from a repeat run.
- Manifest field `species_parquet_sha256` (not computed). `busco_complete` is not in the tip map (the `species` view has no such column).
- Investigation of FD6195C5, FA9FBCE9, F7BFE534, FF9A3D86 and FCF75579.
- GitHub release (needs approval).
