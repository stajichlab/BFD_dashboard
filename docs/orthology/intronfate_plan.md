# Plan: ortholog families and intron position comparison (core 64 genomes)

Written 2026-12-11, after the OrthoFinder core run and before any family tier count or intronfate result was viewed.
Scripts and inputs are in `bin/orthology/`, `workflows/` and `Fungi_BFD_runs/analysis/orthology/core64/`.

## Facts that fix the design
- Core run: 64 genomes, 624,388 proteins, 31,468 orthogroups, 162 orthogroups with all species present, **0 strictly single-copy in all species**. Job 32959138: 1 h 19 min wall, 2 d 22 h CPU, peak memory 9.8 GB, results 26 GB.
- So intronfate tier A (strict single-copy) is empty. The analysis uses tier B (single-copy in MIN or more species) and tier C (hierarchical orthogroups split to single copy).
- The OrthoFinder species tree is **not used for scoring**. Its root separates the 29 Ascomycota from all other genomes, and Basidiomycota fall among the early-diverging lineages. It differs from the candidate tree (normalised RF 0.459, `core64_candidate_pruned_compare.txt`). Dollo scores depend on the root.
- Species tree for scoring: the candidate tree (`bfd_tree_odb12.support.rooted_outgroup.nwk`, 1,796 tips, FastTree on 80 fungi_odb12 markers) pruned to the 64 core genomes. Its root separates Microsporidia + Rozellomycota from the rest. This is a candidate tree and not a reference tree chosen by the owner.

## Fixed choices
- Families: `make_families.py` with `--min 16` (a quarter of the species). Proteomes with internal stops are dropped from families by the script, so the original proteomes (not the `X`-substituted copies used for OrthoFinder) are passed to it.
- Alignment: MAFFT `--auto`, no trimming (intronfate rule).
- intronfate: `analyze -m dollo,mp,counts --combine --combined-only`. Tiers B and C run separately and are not pooled.
- Gain and loss from the Dollo counts are the primary output. The weighted Dollo and likelihood models are secondary and are run only if tier B and C results are stable across tiers.
- Reading rules, set now:
  - Read `diagnostics.tsv` and `unmatched.tsv` first. A diagnostic that removes more than 5% of introns in a genome is flagged, and that genome is reported separately.
  - A branch with fewer than 200 informative sites is not interpreted.
  - A result is called consistent between tiers when the per-branch loss counts, ranked, correlate with Spearman rho >= 0.8.
  - Per-tip losses are reported next to the annotation training class (BUSCO, PASA, ab initio). A difference by training class larger than a difference by lineage is reported as an annotation effect.

## What this analysis cannot show
- A missed intron looks like a loss and a false intron looks like a gain. No per-intron junction support exists yet (Task 6).
- 64 genomes cover 64 of 72 sampled classes with one genome each. Gain and loss rates are per branch of this tree, not per lineage in BFD.
- The tree is a candidate. Rooting changes the Dollo gain and loss counts.

## Addendum 2026-12-12: extended core of 98 genomes
Result of the 64-genome run: tiers B and C agreed at rho 0.797 (rule 0.8), and 83% (tier B) to 97.8% (tier C) of family sequences came from Ascomycota. Non-Ascomycota tips had too few observable positions to interpret (10 of 64 tips in tier B, 18 of 64 in tier C).
The owner asked for at least 4 genomes in each non-Ascomycota subphylum, and one Antarctic genome.
- Set: `core_set_v2.tsv` (script `bin/orthology/select_core_v2.py`, rules in its header). It keeps the 64 genomes and adds 34. Subphyla with fewer than 4 candidate tips in the candidate tree keep all of them. Ascomycota is unchanged except for one Antarctolithicomycotina genome.
- The request said "Antarcticomyces". The BFD has *Antarctomyces pellizariae* (Leotiomycetes) and the Antarctolithicomycotina MAGs (*Antarctolithica*). Both closest matches are included.
- OrthoFinder is run again on all 98 genomes (not `--assign`), so the results use the same pipeline as the 64-genome run. `--assign` is kept as a separate scaling test.
- MIN for families is 25 (a quarter of 98). Tiers, aligner, intronfate methods and reading rules are unchanged. The 200-position rule applies to each tip.
- Tree: the candidate tree pruned to the 98 genomes (`core98_candidate_pruned.nwk`).
- Agaricomycotina has 389 tree tips and is represented by 4 genomes only, as the minimum rule gives. The Basidiomycota result is therefore weak for that subphylum.
