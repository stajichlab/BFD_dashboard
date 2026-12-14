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

## Result of the 98-genome run (2026-12-12, job 32967333, 3 h 3 min, peak 16.4 GB)
Report: `intronfate_core98_report.md`. Rules were not changed after the results were viewed.
- Families (MIN 25): tier B 151 families (4,972 sequences), tier C 1,973 families (62,619 sequences). Tiers A and D are empty. Intronfate scored 3,230 positions in tier B and 32,033 in tier C.
- Tier consistency (rule rho >= 0.8): per-branch losses rho 0.866 over 195 branches (met). Terminal branches rho 0.868. Per-tip retention rho 0.900 over 78 tips.
- Ascomycota share of sequences: 76.9% (tier B), 88.7% (tier C). It was 83.3% and 97.8% on 64 genomes.
- Interpreted tips (>= 200 observable shared positions): 48 of 97 in tier B, 52 of 79 in tier C. In tier B only Ascomycota (31) and Basidiomycota (17) tips pass. In tier C one Kickxellomycota tip and one Zoopagomycota tip pass in addition. Every other non-Ascomycota, non-Basidiomycota lineage stays below 200. In tier C, 19 of 98 tips have no data at all.
- Median retention of shared positions: tier B 0.246, tier C 0.273. Training class gives Kruskal p 0.151 (B) and 0.118 (C), confounded with lineage.

## Correction (2026-12-12)
The 64-genome report gave "per-tip retention, tier B against tier C: rho 0.257". The script paired the two tiers by row position, not by tip. The tips had different order in each tier. With pairing by tip the value is rho 0.828 over 64 tips. `intronfate_summary.py` is fixed and `intronfate_core64_report.md` is regenerated. The other numbers did not change.

## Addendum 2026-12-13: owner decisions and the non-Ascomycota family set
Owner decisions (2026-12-13): (1) keep the candidate genus tree for now, as a provisional tree; (2) fix the root to Microsporidia + Rozellomycota (the pruned trees already have this root: the root splits Microsporidia and Rozellomycota, 5 tips in the 98-genome tree, from the other 93); (3) chase the lineages with too few observable positions; (4) build per-intron junction support; (5) run a 1,800-genome `--assign` test; (6) the Antarctic genome of interest is *Antarctolithica*, so *Antarctomyces pellizariae* (F4ABCCAB) is dropped from later sets (it stays in the finished 98-genome run); (7) supply the species tree to OrthoFinder (`-s`) in later runs when a rooted tree exists for the tips.

Rules for the non-Ascomycota set, written before any result was viewed:
- Set: the 67 non-Ascomycota genomes of `core_set_v2.tsv` (`core_set_nonasco.tsv`). No new OrthoFinder run. Orthogroups and HOGs come from the 98-genome run (`Results_core98`).
- Families: `bin/orthology/make_families_subset.py` (the same rules as intronfate's `make_families.py`, applied after each orthogroup and HOG is restricted to the 67 species; the first job failed because `make_families.py` reads every species of the run, so it was not usable for a subset) with MIN 17 (a quarter of 67), tiers B and C. Tiers A and D are expected empty. Proteomes are the original files.
- Tree: `nonasco67_candidate_pruned.nwk`, the candidate tree pruned to the 67 tips, same root.
- Aligner, intronfate methods (`-m dollo,mp,counts`), the 200-position rule per tip, and the tier rule (rho >= 0.8) are unchanged.
- Reported: tips interpreted per subphylum, tier agreement, and the share of families with a member in each subphylum. If `make_families.py` takes its species set from the OrthoFinder results and not from the proteome folder, the family counts will show it, and I will state it.
- Success is not assumed. If the early-diverging lineages still fall below 200 observable shared positions, that is the result.

## Result of the non-Ascomycota run (2026-12-13, job 33009473, 6 min 42 s)
Report: `intronfate_nonasco67_report.md`. The rules above were not changed after the results were viewed.
- Families (MIN 17, 67 species): tier B 85 (1,746 sequences), tier C 374 (7,008 sequences). Tier A is empty. Positions: 2,848 (B) and 10,434 (C).
- Tier agreement (rule rho >= 0.8): per-branch losses rho 0.826 over 133 branches (met). Terminal branches rho 0.800.
- Interpreted tips (>= 200 observable shared positions): 41 of 65 in tier B, 38 of 66 in tier C. Newly interpreted lineages, against the 98-genome run: Glomeromycotina (4 tips), Mucoromycotina (4), Mortierellomycotina (4), Chytridiomycotina (4 in tier B only), Neocallimastigomycotina (3, tier B only), Basidiobolomycotina and Calcarisporiellomycotina (1 each), Zoopagomycotina (3, tier C).
- Still not interpreted in either tier: Aphelidiomycotina, Entomophthoromycota, Microsporidia, Rozellomycota, Olpidiomycota, most Blastocladiomycota and Kickxellomycota, Monoblepharomycota (tier C).
- Median retention of shared positions among interpreted tips: 0.389 (B), 0.449 (C). Glomeromycotina is highest (0.533 B, 0.764 C). Ustilaginomycotina (0.049 B, 0.084 C) and Kickxellomycotina (0.046 C) are lowest. Retention is lowered by missed introns, so it is not an intron-density estimate.
- Not tested: the cause of the low Ustilaginomycotina value. The training class cannot be separated from lineage.

## Addendum 2026-12-13 (2): per-intron transcript support (Task 6, first stage)
Written before the result was viewed. Evidence: the Trinity genome-guided transcript alignments (GMAP, `transcript.alignments.gff3`) kept in `genome_annotation_training/<out>/training/`. Rule: a coding intron of the final annotation is supported when a transcript junction has the same sequence, strand, start and end. Reported per genome: has evidence or not, share of introns supported, share of multi-exon genes with every intron supported, and the same for the proteins in tier B and C families of the 98-genome run. A genome with no evidence file is "no data". The transcripts were also given to the gene predictor, so support is agreement with the evidence and not an independent test. The second stage (intronfate rerun on supported introns only) is not done and needs its own rule.

Result (job 33017250, 51 s): the alignment file exists for 12 of 98 core genomes (2 Ascomycota, 4 Basidiomycota, 2 Blastocladiomycota, 1 each of Chytridiomycota, Glomeromycota, Kickxellomycota, Mortierellomycota). Pooled, 124,026 of 385,742 coding introns (32.2%) match a transcript junction exactly; per genome 4.8% to 47.1%. Of the introns in tier B and C family proteins, 32.4% and 29.1% match. The other 86 genomes have no data. Report: `junction_support_core98_report.md`. A species-name match finds a Trinity file in `rnaseq_data/` for 89 of 98 genomes. Aligning those (minimap2 splice mode or GMAP) would extend coverage and is the proposed stage 2; it is not started.
