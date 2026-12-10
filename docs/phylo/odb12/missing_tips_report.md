# odb12 tree: why 14 tips are missing from the ASTRAL tree (2026-12-09)

Input: 1,810 proteomes (1,805 fungal tips + 5 outgroups). ASTRAL tree: 1,796 tips. Alignment: nf_phyling 52b694f356, phyling v2.4.1.2, fungi_odb12 (1,122 markers).
Data: `marker_recovery_by_genome.tsv` (markers with a phyling hit per genome, with BUSCO values; 1,809 genomes. `FCF75579` is absent from the phyling checkpoint, so it has no row).

## Cause found (strong evidence)
phyling `run_hmmsearch` keeps a marker for a genome only if the genome has exactly one reported hit among the top two (`if len(reported) > 1: continue`). Markers with two reported hits are dropped. It uses the model trusted cutoff (`bit_cutoffs="trusted"`).
A genome with many duplicated genes therefore loses most markers.

Checks:
- The 14 proteomes are normal FASTA (no stops, no duplicate IDs, normal amino-acid use).
- Plain `hmmsearch` (E < 1e-10) finds 1,120 of 1,122 markers in `F05F955B`. phyling keeps 17.
- Re-running phyling on `F05F955B` and `F7F61EE9` with three control genomes gave the same counts (17 and 17; controls 891 to 1,036). The loss is repeatable.
- 12 of the 14 have BUSCO duplicated 63% to 89%. The median over all tips is 0.4%.
- Across 1,809 genomes with BUSCO >= 90% complete, correlation of phyling hit count with BUSCO duplicated% is -0.93.

| BUSCO duplicated | Genomes | Median markers with hit | Genomes with < 300 hits |
|---|---|---|---|
| < 5% | 1,601 | 1,010 | 39 |
| 5-20% | 114 | 840 | 2 |
| 20-50% | 37 | 506 | 4 |
| >= 50% | 52 | 48 | 51 |

## Two of the 14 are not duplication cases
- `FBFB4B38` (Hamiltosporidium): BUSCO complete 12.7%, 4 hits. Expected to be thin.
- `FCF75579` (Massospora): BUSCO complete 71.7% (70.7% single), absent from the checkpoint, so zero hits. The proteome has only 415 sequences. A 415-protein file with 71.7% BUSCO is inconsistent. I did not find the cause. Check the source of this file.

## Other low-hit genomes with low duplication (cause unknown)
`FD6195C5` (4 hits, dup 1.7%, complete 99.8%), `FA9FBCE9` (12), `F7BFE534` (105), `FF9A3D86` (235). Duplication does not explain these.

## Effect on the trees
- Both the ASTRAL and the concatenated tree use the best 80 markers. Genomes with ~48 markers cover few of those 80. They sit in the tree on very little data. Their placement is not reliable.
- 89 genus representatives have duplicated >= 20% (Basidiomycota 44, Ascomycota 27, 7 other phyla 18). 34 of them have another genome in the genus with duplicated < 5% and complete >= 90%.
- The v0 tree (odb10) lost 9 of the same 14 for the same reason (not tested for each).

## Options (not applied; decision needed)
1. Replace high-duplication representatives by a low-duplication genome of the same genus where one exists (34 of 89).
2. Collapse allelic duplicates in the proteomes (one copy per near-identical pair) and rerun the search. Needs a method and a check that it does not remove real paralogs.
3. Keep them and mark the tips as low-marker in the release (flag, with the marker count).
4. Patch the phyling rule (keep the best of two hits). This changes phyling behavior and was not tested.
