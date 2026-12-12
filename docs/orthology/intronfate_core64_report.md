# intronfate on the core 64 genomes: ortholog families, tiers B and C

Script `bin/orthology/intronfate_summary.py`. Plan and rules: `docs/orthology/intronfate_plan.md`. Tree: candidate tree pruned to the 64 genomes (not a reference tree). Dollo counts depend on the root.

## Tier totals

| tier | families | positions | shared by >= 2 taxa | singleton share | Dollo gains | Dollo losses |
|---|---|---|---|---|---|---|
| B_partial | 333 | 5,018 | 1,355 | 0.730 | 5,018 | 4,644 |
| C_hog | 3,190 | 39,363 | 14,616 | 0.629 | 39,363 | 54,131 |

Dollo gives one gain per position by construction, so total gains equal positions. Singleton positions (one taxon) cannot be told apart from annotation errors or lineage-specific gains.

Diagnostics (counts):

- B_partial: no_cds 9783, site_beyond_protein_end 739, proteins_not_in_alignment 342, present_not_observable 258, protein_id_fallback_transcript 64, tail_sites_dropped 2, source_summary 1
- C_hog: no_cds 9783, proteins_not_in_alignment 3213, present_not_observable 2498, site_beyond_protein_end 739, protein_id_fallback_transcript 64, tail_sites_dropped 63, source_summary 1

`no_cds` records are tRNA and similar genes (checked on one genome). Other diagnostics are described in the intronfate docs.

## Tier consistency

Per-branch Dollo losses, tier B against tier C, 127 branches: Spearman rho 0.797 (rule: consistent when rho >= 0.8).
Terminal branches only (64): rho 0.806.
Per-tip retention of shared positions, tier B against tier C: rho 0.257.

## Per-tip retention of shared positions

Retention = positions present / positions observable, among positions present in at least two taxa. It is high where the genome keeps many ancestral introns. It is also lowered by missed introns in the annotation.

### Tier B_partial

Tips with any data: 64. Tips with >= 200 observable shared positions (interpreted): 54. Not interpreted: Aphelidium insulamus (Aphelidiomycota, 181), Entomophthora muscae (Entomophthoromycota, 106), Martensiomyces pterosporus (Kickxellomycota, 170), Encephalitozoon romaleae (Microsporidia, 40), Neocallimastix sp. constans (Neocallimastigomycota, 186), Olpidium bornovanus (Olpidiomycota, 73), Paramicrosporidium saccamoebae (Rozellomycota, 50), Syncephalis plumigaleata (Zoopagomycota, 119), Dispira simplex (Kickxellomycota, 111), Smittium angustum (Kickxellomycota, 74).

Of the interpreted tips:  Median retention 0.286 (min 0.029, max 0.482).

| phylum | tips | median retention |
|---|---|---|
| Glomeromycota | 1 | 0.403 |
| Mucoromycota | 1 | 0.324 |
| Mortierellomycota | 1 | 0.309 |
| Basidiobolomycota | 1 | 0.308 |
| Blastocladiomycota | 1 | 0.306 |
| Ascomycota | 29 | 0.304 |
| Chytridiomycota | 1 | 0.295 |
| Basidiomycota | 17 | 0.261 |
| Calcarisporiellomycota | 1 | 0.225 |
| Monoblepharomycota | 1 | 0.106 |

By training class (BUSCO n=49, PASA n=5): Kruskal-Wallis p = 0.238. Training class and lineage are confounded, so this does not separate them.

### Tier C_hog

Tips with any data: 64. Tips with >= 200 observable shared positions (interpreted): 46. Not interpreted: Aphelidium insulamus (Aphelidiomycota, 29), Basidiobolus sp. ARSEF 9891 (Basidiobolomycota, 33), Paraphysoderma sedebokerense (Blastocladiomycota, 38), Calcarisporiella thermophila (Calcarisporiellomycota, 66), Spizellomyces sp. palustris (Chytridiomycota, 91), Entomophthora muscae (Entomophthoromycota, 14), Oehlia diaphana (Glomeromycota, 75), Martensiomyces pterosporus (Kickxellomycota, 51), Encephalitozoon romaleae (Microsporidia, 4), Hyaloraphidium curvatum (Monoblepharomycota, 49), Benniella sp. (Mortierellomycota, 71), Umbelopsis vinacea (Mucoromycota, 68), Neocallimastix sp. constans (Neocallimastigomycota, 13), Olpidium bornovanus (Olpidiomycota, 16), Paramicrosporidium saccamoebae (Rozellomycota, 34), Syncephalis plumigaleata (Zoopagomycota, 36), Dispira simplex (Kickxellomycota, 14), Smittium angustum (Kickxellomycota, 17).

Of the interpreted tips:  Median retention 0.379 (min 0.020, max 0.672).

| phylum | tips | median retention |
|---|---|---|
| Basidiomycota | 17 | 0.387 |
| Ascomycota | 29 | 0.370 |

By training class (BUSCO n=42, PASA n=4): Kruskal-Wallis p = 0.0561. Training class and lineage are confounded, so this does not separate them.

## Reading limits

- A missed intron looks like a loss. A false intron looks like a gain. No per-intron junction support exists yet.
- Sequence coverage is skewed to Ascomycota: 83% of tier B sequences and 97.8% of tier C sequences are from Ascomycota (29 of 64 genomes). Tier C says little about non-Ascomycota lineages.
- One genome per class. Rates are per branch of this 64-tip tree and are not lineage rates in BFD.
