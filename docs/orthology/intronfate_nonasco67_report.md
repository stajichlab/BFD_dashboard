# intronfate on the core 67 genomes: ortholog families, tiers B and C

Script `bin/orthology/intronfate_summary.py`. Plan and rules: `docs/orthology/intronfate_plan.md`. Tree: candidate tree pruned to the 67 genomes (not a reference tree). Dollo counts depend on the root.

## Tier totals

| tier | families | positions | shared by >= 2 taxa | singleton share | Dollo gains | Dollo losses |
|---|---|---|---|---|---|---|
| B_partial | 85 | 2,848 | 843 | 0.704 | 2,848 | 2,748 |
| C_hog | 374 | 10,434 | 2,861 | 0.726 | 10,434 | 10,673 |

Dollo gives one gain per position by construction, so total gains equal positions. Singleton positions (one taxon) cannot be told apart from annotation errors or lineage-specific gains.

Diagnostics (counts):

- B_partial: no_cds 12506, site_beyond_protein_end 1559, proteins_not_in_alignment 85, present_not_observable 80, protein_id_fallback_transcript 67, source_summary 1, tail_sites_dropped 1
- C_hog: no_cds 12506, site_beyond_protein_end 1559, proteins_not_in_alignment 374, present_not_observable 347, protein_id_fallback_transcript 67, tail_sites_dropped 13, source_summary 1

`no_cds` records are tRNA and similar genes (checked on one genome). Other diagnostics are described in the intronfate docs.

## Tier consistency

Per-branch Dollo losses, tier B against tier C, 133 branches: Spearman rho 0.826 (rule: consistent when rho >= 0.8).
Terminal branches only (67): rho 0.800.
Per-tip retention of shared positions, tier B against tier C (64 tips with data in both): rho 0.898.

## Per-tip retention of shared positions

Retention = positions present / positions observable, among positions present in at least two taxa. It is high where the genome keeps many ancestral introns. It is also lowered by missed introns in the annotation.

### Tier B_partial

Tips with any data: 65. Tips with >= 200 observable shared positions (interpreted): 41. Not interpreted: Amoeboaphelidium occidentale (Aphelidiomycota, 38), Aphelidium insulamus (Aphelidiomycota, 86), Sorochytrium milnesiophthora (Blastocladiomycota, 152), Catenaria anguillulae (Blastocladiomycota, 79), Coelomomyces lativittatus (Blastocladiomycota, 42), Batkoa obscura (Entomophthoromycota, 1), Conidiobolus incongruus (Entomophthoromycota, 4), Dispira simplex (Kickxellomycota, 29), Smittium angustum (Kickxellomycota, 46), Linderina pennispora (Kickxellomycota, 58), Martensiomyces pterosporus (Kickxellomycota, 67), Encephalitozoon romaleae (Microsporidia, 26), Amphiamblys sp. WSBS2006 (Microsporidia, 17), Nematocida ironsii (Microsporidia, 18), Cucumispora dikerogammari (Microsporidia, 17), Hyaloraphidium curvatum (Monoblepharomycota, 140), Gonapodya prolifera (Monoblepharomycota, 123), Caecomyces sp. (Neocallimastigomycota, 185), Olpidium bornovanus (Olpidiomycota, 56), Paramicrosporidium saccamoebae (Rozellomycota, 32), Stylopage hadra (Zoopagomycota, 67), Syncephalis plumigaleata (Zoopagomycota, 93), Piptocephalis tieghemiana (Zoopagomycota, 97), Zoopage sp. CT-All (Zoopagomycota, 119).

Of the interpreted tips:  Median retention 0.389 (min 0.018, max 0.593).

| phylum | tips | median retention |
|---|---|---|
| Glomeromycota | 4 | 0.533 |
| Basidiobolomycota | 1 | 0.512 |
| Neocallimastigomycota | 3 | 0.454 |
| Chytridiomycota | 4 | 0.441 |
| Calcarisporiellomycota | 1 | 0.429 |
| Blastocladiomycota | 1 | 0.415 |
| Mucoromycota | 4 | 0.401 |
| Mortierellomycota | 4 | 0.367 |
| Basidiomycota | 19 | 0.328 |

| phylum | subphylum | interpreted tips | median retention |
|---|---|---|---|
| Basidiobolomycota | Basidiobolomycotina | 1 | 0.512 |
| Basidiomycota | Agaricomycotina | 4 | 0.325 |
| Basidiomycota | Pucciniomycotina | 9 | 0.332 |
| Basidiomycota | Ustilaginomycotina | 4 | 0.049 |
| Basidiomycota | Wallemiomycotina | 2 | 0.369 |
| Blastocladiomycota | Blastocladiomycotina | 1 | 0.415 |
| Calcarisporiellomycota | Calcarisporiellomycotina | 1 | 0.429 |
| Chytridiomycota | Chytridiomycotina | 4 | 0.441 |
| Glomeromycota | Glomeromycotina | 4 | 0.533 |
| Mortierellomycota | Mortierellomycotina | 4 | 0.367 |
| Mucoromycota | Mucoromycotina | 4 | 0.401 |
| Neocallimastigomycota | Neocallimastigomycotina | 3 | 0.454 |

By training class (BUSCO n=22, PASA n=3): Kruskal-Wallis p = 0.155. Training class and lineage are confounded, so this does not separate them.

### Tier C_hog

Tips with any data: 66. Tips with >= 200 observable shared positions (interpreted): 38. Not interpreted: Amoeboaphelidium occidentale (Aphelidiomycota, 42), Aphelidium insulamus (Aphelidiomycota, 60), Sorochytrium milnesiophthora (Blastocladiomycota, 90), Catenaria anguillulae (Blastocladiomycota, 82), Coelomomyces lativittatus (Blastocladiomycota, 63), Paraphysoderma sedebokerense (Blastocladiomycota, 111), Spizellomyces sp. palustris (Chytridiomycota, 98), Synchytrium microbalum (Chytridiomycota, 109), Cladochytrium replicatum (Chytridiomycota, 76), Batrachochytrium salamandrivorans (Chytridiomycota, 97), Conidiobolus incongruus (Entomophthoromycota, 101), Capillidium heterosporum (Entomophthoromycota, 83), Entomophthora muscae (Entomophthoromycota, 70), Smittium angustum (Kickxellomycota, 136), Linderina pennispora (Kickxellomycota, 179), Encephalitozoon romaleae (Microsporidia, 66), Amphiamblys sp. WSBS2006 (Microsporidia, 68), Nematocida ironsii (Microsporidia, 71), Cucumispora dikerogammari (Microsporidia, 33), Hyaloraphidium curvatum (Monoblepharomycota, 39), Gonapodya prolifera (Monoblepharomycota, 38), Piromyces finnis (Neocallimastigomycota, 50), Anaeromyces robustus (Neocallimastigomycota, 52), Neocallimastix sp. constans (Neocallimastigomycota, 49), Caecomyces sp. (Neocallimastigomycota, 35), Olpidium bornovanus (Olpidiomycota, 127), Paramicrosporidium saccamoebae (Rozellomycota, 133), Stylopage hadra (Zoopagomycota, 54).

Of the interpreted tips:  Median retention 0.449 (min 0.033, max 0.802).

| phylum | tips | median retention |
|---|---|---|
| Glomeromycota | 4 | 0.764 |
| Basidiobolomycota | 1 | 0.599 |
| Calcarisporiellomycota | 1 | 0.592 |
| Mucoromycota | 4 | 0.573 |
| Mortierellomycota | 4 | 0.474 |
| Basidiomycota | 19 | 0.399 |
| Zoopagomycota | 3 | 0.287 |
| Kickxellomycota | 2 | 0.046 |

| phylum | subphylum | interpreted tips | median retention |
|---|---|---|---|
| Basidiobolomycota | Basidiobolomycotina | 1 | 0.599 |
| Basidiomycota | Agaricomycotina | 4 | 0.392 |
| Basidiomycota | Pucciniomycotina | 9 | 0.428 |
| Basidiomycota | Ustilaginomycotina | 4 | 0.084 |
| Basidiomycota | Wallemiomycotina | 2 | 0.424 |
| Calcarisporiellomycota | Calcarisporiellomycotina | 1 | 0.592 |
| Glomeromycota | Glomeromycotina | 4 | 0.764 |
| Kickxellomycota | Kickxellomycotina | 2 | 0.046 |
| Mortierellomycota | Mortierellomycotina | 4 | 0.474 |
| Mucoromycota | Mucoromycotina | 4 | 0.573 |
| Zoopagomycota | Zoopagomycotina | 3 | 0.287 |

Too few tips per training class for a test.

## Reading limits

- A missed intron looks like a loss. A false intron looks like a gain. No per-intron junction support exists yet.
- Ascomycota share of family sequences: tier B 0.0% of 1,746, tier C 0.0% of 7,008 (0 of 67 genomes are Ascomycota).
- Rates are per branch of this 67-tip tree and are not lineage rates in BFD.
