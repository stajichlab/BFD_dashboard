# intronfate on the core 98 genomes: ortholog families, tiers B and C

Script `bin/orthology/intronfate_summary.py`. Plan and rules: `docs/orthology/intronfate_plan.md`. Tree: candidate tree pruned to the 98 genomes (not a reference tree). Dollo counts depend on the root.

## Tier totals

| tier | families | positions | shared by >= 2 taxa | singleton share | Dollo gains | Dollo losses |
|---|---|---|---|---|---|---|
| B_partial | 149 | 3,230 | 872 | 0.730 | 3,230 | 3,877 |
| C_hog | 1,965 | 32,033 | 11,191 | 0.651 | 32,033 | 52,891 |

Dollo gives one gain per position by construction, so total gains equal positions. Singleton positions (one taxon) cannot be told apart from annotation errors or lineage-specific gains.

Diagnostics (counts):

- B_partial: no_cds 16111, site_beyond_protein_end 1725, proteins_not_in_alignment 151, present_not_observable 137, protein_id_fallback_transcript 98, tail_sites_dropped 4, source_summary 1
- C_hog: no_cds 16111, proteins_not_in_alignment 1973, site_beyond_protein_end 1725, present_not_observable 1712, protein_id_fallback_transcript 98, tail_sites_dropped 50, source_summary 1

`no_cds` records are tRNA and similar genes (checked on one genome). Other diagnostics are described in the intronfate docs.

## Tier consistency

Per-branch Dollo losses, tier B against tier C, 195 branches: Spearman rho 0.866 (rule: consistent when rho >= 0.8).
Terminal branches only (98): rho 0.868.
Per-tip retention of shared positions, tier B against tier C (78 tips with data in both): rho 0.900.

## Per-tip retention of shared positions

Retention = positions present / positions observable, among positions present in at least two taxa. It is high where the genome keeps many ancestral introns. It is also lowered by missed introns in the annotation.

### Tier B_partial

Tips with any data: 97. Tips with >= 200 observable shared positions (interpreted): 48. Not interpreted: Amoeboaphelidium occidentale (Aphelidiomycota, 24), Aphelidium insulamus (Aphelidiomycota, 28), Basidiobolus sp. ARSEF 9891 (Basidiobolomycota, 86), Melampsora americana (Basidiomycota, 193), Malassezia furfur (Basidiomycota, 199), Sorochytrium milnesiophthora (Blastocladiomycota, 56), Catenaria anguillulae (Blastocladiomycota, 64), Coelomomyces lativittatus (Blastocladiomycota, 46), Paraphysoderma sedebokerense (Blastocladiomycota, 81), Calcarisporiella thermophila (Calcarisporiellomycota, 83), Spizellomyces sp. palustris (Chytridiomycota, 77), Synchytrium microbalum (Chytridiomycota, 37), Cladochytrium replicatum (Chytridiomycota, 56), Batrachochytrium salamandrivorans (Chytridiomycota, 52), Batkoa obscura (Entomophthoromycota, 2), Conidiobolus incongruus (Entomophthoromycota, 4), Capillidium heterosporum (Entomophthoromycota, 4), Diversispora epigaea (Glomeromycota, 84), Oehlia diaphana (Glomeromycota, 98), Geosiphon pyriformis (Glomeromycota, 61), Gigaspora rosea (Glomeromycota, 88), Dispira simplex (Kickxellomycota, 13), Smittium angustum (Kickxellomycota, 12), Linderina pennispora (Kickxellomycota, 34), Martensiomyces pterosporus (Kickxellomycota, 38), Encephalitozoon romaleae (Microsporidia, 25), Amphiamblys sp. WSBS2006 (Microsporidia, 26), Nematocida ironsii (Microsporidia, 25), Cucumispora dikerogammari (Microsporidia, 26), Hyaloraphidium curvatum (Monoblepharomycota, 38), Gonapodya prolifera (Monoblepharomycota, 36), Gryganskiella cystojenkinii (Mortierellomycota, 86), Cryptocalciella humilis (Mortierellomycota, 128), Benniella sp. (Mortierellomycota, 129), Actinomortierella wolfii (Mortierellomycota, 111), Bifiguratus adelaidae (Mucoromycota, 124), Mycotypha africana (Mucoromycota, 112), Gongronella sp. w5 (Mucoromycota, 108), Umbelopsis vinacea (Mucoromycota, 124), Piromyces finnis (Neocallimastigomycota, 40), Anaeromyces robustus (Neocallimastigomycota, 41), Neocallimastix sp. constans (Neocallimastigomycota, 51), Caecomyces sp. (Neocallimastigomycota, 32), Olpidium bornovanus (Olpidiomycota, 22), Paramicrosporidium saccamoebae (Rozellomycota, 24), Stylopage hadra (Zoopagomycota, 22), Syncephalis plumigaleata (Zoopagomycota, 74), Piptocephalis tieghemiana (Zoopagomycota, 56), Zoopage sp. CT-All (Zoopagomycota, 39).

Of the interpreted tips:  Median retention 0.246 (min 0.012, max 0.514).

| phylum | tips | median retention |
|---|---|---|
| Basidiomycota | 17 | 0.278 |
| Ascomycota | 31 | 0.224 |

| phylum | subphylum | interpreted tips | median retention |
|---|---|---|---|
| Ascomycota | Antarctolithicomycotina | 1 | 0.038 |
| Ascomycota | Pezizomycotina | 17 | 0.311 |
| Ascomycota | Saccharomycotina | 7 | 0.119 |
| Ascomycota | Taphrinomycotina | 6 | 0.166 |
| Basidiomycota | Agaricomycotina | 4 | 0.297 |
| Basidiomycota | Pucciniomycotina | 8 | 0.263 |
| Basidiomycota | Ustilaginomycotina | 3 | 0.027 |
| Basidiomycota | Wallemiomycotina | 2 | 0.303 |

By training class (BUSCO n=41, PASA n=4): Kruskal-Wallis p = 0.151. Training class and lineage are confounded, so this does not separate them.

### Tier C_hog

Tips with any data: 79. Tips with >= 200 observable shared positions (interpreted): 52. Not interpreted: Amoeboaphelidium occidentale (Aphelidiomycota, 75), Aphelidium insulamus (Aphelidiomycota, 92), Sorochytrium milnesiophthora (Blastocladiomycota, 176), Catenaria anguillulae (Blastocladiomycota, 101), Coelomomyces lativittatus (Blastocladiomycota, 85), Paraphysoderma sedebokerense (Blastocladiomycota, 141), Spizellomyces sp. palustris (Chytridiomycota, 154), Synchytrium microbalum (Chytridiomycota, 157), Cladochytrium replicatum (Chytridiomycota, 117), Batrachochytrium salamandrivorans (Chytridiomycota, 143), Conidiobolus incongruus (Entomophthoromycota, 93), Capillidium heterosporum (Entomophthoromycota, 107), Entomophthora muscae (Entomophthoromycota, 81), Smittium angustum (Kickxellomycota, 165), Linderina pennispora (Kickxellomycota, 177), Encephalitozoon romaleae (Microsporidia, 52), Amphiamblys sp. WSBS2006 (Microsporidia, 85), Nematocida ironsii (Microsporidia, 40), Cucumispora dikerogammari (Microsporidia, 52), Hyaloraphidium curvatum (Monoblepharomycota, 149), Gonapodya prolifera (Monoblepharomycota, 110), Piromyces finnis (Neocallimastigomycota, 101), Anaeromyces robustus (Neocallimastigomycota, 130), Neocallimastix sp. constans (Neocallimastigomycota, 107), Caecomyces sp. (Neocallimastigomycota, 87), Paramicrosporidium saccamoebae (Rozellomycota, 164), Stylopage hadra (Zoopagomycota, 61).

Of the interpreted tips:  Median retention 0.273 (min 0.023, max 0.596).

| phylum | tips | median retention |
|---|---|---|
| Basidiomycota | 19 | 0.325 |
| Ascomycota | 31 | 0.255 |
| Zoopagomycota | 1 | 0.197 |
| Kickxellomycota | 1 | 0.023 |

| phylum | subphylum | interpreted tips | median retention |
|---|---|---|---|
| Ascomycota | Antarctolithicomycotina | 1 | 0.060 |
| Ascomycota | Pezizomycotina | 17 | 0.357 |
| Ascomycota | Saccharomycotina | 7 | 0.124 |
| Ascomycota | Taphrinomycotina | 6 | 0.208 |
| Basidiomycota | Agaricomycotina | 4 | 0.314 |
| Basidiomycota | Pucciniomycotina | 9 | 0.330 |
| Basidiomycota | Ustilaginomycotina | 4 | 0.081 |
| Basidiomycota | Wallemiomycotina | 2 | 0.335 |
| Kickxellomycota | Kickxellomycotina | 1 | 0.023 |
| Zoopagomycota | Zoopagomycotina | 1 | 0.197 |

By training class (BUSCO n=43, PASA n=4): Kruskal-Wallis p = 0.118. Training class and lineage are confounded, so this does not separate them.

## Reading limits

- A missed intron looks like a loss. A false intron looks like a gain. No per-intron junction support exists yet.
- Ascomycota share of family sequences: tier B 76.9% of 4,972, tier C 88.7% of 62,619 (31 of 98 genomes are Ascomycota).
- Rates are per branch of this 98-tip tree and are not lineage rates in BFD.
