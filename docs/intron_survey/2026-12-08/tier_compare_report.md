# Tier A and Tier B comparison (2026-12-08)

Margins fixed before viewing results: frac_gtag +/-0.01, frac_3n +/-0.02, log2_len_med +/-0.15, introns_per_tx +/-0.3, gc_mean +/-1.0.

## Tier A: per phylum (genome-level medians)

| phylum | n | median intron len (nt) | frac 3n | frac GT-AG | introns per transcript | mean GC |
|---|---|---|---|---|---|---|
| Ascomycota | 195 | 59 | 0.314 | 0.991 | 2.37 | 45.2 |
| Basidiomycota | 91 | 57 | 0.316 | 0.990 | 5.25 | 48.3 |
| Mucoromycota | 40 | 64 | 0.324 | 0.988 | 4.51 | 31.4 |
| Chytridiomycota | 36 | 66 | 0.316 | 0.994 | 4.50 | 42.3 |
| Microsporidia | 30 | 58 | 0.279 | 0.988 | 2.10 | 36.2 |
| Glomeromycota | 15 | 82 | 0.350 | 0.990 | 3.96 | 23.9 |
| Kickxellomycota | 15 | 138 | 0.337 | 0.974 | 2.45 | 41.8 |
| Mortierellomycota | 14 | 106 | 0.326 | 0.987 | 3.54 | 41.1 |
| Zoopagomycota | 8 | 50 | 0.304 | 0.980 | 4.64 | 46.0 |
| Blastocladiomycota | 6 | 74 | 0.324 | 0.989 | 3.10 | 52.3 |
| Neocallimastigomycota | 5 | 127 | 0.332 | 0.990 | 5.23 | 13.3 |
| Entomophthoromycota | 5 | 52 | 0.328 | 0.995 | 4.14 | 21.8 |
| Aphelidiomycota | 2 | 46 | 0.300 | 0.974 | 3.14 | 37.2 |
| Monoblepharomycota | 2 | 64 | 0.313 | 0.990 | 4.61 | 56.1 |
| Rozellomycota | 1 | 32 | 0.298 | 0.995 | 2.18 | 40.3 |
| Olpidiomycota | 1 | 139 | 0.344 | 1.000 | 2.73 | 56.1 |
| Calcarisporiellomycota | 1 | 69 | 0.323 | 0.993 | 4.17 | 36.7 |
| Basidiobolomycota | 1 | 61 | 0.314 | 0.994 | 4.23 | 42.7 |

## Tier A: annotation class composition by phylum

| phylum | PASA | BUSCO | reuse | other |
|---|---|---|---|---|
| Ascomycota | 17 | 175 | 2 | 1 |
| Basidiomycota | 14 | 75 | 0 | 2 |
| Mucoromycota | 9 | 31 | 0 | 0 |
| Mortierellomycota | 6 | 8 | 0 | 0 |
| Kickxellomycota | 4 | 11 | 0 | 0 |
| Chytridiomycota | 3 | 33 | 0 | 0 |
| Glomeromycota | 2 | 11 | 0 | 2 |
| Blastocladiomycota | 2 | 4 | 0 | 0 |
| Microsporidia | 1 | 26 | 3 | 0 |
| Olpidiomycota | 0 | 1 | 0 | 0 |
| Calcarisporiellomycota | 0 | 1 | 0 | 0 |
| Rozellomycota | 0 | 1 | 0 | 0 |
| Neocallimastigomycota | 0 | 5 | 0 | 0 |
| Entomophthoromycota | 0 | 5 | 0 | 0 |
| Monoblepharomycota | 0 | 2 | 0 | 0 |
| Zoopagomycota | 0 | 8 | 0 | 0 |
| Basidiobolomycota | 0 | 1 | 0 | 0 |
| Aphelidiomycota | 0 | 2 | 0 | 0 |

## Tier A: splice-site pair fractions per phylum (Tier A genomes, summed introns)

| phylum | introns | GT-AG | GC-AG | AT-AC | other |
|---|---|---|---|---|---|
| Basidiomycota | 4404374 | 0.9875 | 0.0125 | 0.00000 | 0.0000 |
| Ascomycota | 3104739 | 0.9903 | 0.0097 | 0.00000 | 0.0000 |
| Mucoromycota | 1933639 | 0.9857 | 0.0143 | 0.00000 | 0.0000 |
| Chytridiomycota | 1594576 | 0.9925 | 0.0075 | 0.00000 | 0.0000 |
| Glomeromycota | 1238644 | 0.9895 | 0.0105 | 0.00000 | 0.0000 |
| Mortierellomycota | 493281 | 0.9859 | 0.0141 | 0.00000 | 0.0000 |
| Neocallimastigomycota | 383509 | 0.9879 | 0.0121 | 0.00000 | 0.0000 |
| Zoopagomycota | 221550 | 0.9795 | 0.0205 | 0.00000 | 0.0000 |
| Entomophthoromycota | 204428 | 0.9939 | 0.0061 | 0.00000 | 0.0000 |
| Blastocladiomycota | 181072 | 0.9904 | 0.0096 | 0.00000 | 0.0000 |
| Kickxellomycota | 156661 | 0.9783 | 0.0217 | 0.00000 | 0.0000 |
| Monoblepharomycota | 109076 | 0.9915 | 0.0085 | 0.00000 | 0.0000 |
| Basidiobolomycota | 46584 | 0.9941 | 0.0059 | 0.00000 | 0.0000 |
| Microsporidia | 42472 | 0.9887 | 0.0113 | 0.00000 | 0.0000 |
| Aphelidiomycota | 35917 | 0.9662 | 0.0338 | 0.00000 | 0.0000 |
| Calcarisporiellomycota | 35749 | 0.9925 | 0.0075 | 0.00000 | 0.0000 |
| Olpidiomycota | 9572 | 1.0000 | 0.0000 | 0.00000 | 0.0000 |
| Rozellomycota | 4805 | 0.9946 | 0.0054 | 0.00000 | 0.0000 |

## Tier B: PASA minus non-PASA, mean of within-genus differences (genus-level bootstrap 95% interval; agree = interval inside the margin)

| set | genera | frac_gtag | frac_3n | log2_len_med | introns_per_tx | gc_mean |
|---|---|---|---|---|---|---|
| all phyla, non-PASA = all | 336 | -0.002 [-0.003,-0.002] agree | -0.000 [-0.003,+0.002] agree | -0.071 [-0.108,-0.036] agree | -0.043 [-0.083,-0.007] agree | -0.352 [-0.623,-0.073] agree |
| all phyla, non-PASA = BUSCO | 268 | -0.003 [-0.004,-0.002] agree | +0.002 [-0.001,+0.006] agree | -0.107 [-0.155,-0.061] differ | -0.037 [-0.077,+0.002] agree | -0.369 [-0.705,-0.033] agree |
| all phyla, non-PASA = ab-initio-reuse | 175 | +0.000 [-0.001,+0.001] agree | -0.006 [-0.013,-0.000] agree | -0.021 [-0.067,+0.017] agree | -0.003 [-0.051,+0.031] agree | -0.148 [-0.480,+0.155] agree |
| Ascomycota | 200 | -0.002 [-0.002,-0.001] agree | +0.001 [-0.002,+0.005] agree | -0.107 [-0.166,-0.056] differ | -0.015 [-0.035,+0.005] agree | -0.134 [-0.451,+0.211] agree |
| Basidiomycota | 101 | -0.003 [-0.004,-0.002] agree | -0.001 [-0.004,+0.002] agree | -0.019 [-0.058,+0.014] agree | -0.067 [-0.141,+0.006] agree | -0.723 [-1.173,-0.327] differ |
| Mucoromycota | 14 | -0.001 [-0.002,+0.000] agree | -0.009 [-0.027,+0.001] differ | +0.066 [+0.004,+0.174] differ | -0.326 [-0.895,-0.003] differ | -0.237 [-0.939,+0.275] agree |

Phyla with fewer than 10 paired genera are not reported: Mortierellomycota (8), Chytridiomycota (4), Kickxellomycota (3), Glomeromycota (2), Blastocladiomycota (2), Microsporidia (1), Neocallimastigomycota (1).
