# Intron trends across BFD (2026-12-11)

Script `bin/intron_trends.py`. Genomes: 18984 (after exclusion list, n_introns >= 1000), 1601 genera, 69 classes, 16 phyla.
Annotation class: BUSCO 7671, ab-initio-reuse 5916, PASA 4624, other 565, own-reuse-BUSCO 160, PASA+ab-initio-reuse 48.

The decision rules are in the script header and were fixed before the results were viewed. Correlations are descriptive: no phylogenetic control, genera are not independent.

## Per class (classes with >= 10 genomes; medians over genomes)

| class | genomes | genera | median intron len | q05 | q95 | frac 3n | frac GC-AG | introns/transcript | intron GC % | frac < 64 nt |
|---|---|---|---|---|---|---|---|---|---|---|
| Sordariomycetes | 6065 | 279 | 61 | 48 | 174 | 0.318 | 0.0116 | 2.34 | 46.0 | 0.567 |
| Eurotiomycetes | 3272 | 75 | 59 | 48 | 122 | 0.315 | 0.0067 | 2.66 | 43.8 | 0.630 |
| Dothideomycetes | 2798 | 216 | 55 | 47 | 181 | 0.311 | 0.0123 | 2.19 | 48.2 | 0.709 |
| Agaricomycetes | 1944 | 325 | 54 | 47 | 101 | 0.311 | 0.0119 | 5.34 | 45.6 | 0.828 |
| Pichiomycetes | 613 | 50 | 73 | 23 | 653 | 0.283 | 0.0151 | 1.26 | 38.0 | 0.417 |
| Tremellomycetes | 562 | 36 | 55 | 46 | 97 | 0.322 | 0.0174 | 5.46 | 47.6 | 0.767 |
| Lecanoromycetes | 468 | 165 | 56 | 47 | 164 | 0.305 | 0.0093 | 2.61 | 46.1 | 0.696 |
| Leotiomycetes | 439 | 96 | 57 | 47 | 192 | 0.318 | 0.0106 | 2.46 | 40.4 | 0.626 |
| Saccharomycetes | 400 | 32 | 68 | 30 | 526 | 0.307 | 0.0099 | 1.32 | 36.3 | 0.437 |
| Microbotryomycetes | 321 | 13 | 73 | 59 | 142 | 0.322 | 0.0209 | 5.46 | 57.3 | 0.160 |
| Dipodascomycetes | 295 | 18 | 71 | 46 | 357 | 0.319 | 0.0067 | 1.47 | 39.6 | 0.357 |
| Mucoromycetes | 279 | 36 | 58 | 49 | 87 | 0.324 | 0.0126 | 3.80 | 29.0 | 0.755 |
| Pezizomycetes | 174 | 31 | 63 | 49 | 189 | 0.321 | 0.0082 | 3.01 | 43.1 | 0.523 |
| Kickxellomycetes | 158 | 7 | 94 | 25 | 580 | 0.277 | 0.0375 | 1.47 | 45.2 | 0.295 |
| Pucciniomycetes | 145 | 7 | 80 | 50 | 613 | 0.334 | 0.0068 | 4.28 | 40.9 | 0.147 |
| Ustilaginomycetes | 135 | 15 | 98 | 72 | 654 | 0.330 | 0.0053 | 1.59 | 49.4 | 0.018 |
| Mortierellomycetes | 100 | 14 | 105 | 80 | 413 | 0.326 | 0.0141 | 3.51 | 40.9 | 0.011 |
| Exobasidiomycetes | 91 | 16 | 81 | 64 | 150 | 0.319 | 0.0051 | 3.28 | 50.4 | 0.046 |
| Malasseziomycetes | 79 | 1 | 29 | 23 | 117 | 0.278 | 0.0179 | 2.08 | 53.0 | 0.902 |
| Chytridiomycetes | 79 | 35 | 67 | 52 | 154 | 0.317 | 0.0062 | 4.40 | 41.4 | 0.384 |
| Orbiliomycetes | 67 | 6 | 72 | 54 | 179 | 0.324 | 0.0055 | 2.89 | 38.7 | 0.279 |
| Schizosaccharomycetes | 67 | 1 | 56 | 39 | 237 | 0.321 | 0.0023 | 2.15 | 29.1 | 0.606 |
| Glomeromycetes | 59 | 15 | 78 | 58 | 318 | 0.344 | 0.0106 | 4.01 | 21.7 | 0.091 |
| Lipomycetes | 59 | 7 | 55 | 47 | 111 | 0.322 | 0.0072 | 2.57 | 40.1 | 0.786 |
| Wallemiomycetes | 51 | 1 | 46 | 42 | 54 | 0.309 | 0.0047 | 3.17 | 34.9 | 0.969 |
| Neocallimastigomycetes | 25 | 5 | 124 | 29 | 428 | 0.328 | 0.0103 | 4.59 | 15.8 | 0.166 |
| Cystobasidiomycetes | 24 | 5 | 68 | 54 | 142 | 0.324 | 0.0062 | 4.98 | 47.0 | 0.352 |
| Taphrinomycetes | 22 | 3 | 47 | 42 | 92 | 0.294 | 0.0078 | 1.84 | 45.6 | 0.904 |
| Basidiobolomycetes | 18 | 1 | 64 | 54 | 98 | 0.315 | 0.0055 | 4.04 | 33.8 | 0.476 |
| Umbelopsidomycetes | 15 | 1 | 69 | 58 | 113 | 0.324 | 0.0112 | 4.80 | 36.3 | 0.239 |
| Geoglossomycetes | 12 | 6 | 61 | 48 | 164 | 0.312 | 0.0100 | 2.95 | 45.6 | 0.556 |
| Blastocladiomycetes | 11 | 5 | 76 | 61 | 391 | 0.322 | 0.0108 | 3.06 | 51.1 | 0.069 |
| Arthoniomycetes | 11 | 8 | 59 | 48 | 213 | 0.308 | 0.0086 | 2.35 | 48.3 | 0.619 |
| Pneumocystomycetes | 11 | 1 | 45 | 40 | 75 | 0.326 | 0.0100 | 5.60 | 19.6 | 0.937 |
| Harpellomycetes | 11 | 4 | 102 | 55 | 270 | 0.337 | 0.0149 | 3.13 | 26.7 | 0.105 |
| Zoopagomycetes | 11 | 8 | 58 | 45 | 112 | 0.307 | 0.0242 | 4.70 | 46.8 | 0.660 |
| Entomophthoromycetes | 10 | 7 | 52 | 42 | 176 | 0.328 | 0.0059 | 3.90 | 21.8 | 0.832 |

## Correlations (Spearman rho on genus medians; 95% genus-bootstrap interval; within-genus rho on centred values)

| set | x | y | genera | rho | 95% interval | notable (|rho|>=0.3, interval excludes 0) | within-genus rho (genera) |
|---|---|---|---|---|---|---|---|
| all | log2_len | log10_genome | 1601 | -0.083 | [-0.140, -0.030] | no | 0.035 (623) |
| all | log2_len | genome_gc | 1601 | 0.023 | [-0.030, 0.071] | no | -0.110 (623) |
| all | log2_len | gc_mean | 1601 | 0.015 | [-0.036, 0.067] | no | -0.141 (623) |
| all | log2_len | introns_per_tx | 1601 | -0.222 | [-0.275, -0.175] | no | -0.017 (623) |
| all | introns_per_tx | log10_genome | 1601 | 0.316 | [0.266, 0.363] | yes | 0.168 (623) |
| all | gc_mean | genome_gc | 1601 | 0.849 | [0.825, 0.872] | yes | 0.482 (623) |
| all | frac_3n | log2_len | 1601 | 0.522 | [0.473, 0.563] | yes | 0.316 (623) |
| all | frac_gcag | log2_len | 1601 | -0.229 | [-0.284, -0.179] | no | -0.114 (623) |
| all | frac_lt64 | log10_genome | 1601 | 0.125 | [0.069, 0.180] | no | -0.117 (623) |
| PASA | log2_len | log10_genome | 336 | -0.113 | [-0.221, 0.005] | no | -0.069 (162) |
| PASA | log2_len | genome_gc | 336 | -0.069 | [-0.174, 0.047] | no | -0.036 (162) |
| PASA | log2_len | gc_mean | 336 | -0.104 | [-0.206, 0.004] | no | -0.139 (162) |
| PASA | log2_len | introns_per_tx | 336 | -0.123 | [-0.234, -0.018] | no | 0.035 (162) |
| PASA | introns_per_tx | log10_genome | 336 | 0.229 | [0.117, 0.335] | no | -0.129 (162) |
| PASA | gc_mean | genome_gc | 336 | 0.883 | [0.845, 0.913] | yes | 0.402 (162) |
| PASA | frac_3n | log2_len | 336 | 0.562 | [0.469, 0.642] | yes | 0.265 (162) |
| PASA | frac_gcag | log2_len | 336 | -0.350 | [-0.451, -0.240] | yes | -0.092 (162) |
| PASA | frac_lt64 | log10_genome | 336 | 0.192 | [0.084, 0.296] | no | -0.134 (162) |
