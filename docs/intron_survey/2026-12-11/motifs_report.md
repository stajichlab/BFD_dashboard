# De novo 3'-region motif search per phylum (2026-12-11)

Script: `bin/bp_denovo.py`. Input: `introns_AB.parquet` (Tier A + B, 1,997 genomes), introns of length >= 132 nt, at most 2,000 per genome.
The search does not assume the yeast branch-point motif TACTAAC. It counts every 6-mer in the 3' window (positions -60 to -8 from the intron 3' end) and compares it with two controls: a 52-nt window from the 5' side (positions 21 to 72) and the reverse complement of the 3' window.

## Rule (fixed in the script header before the results were viewed)
A 6-mer is a candidate in a phylum when, over genomes (at least 10 per phylum), median[rate(3' window) - max(rate(5' window), rate(reverse complement))] >= 0.02 and median rate(3' window) >= 2 x median control rate. Rate = fraction of introns with at least one occurrence. The margins are my choice. No data justify them over other values.

## Result
Top 8 candidates per phylum, ranked by the rate difference. "Peak" is the start position of the most frequent placement, in nt from the intron 3' end. The last number is the fraction of that 6-mer's 3' window hits within +/-2 nt of the peak.

| phylum | genomes | 6-mer | median rate W3 | median rate control | difference | peak start from 3' end, frac within +/-2 |
|---|---|---|---|---|---|---|
| Aphelidiomycota | 2 | not analysed (<10 genomes) | | | | |
| Ascomycota | 1146 | GCTAAC | 0.135 | 0.006 | 0.129 | 17 nt, 0.36 |
| Ascomycota | 1146 | CTAACA | 0.117 | 0.007 | 0.110 | 15 nt, 0.36 |
| Ascomycota | 1146 | GCTGAC | 0.120 | 0.008 | 0.109 | 16 nt, 0.31 |
| Ascomycota | 1146 | ACTAAC | 0.103 | 0.005 | 0.097 | 17 nt, 0.40 |
| Ascomycota | 1146 | ACTGAC | 0.086 | 0.007 | 0.079 | 16 nt, 0.35 |
| Ascomycota | 1146 | TGCTAA | 0.082 | 0.008 | 0.075 | 17 nt, 0.32 |
| Ascomycota | 1146 | CTGACA | 0.080 | 0.008 | 0.071 | 15 nt, 0.33 |
| Ascomycota | 1146 | TGCTGA | 0.074 | 0.012 | 0.063 | 18 nt, 0.33 |
| Basidiobolomycota | 1 | not analysed (<10 genomes) | | | | |
| Basidiomycota | 563 | GCTGAC | 0.072 | 0.020 | 0.052 | 14 nt, 0.16 |
| Basidiomycota | 563 | ACTGAC | 0.066 | 0.017 | 0.050 | 17 nt, 0.19 |
| Basidiomycota | 563 | TGCTGA | 0.060 | 0.021 | 0.039 | 18 nt, 0.23 |
| Basidiomycota | 563 | CTGACA | 0.052 | 0.016 | 0.036 | 16 nt, 0.27 |
| Basidiomycota | 563 | CTGACT | 0.054 | 0.017 | 0.036 | 16 nt, 0.19 |
| Basidiomycota | 563 | CTGACC | 0.048 | 0.015 | 0.034 | 16 nt, 0.17 |
| Basidiomycota | 563 | TACTGA | 0.045 | 0.013 | 0.032 | 20 nt, 0.23 |
| Basidiomycota | 563 | CTGACG | 0.045 | 0.015 | 0.028 | 16 nt, 0.24 |
| Blastocladiomycota | 11 | ACTGAC | 0.050 | 0.015 | 0.035 | 29 nt, 0.22 |
| Blastocladiomycota | 11 | ACTAAC | 0.034 | 0.009 | 0.030 | 45 nt, 0.11 |
| Blastocladiomycota | 11 | CTGACT | 0.038 | 0.015 | 0.024 | 29 nt, 0.19 |
| Blastocladiomycota | 11 | AACTGA | 0.030 | 0.010 | 0.023 | 34 nt, 0.15 |
| Blastocladiomycota | 11 | CTAATT | 0.040 | 0.015 | 0.022 | 57 nt, 0.10 |
| Blastocladiomycota | 11 | CTGACA | 0.035 | 0.011 | 0.022 | 26 nt, 0.18 |
| Blastocladiomycota | 11 | TTAACT | 0.043 | 0.017 | 0.022 | 44 nt, 0.15 |
| Blastocladiomycota | 11 | CTAACT | 0.026 | 0.009 | 0.021 | 26 nt, 0.14 |
| Calcarisporiellomycota | 1 | not analysed (<10 genomes) | | | | |
| Chytridiomycota | 51 | CTAACC | 0.035 | 0.004 | 0.028 | 31 nt, 0.16 |
| Chytridiomycota | 51 | TCTAAC | 0.032 | 0.005 | 0.027 | 26 nt, 0.21 |
| Chytridiomycota | 51 | ACTGAC | 0.035 | 0.009 | 0.026 | 23 nt, 0.18 |
| Chytridiomycota | 51 | ACTAAC | 0.031 | 0.006 | 0.026 | 26 nt, 0.19 |
| Chytridiomycota | 51 | ACTCAC | 0.032 | 0.008 | 0.022 | 29 nt, 0.18 |
| Chytridiomycota | 51 | TCTGAC | 0.032 | 0.009 | 0.022 | 30 nt, 0.17 |
| Chytridiomycota | 51 | CTGACA | 0.032 | 0.010 | 0.022 | 23 nt, 0.18 |
| Chytridiomycota | 51 | CTAACA | 0.027 | 0.006 | 0.020 | 25 nt, 0.19 |
| Entomophthoromycota | 5 | not analysed (<10 genomes) | | | | |
| Glomeromycota | 22 | none passes the rule | | | | |
| Kickxellomycota | 23 | ACTAAC | 0.051 | 0.007 | 0.045 | 55 nt, 0.16 |
| Kickxellomycota | 23 | TACTAA | 0.060 | 0.010 | 0.041 | 54 nt, 0.16 |
| Kickxellomycota | 23 | TGCTAA | 0.051 | 0.011 | 0.037 | 41 nt, 0.15 |
| Kickxellomycota | 23 | CTAACA | 0.042 | 0.007 | 0.034 | 41 nt, 0.14 |
| Kickxellomycota | 23 | ACTAAA | 0.051 | 0.013 | 0.031 | 48 nt, 0.14 |
| Kickxellomycota | 23 | ACTAAT | 0.048 | 0.013 | 0.029 | 41 nt, 0.14 |
| Kickxellomycota | 23 | AACTAA | 0.043 | 0.011 | 0.028 | 40 nt, 0.13 |
| Kickxellomycota | 23 | GCTAAT | 0.039 | 0.010 | 0.028 | 45 nt, 0.14 |
| Microsporidia | 32 | none passes the rule | | | | |
| Monoblepharomycota | 2 | not analysed (<10 genomes) | | | | |
| Mortierellomycota | 39 | ACTAAC | 0.067 | 0.006 | 0.061 | 39 nt, 0.20 |
| Mortierellomycota | 39 | CTAACA | 0.059 | 0.006 | 0.054 | 39 nt, 0.21 |
| Mortierellomycota | 39 | CTAACC | 0.059 | 0.004 | 0.054 | 38 nt, 0.20 |
| Mortierellomycota | 39 | TCTAAC | 0.055 | 0.006 | 0.049 | 37 nt, 0.19 |
| Mortierellomycota | 39 | ACTGAC | 0.055 | 0.009 | 0.045 | 39 nt, 0.20 |
| Mortierellomycota | 39 | TCTTCT | 0.066 | 0.032 | 0.035 | 23 nt, 0.15 |
| Mortierellomycota | 39 | ACTCAC | 0.046 | 0.011 | 0.035 | 41 nt, 0.19 |
| Mortierellomycota | 39 | GCTAAC | 0.038 | 0.004 | 0.032 | 40 nt, 0.21 |
| Mucoromycota | 80 | TACTAA | 0.043 | 0.018 | 0.025 | 25 nt, 0.17 |
| Mucoromycota | 80 | ACTAAT | 0.041 | 0.016 | 0.024 | 24 nt, 0.16 |
| Mucoromycota | 80 | ACTAAC | 0.032 | 0.012 | 0.022 | 25 nt, 0.19 |
| Mucoromycota | 80 | AACTAA | 0.040 | 0.017 | 0.021 | 26 nt, 0.16 |
| Neocallimastigomycota | 8 | not analysed (<10 genomes) | | | | |
| Olpidiomycota | 1 | not analysed (<10 genomes) | | | | |
| Rozellomycota | 1 | not analysed (<10 genomes) | | | | |
| Zoopagomycota | 8 | not analysed (<10 genomes) | | | | |

## Reading
- The candidates in Ascomycota (GCTAAC, CTAACA, ACTAAC, TGCTAA) share the core CTAAC, which agrees with the yeast branch-point motif TACTAAC. The search did not use that motif. The hits concentrate near 15 to 18 nt from the 3' end (36 to 40% of hits within +/-2 nt of the peak for GCTAAC and ACTAAC).
- Basidiomycota candidates differ: GCTGAC, ACTGAC, CTGACA, CTGACT. They share CTGAC, not CTAAC. This is a different consensus in the same position range (14 to 20 nt). I did not test whether it corresponds to branch points. The result is motif enrichment only.
- Mortierellomycota, Kickxellomycota, Mucoromycota and Chytridiomycota show CTAAC or CTGAC variants, but the peak is farther from the 3' end (Mortierellomycota about 37 to 41 nt, Kickxellomycota 41 to 55 nt, Mucoromycota 24 to 26 nt, Chytridiomycota 23 to 31 nt). These phyla also have longer introns than Ascomycota, so the shift may follow intron length. I did not test that.
- Glomeromycota and Microsporidia: no 6-mer passes the rule. This does not show that they lack a branch-point signal. It shows that no single 6-mer meets this margin in those phyla. Microsporidia introns are few and short, so power is low.
- Phyla with fewer than 10 genomes were not analysed.
- Ascomycota has 1,146 genomes in this set against 563 Basidiomycota. Genome counts reflect the Tier B design (genera with PASA and non-PASA pairs), not the BFD composition.
- Limits: a presence rate of 0.13 for the best 6-mer means most introns have no hit for any single 6-mer. A position-specific model could do better. No dinucleotide-shuffle control was used here. Rates are per genome medians, so genomes with few introns weigh the same as genomes with many.

## 5' interior search (same rule, different window)
Script `bin/bp_denovo.py --target 5p`; output `motifs/bp_denovo_5p_k6.md`. Introns of length >= 200 nt. Target window: intron positions 13 to 64 (just after the 5' splice region). Control windows: positions -112 to -61 from the 3' end (same intron, before the branch-point window) and the reverse complement of the target. Same rule as above (difference >= 0.02 and >= 2-fold).
Result: no 6-mer passes in any phylum with at least 10 genomes (Ascomycota, Basidiomycota, Blastocladiomycota, Chytridiomycota, Glomeromycota, Kickxellomycota, Microsporidia, Mortierellomycota, Mucoromycota). So I found no 6-mer that is enriched just downstream of the 5' splice region relative to the 3'-side control at this margin. This does not exclude position-specific or longer motifs, or elements with a lower rate than 0.02. The control window can hold 3'-end signals (for example a polypyrimidine tract), which would hide a shared motif.
