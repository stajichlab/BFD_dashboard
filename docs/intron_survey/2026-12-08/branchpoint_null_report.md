# Branch-point candidate search against null controls, Tier A (2026-12-08)

Script: `bin/branchpoint_null.py`. It tests the TACTAAC-like candidate search in `signal_report.md` against three controls. Input: Tier A introns of length >= 132 nt, at most 2,000 per genome, 468 genomes. Seed 1.

## Design (the decision rule was written in the script before the first run)
- Real window: introns positions -60..-8 from the 3' end (52 nt; 46 seven-mer start positions).
- Controls: (rc) same window of the reverse-complemented intron; (five) a 52-nt window from the 5' side of the same intron (positions 21..72); (shuf) the real window with bases shuffled.
- Statistic: fraction of introns with a 7-mer of at most 1 mismatch to TACTAAC.
- Rule: a phylum shows signal above the null if its median over genomes of (real rate - highest control rate) is at least 0.02.
- The margin is my choice. I have no data that justify 0.02 over another value. Phyla near the margin (Chytridiomycota 0.023, Zoopagomycota 0.024) are not firm.

## Result (median over genomes)
| Phylum | Genomes | Real | rc | five | shuf | Margin | Above null (>=0.02) |
|---|---|---|---|---|---|---|---|
| Ascomycota | 195 | 0.243 | 0.031 | 0.035 | 0.083 | 0.164 | yes |
| Basidiomycota | 91 | 0.098 | 0.024 | 0.038 | 0.068 | 0.032 | yes |
| Mucoromycota | 40 | 0.142 | 0.054 | 0.071 | 0.094 | 0.047 | yes |
| Chytridiomycota | 36 | 0.104 | 0.032 | 0.032 | 0.086 | 0.023 | yes (near margin) |
| Microsporidia | 30 | 0.065 | 0.064 | 0.064 | 0.094 | -0.047 | no |
| Glomeromycota | 15 | 0.125 | 0.079 | 0.086 | 0.114 | 0.006 | no |
| Kickxellomycota | 15 | 0.188 | 0.047 | 0.070 | 0.095 | 0.072 | yes (see edge note) |
| Mortierellomycota | 14 | 0.179 | 0.025 | 0.033 | 0.089 | 0.099 | yes |
| Zoopagomycota | 8 | 0.111 | 0.035 | 0.041 | 0.084 | 0.024 | yes (near margin) |
| Blastocladiomycota | 6 | 0.092 | 0.016 | 0.031 | 0.067 | 0.029 | yes |
| Entomophthoromycota | 5 | 0.172 | 0.090 | 0.096 | 0.115 | 0.046 | yes |
| Neocallimastigomycota | 5 | 0.089 | 0.061 | 0.071 | 0.086 | 0.008 | no |
| Monoblepharomycota | 2 | 0.051 | 0.021 | 0.019 | 0.057 | -0.006 | no |
| Aphelidiomycota, Calcarisporiellomycota, Basidiobolomycota | 2, 1, 1 | | | | | 0.030, 0.045, 0.141 | yes, but 1 to 2 genomes: not conclusive |
| Rozellomycota, Olpidiomycota | 1, 1 | | | | | -0.005, -0.008 | no (1 genome each) |

All 468 genomes together: real 0.156, rc 0.034, five 0.039, shuf 0.083. Exact TACTAAC rates and per-genome values are in `Fungi_BFD_runs/analysis/intron_survey/2026-12-08/branchpoint_null_A_genome.tsv`.

## Reading
- The earlier concern holds in part: with 2 mismatches about 65% of real introns and 36% of reverse-complement introns have a hit. The 2-mismatch hit rate is not informative. Use the 1-mismatch rate.
- The shuffled window is the strongest control in most phyla. This points to window composition (AT-rich or low complexity), not only to motif order. The margin over shuffle is the fair test.
- Ascomycota is the clear case: margin 0.164, 183 of 195 genomes above 0.02. The hits concentrate at one position, about 17 nt from the intron 3' end (34 times the 5' control at the same start position). This fits a branch-point signal, but it is still a motif-similarity result, not a branch-point call.
- Basidiomycota, Mucoromycota, Mortierellomycota and Kickxellomycota also pass. Chytridiomycota and Zoopagomycota pass by 0.003 to 0.004 only.
- Microsporidia, Glomeromycota, Neocallimastigomycota and Monoblepharomycota do not pass. This does **not** show that they lack branch points. It shows that the yeast motif does not separate their introns from the controls. Their consensus may differ. Microsporidia introns are few and short, so power is also low.
- Edge note: Kickxellomycota hits peak at 7-mer start 4 (56 nt from the 3' end), near the window edge. Check this before use.
- I did not test a dinucleotide-preserving shuffle. Mononucleotide shuffle only.
