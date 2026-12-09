# Splice-site and branch-point candidates, Tier A (2026-12-08)

At most 5,000 introns per genome (first 5,000 in file order, which is a hash order). 5'ss positions are intron positions 1-12 (GT = 1-2). 3'ss positions are the last 30 nt.

## 5' splice site: information (bits) at positions 3-8 (after GT)

| phylum | genomes | 3 | 4 | 5 | 6 | 7 | 8 | top base per position |
|---|---|---|---|---|---|---|---|---|
| Ascomycota | 195 | 0.65 | 0.24 | 1.13 | 0.44 | 0.02 | 0.03 | AAGTTT |
| Basidiomycota | 91 | 0.39 | 0.30 | 1.32 | 0.66 | 0.01 | 0.03 | GAGTCT |
| Mucoromycota | 40 | 1.29 | 0.71 | 0.46 | 0.22 | 0.12 | 0.11 | AAGTAA |
| Chytridiomycota | 36 | 0.52 | 0.20 | 0.51 | 0.22 | 0.03 | 0.03 | AAGTTT |
| Microsporidia | 30 | 0.05 | 0.07 | 0.10 | 0.10 | 0.13 | 0.13 | AAAAAA |
| Glomeromycota | 15 | 0.65 | 0.37 | 0.21 | 0.33 | 0.23 | 0.23 | AAGTAT |
| Kickxellomycota | 15 | 0.79 | 0.47 | 0.50 | 0.28 | 0.05 | 0.02 | AAGTAT |
| Mortierellomycota | 14 | 1.30 | 0.43 | 0.63 | 0.14 | 0.02 | 0.02 | AAGTAT |
| Zoopagomycota | 8 | 0.89 | 0.12 | 0.36 | 0.23 | 0.01 | 0.02 | AAGTTT |
| Blastocladiomycota | 6 | 0.58 | 0.38 | 0.65 | 0.25 | 0.05 | 0.06 | ACGTTT |
| Neocallimastigomycota | 5 | 1.03 | 0.64 | 0.24 | 0.53 | 0.50 | 0.48 | AAATAT |
| Entomophthoromycota | 5 | 1.43 | 0.71 | 0.10 | 0.35 | 0.27 | 0.26 | AAGTTT |
| Aphelidiomycota | 2 | 0.62 | 0.18 | 0.33 | 0.30 | 0.07 | 0.08 | AAGTTT |
| Monoblepharomycota | 2 | 0.62 | 0.19 | 1.40 | 0.48 | 0.03 | 0.05 | GAGTTC |
| Basidiobolomycota | 1 | 0.99 | 0.29 | 0.49 | 0.29 | 0.02 | 0.02 | AAGTTT |
| Olpidiomycota | 1 | 0.26 | 0.11 | 0.81 | 0.12 | 0.01 | 0.01 | GAGTGG |
| Calcarisporiellomycota | 1 | 0.92 | 0.41 | 0.34 | 0.27 | 0.09 | 0.08 | AAGTAT |
| Rozellomycota | 1 | 1.21 | 0.08 | 0.00 | 0.03 | 0.03 | 0.03 | ACGCTT |
## 3' splice site: information (bits) at positions 20-25 of the last 30 nt (columns give the offset from the final nucleotide, which is 0; AG is -1,0)

| phylum | genomes | -9 | -8 | -7 | -6 | -5 | -4 | top base per position |
|---|---|---|---|---|---|---|---|---|
| Ascomycota | 195 | 0.03 | 0.02 | 0.02 | 0.03 | 0.03 | 0.09 | ATTTTT |
| Basidiomycota | 91 | 0.03 | 0.04 | 0.04 | 0.07 | 0.05 | 0.10 | TTTTTT |
| Mucoromycota | 40 | 0.16 | 0.18 | 0.18 | 0.20 | 0.15 | 0.25 | TTTTTT |
| Chytridiomycota | 36 | 0.07 | 0.07 | 0.07 | 0.09 | 0.07 | 0.12 | TTTTTT |
| Microsporidia | 30 | 0.10 | 0.09 | 0.07 | 0.08 | 0.09 | 0.08 | AAAAAA |
| Glomeromycota | 15 | 0.28 | 0.26 | 0.29 | 0.31 | 0.29 | 0.36 | TTTTTT |
| Kickxellomycota | 15 | 0.04 | 0.05 | 0.05 | 0.06 | 0.05 | 0.19 | TTTTTT |
| Mortierellomycota | 14 | 0.08 | 0.08 | 0.08 | 0.10 | 0.11 | 0.13 | TTTTTT |
| Zoopagomycota | 8 | 0.03 | 0.03 | 0.02 | 0.05 | 0.02 | 0.07 | TTTTTT |
| Blastocladiomycota | 6 | 0.03 | 0.04 | 0.03 | 0.08 | 0.01 | 0.14 | TTTTTT |
| Neocallimastigomycota | 5 | 0.48 | 0.48 | 0.50 | 0.49 | 0.48 | 0.55 | AAAAAA |
| Entomophthoromycota | 5 | 0.29 | 0.28 | 0.30 | 0.29 | 0.27 | 0.44 | TTTTTT |
| Aphelidiomycota | 2 | 0.12 | 0.09 | 0.07 | 0.14 | 0.09 | 0.29 | TTTTTT |
| Monoblepharomycota | 2 | 0.09 | 0.09 | 0.08 | 0.10 | 0.09 | 0.08 | CCCCCC |
| Basidiobolomycota | 1 | 0.08 | 0.09 | 0.10 | 0.14 | 0.10 | 0.21 | TTTTTT |
| Olpidiomycota | 1 | 0.05 | 0.03 | 0.04 | 0.04 | 0.04 | 0.07 | CCCCTT |
| Calcarisporiellomycota | 1 | 0.16 | 0.18 | 0.15 | 0.17 | 0.12 | 0.20 | TTTTTT |
| Rozellomycota | 1 | 0.12 | 0.18 | 0.10 | 0.11 | 0.09 | 0.35 | TAATTT |

## Branch-point candidates (best 7-mer within 2 mismatches of TACTAAC in the window -60..-8; introns >= 60 nt)

The motif is the S. cerevisiae consensus. Fungal branch points differ, so a low hit rate does not show that a lineage lacks branch points.

**Not interpretable alone; see `branchpoint_null_report.md` for the null controls (run 2026-12-08).** A random 7-mer is within 2 mismatches of TACTAAC with probability (1 + 21 + 189) / 16,384 = 1.3% per position. Over a 46-position window about 45% of random introns would have a candidate. The counts below therefore include many chance hits. The next step is the same search on reverse-complemented introns and on windows from the 5' half of the same introns, and a comparison of the modal distance and 7-mer enrichment against those controls.

| phylum | introns with a candidate | most common 7-mer (share) | modal distance from 3' end (nt) |
|---|---|---|---|
| Ascomycota | 310380 | TGCTAAC (6.6%) | 18 |
| Basidiomycota | 120287 | TGCTGAC (7.5%) | 25 |
| Mucoromycota | 84791 | TACTAAT (2.7%) | 23 |
| Chytridiomycota | 64639 | TGCTGAC (4.4%) | 24 |
| Microsporidia | 12238 | TAATAAA (4.8%) | 21 |
| Glomeromycota | 47130 | TATTAAT (6.7%) | 26 |
| Kickxellomycota | 38133 | TACTAAC (3.1%) | 31 |
| Mortierellomycota | 49807 | TTCTAAC (3.0%) | 38 |
| Zoopagomycota | 11389 | TACTAAT (3.8%) | 24 |
| Blastocladiomycota | 15141 | GACTGAC (4.8%) | 26 |
| Neocallimastigomycota | 16881 | TATTAAT (15.0%) | 15 |
| Entomophthoromycota | 3966 | TATTAAT (11.5%) | 20 |
| Aphelidiomycota | 1200 | TACTGAC (2.7%) | 15 |
| Monoblepharomycota | 2679 | TGCTGAC (4.2%) | 24 |
| Basidiobolomycota | 2332 | TACTAAC (3.0%) | 25 |
| Olpidiomycota | 1706 | TGCTGAC (4.8%) | 29 |
| Calcarisporiellomycota | 2743 | TATTAAC (2.8%) | 27 |
| Rozellomycota | 163 | TAATAAA (4.3%) | 18 |
