# Introner candidate families, Tier A (2026-12-08)

Script: `bin/introner_cluster.py`. Per genome, cd-hit-est on introns of 40-1500 nt (at most 20,000 per genome), identity 0.85, word size 5, alignment coverage of the shorter sequence 0.8. A candidate family has at least 5 introns from at least 3 transcripts.
Run: 468 Tier A genomes, about 14 hours on one CPU. Full tables: `Fungi_BFD_runs/analysis/intron_survey/2026-12-08/introner_A_{summary,clusters}.tsv`.

## Limits (read first)
- These are **candidate** introner families. They are sequence-similarity clusters only.
- Gene homology is not filtered. Introns of paralogous genes also cluster. A cluster can reflect gene duplication, not intron spread.
- There is no null. I did not cluster shuffled or reverse-complement introns, so I do not know the false-positive rate of the 0.85 / 0.8 thresholds.
- Introns are capped at 20,000 per genome. Genomes with more introns are subsampled.
- Intron count per genome changes clustering power. Small genomes with few introns (Microsporidia) give high fractions from few clusters.
- No claim of introner elements follows from this table alone.

## Result
468 genomes, 7902 candidate families in total. Median fraction of introns in families: 0.0006. Mean: 0.0122.

| Phylum | Genomes | With >=1 family | Median fraction | Max fraction | Genomes >=5% |
|---|---|---|---|---|---|
| Ascomycota | 195 | 88 | 0.0 | 0.132 | 4 |
| Basidiomycota | 91 | 56 | 0.0006 | 0.142 | 3 |
| Mucoromycota | 40 | 35 | 0.0052 | 0.169 | 4 |
| Chytridiomycota | 36 | 22 | 0.0012 | 0.066 | 2 |
| Microsporidia | 30 | 12 | 0.0 | 0.868 | 9 |
| Kickxellomycota | 15 | 13 | 0.0087 | 0.077 | 2 |
| Glomeromycota | 15 | 15 | 0.0202 | 0.219 | 5 |
| Mortierellomycota | 14 | 10 | 0.0014 | 0.02 | 0 |
| Zoopagomycota | 8 | 6 | 0.0012 | 0.05 | 0 |
| Blastocladiomycota | 6 | 3 | 0.0032 | 0.027 | 0 |
| Neocallimastigomycota | 5 | 5 | 0.0501 | 0.067 | 3 |
| Entomophthoromycota | 5 | 5 | 0.0504 | 0.118 | 3 |
| Monoblepharomycota | 2 | 2 | 0.0025 | 0.004 | 0 |
| Aphelidiomycota | 2 | 1 | 0.0059 | 0.012 | 0 |
| Basidiobolomycota | 1 | 1 | 0.0024 | 0.002 | 0 |
| Rozellomycota | 1 | 1 | 0.0085 | 0.009 | 0 |
| Calcarisporiellomycota | 1 | 1 | 0.0003 | 0.0 | 0 |
| Olpidiomycota | 1 | 0 | 0.0 | 0.0 | 0 |

## Top 15 genomes by fraction of introns in families

| Genome | Phylum | Species | Introns | Families | Introns in families | Fraction |
|---|---|---|---|---|---|---|
| F71A943E | Microsporidia | Ordospora colligata | 659 | 60 | 572 | 0.868 |
| F37C7C9A | Glomeromycota | Scutellospora calospora | 17727 | 430 | 3873 | 0.2185 |
| FBFB4B38 | Microsporidia | Hamiltosporidium tvaerminnensis | 3608 | 68 | 640 | 0.1774 |
| F359FEE0 | Glomeromycota | Diversispora epigaea | 18717 | 258 | 3256 | 0.174 |
| FEC49E8E | Mucoromycota | Endogone sp. FLAS-F59071 | 17761 | 188 | 2992 | 0.1685 |
| F3616C3A | Basidiomycota | Rugiboletus extremiorientalis | 10729 | 134 | 1522 | 0.1419 |
| FF328DEF | Ascomycota | Pneumocystis murina | 17337 | 243 | 2289 | 0.132 |
| FEEEF7F0 | Microsporidia | Astathelohania contejeani | 1372 | 16 | 171 | 0.1246 |
| F67353AC | Entomophthoromycota | Batkoa obscura | 19653 | 292 | 2326 | 0.1184 |
| F268574B | Mucoromycota | Jimgerdemannia flammicorona | 14995 | 193 | 1630 | 0.1087 |
| F02703F5 | Ascomycota | Wilcoxina mikolae | 18082 | 155 | 1881 | 0.104 |
| F0BB6585 | Microsporidia | Trachipleistophora hominis | 1740 | 19 | 167 | 0.096 |
| FC345CF7 | Entomophthoromycota | Neoconidiobolus thromboides | 19681 | 229 | 1741 | 0.0885 |
| F888095F | Mucoromycota | Phycomyces blakesleeanus | 19765 | 143 | 1739 | 0.088 |
| F9C77A76 | Glomeromycota | Glomus cerebriforme | 19132 | 143 | 1671 | 0.0873 |

## Reading
- Most genomes have few candidate families. The median is near zero in Ascomycota and Basidiomycota.
- Higher fractions occur in some Glomeromycota, Mucoromycota, Entomophthoromycota, Neocallimastigomycota and some Microsporidia. The sample per phylum is small (1 to 40 genomes), so I do not rank phyla.
- The top genome, Ordospora colligata (0.87), is a microsporidian with few introns. I did not check whether its clusters are paralogs. Treat it as unverified.
- Next steps before any biological claim: add a shuffled-intron null, filter clusters whose host genes are homologous (protein-level), and check family members for shared terminal motifs.
