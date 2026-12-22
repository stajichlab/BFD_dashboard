# Intron placement and phase, Tier A (2026-12-11)

Script: `bin/intron_placement.py`. Input: `gene_CDS` for the 468 Tier A genomes (14,200,648 introns in 14.2 M transcript-intron pairs after the join). Phase and relative position are recomputed from cumulative CDS length, not read from the stored columns.

## Check of the stored phase column
The stored `codon_frame` equals the recomputed phase for 99.968% of the 14,200,648 introns tested (`placement_check.txt`). The view comment in `bfd_compat_views.sql` says the column is off by one exon. That does not hold for the current table in Tier A. I did not test genomes outside Tier A.

Update 2026-12-22: `codon_position` and `codon_frame` were tested for all 528,731,067 introns in 24,343 genomes. Both are correct. The small remainder (0.034%) is short by 1 or 2 nt because the table skips an incomplete first codon. See `../2026-12-22/codon_position_check.md`.

## Per phylum (medians over genomes; phase = fraction of introns in each phase)
Relative position = CDS length before the intron / total CDS length. "First 20%" = fraction of introns with relative position <= 0.2. "Single" = median relative position of the one intron in genes that have exactly one intron. First intron nt = median distance from CDS start to the first intron.

| phylum | genomes | phase 0 | phase 1 | phase 2 | first 20% | single-intron median position | first intron (nt) |
|---|---|---|---|---|---|---|---|
| Ascomycota | 195 | 0.398 | 0.337 | 0.264 | 0.327 | 0.301 | 186 |
| Basidiomycota | 91 | 0.422 | 0.316 | 0.264 | 0.219 | 0.391 | 161 |
| Mucoromycota | 40 | 0.419 | 0.341 | 0.239 | 0.256 | 0.356 | 142 |
| Chytridiomycota | 36 | 0.446 | 0.325 | 0.231 | 0.231 | 0.399 | 181 |
| Microsporidia | 30 | 0.375 | 0.288 | 0.291 | 0.177 | 0.867 | 202 |
| Glomeromycota | 15 | 0.415 | 0.381 | 0.203 | 0.221 | 0.363 | 132 |
| Kickxellomycota | 15 | 0.420 | 0.330 | 0.234 | 0.317 | 0.282 | 156 |
| Mortierellomycota | 14 | 0.422 | 0.342 | 0.237 | 0.284 | 0.347 | 184 |
| Zoopagomycota | 8 | 0.451 | 0.322 | 0.223 | 0.215 | 0.441 | 158 |
| Blastocladiomycota | 6 | 0.418 | 0.340 | 0.243 | 0.253 | 0.385 | 204 |
| Entomophthoromycota | 5 | 0.443 | 0.338 | 0.221 | 0.250 | 0.353 | 135 |
| Neocallimastigomycota | 5 | 0.350 | 0.355 | 0.269 | 0.261 | 0.289 | 112 |
| Aphelidiomycota | 2 | 0.402 | 0.383 | 0.216 | 0.271 | 0.422 | 208 |
| Monoblepharomycota | 2 | 0.431 | 0.331 | 0.238 | 0.200 | 0.478 | 214 |
| Basidiobolomycota | 1 | 0.436 | 0.340 | 0.223 | 0.253 | 0.297 | 142 |
| Calcarisporiellomycota | 1 | 0.443 | 0.326 | 0.231 | 0.263 | 0.341 | 159 |
| Olpidiomycota | 1 | 0.420 | 0.305 | 0.275 | 0.208 | 0.455 | 150 |
| Rozellomycota | 1 | 0.480 | 0.289 | 0.231 | 0.358 | 0.254 | 146 |

## Per class (classes with >= 15 Tier A genomes)

| class | genomes | phase 0 | first 20% | single-intron median position |
|---|---|---|---|---|
| Mucoromycetes | 36.0 | 0.418 | 0.260 | 0.355 |
| Chytridiomycetes | 35.0 | 0.447 | 0.230 | 0.399 |
| Agaricomycetes | 34.0 | 0.428 | 0.215 | 0.386 |
| Sordariomycetes | 28.0 | 0.389 | 0.323 | 0.308 |
| Dothideomycetes | 24.0 | 0.394 | 0.330 | 0.310 |
| Lecanoromycetes | 21.0 | 0.404 | 0.323 | 0.308 |
| Leotiomycetes | 16.0 | 0.391 | 0.306 | 0.302 |
| Glomeromycetes | 15.0 | 0.415 | 0.221 | 0.363 |

## Reading
- Phase 0 is the most frequent phase in every phylum with at least 5 genomes (0.35 to 0.45). Phase 2 is the least frequent in most. Equal phases would give 0.333 each. This is the pattern seen in other eukaryote surveys, but I did not compare against the literature values here.
- Introns sit nearer the CDS start than a uniform spread would give in Ascomycota (first-20% fraction 0.327; uniform would give 0.20 only if intron positions were independent of gene length, which I did not test).
- Genes with a single intron: the intron lies at about 0.30 of the CDS in Ascomycota and 0.28 in Kickxellomycota (5' side), at 0.39 to 0.44 in Basidiomycota, Chytridiomycota and Zoopagomycota, and at 0.87 in Microsporidia (3' side). The Microsporidia value rests on 30 genomes with few introns each.
- Annotation class is a possible confounder. This table pools annotation classes.
- No test of statistical significance was done. Genome counts per phylum are unequal and reflect the Tier A design.
