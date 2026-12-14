# Per-intron transcript support, core 98 genomes (first stage)

Script `bin/orthology/junction_support.py`, job 33017250. Rules: `docs/orthology/intronfate_plan.md` (addendum 2026-12-13 (2)), written before the result was viewed.

Evidence: Trinity genome-guided transcripts aligned with GMAP, kept in the annotation training folders. A coding intron is supported when a transcript junction has the same sequence, strand, start and end. The transcripts were also given to the gene predictor, so support is agreement with the evidence and not an independent test. A transcript set covers only genes expressed in the sampled conditions, so an unsupported intron is not shown to be wrong.

## Coverage

The alignment file was found for **12 of 98** core genomes. The other 86 have no `transcript.alignments.gff3` under `genome_annotation_training/`. They are "no data", not "unsupported". Reasons were not checked per genome (annotation done in another pipeline or imported, or no RNA-seq). A file named from the genus and species exists under `rnaseq_data/` for 89 of the 98 genomes (a name match, not checked against the strain). Those transcripts were not aligned here.

| phylum | core genomes | with evidence |
|---|---|---|
| Aphelidiomycota | 2 | 0 |
| Ascomycota | 31 | 2 |
| Basidiobolomycota | 1 | 0 |
| Basidiomycota | 19 | 4 |
| Blastocladiomycota | 4 | 2 |
| Calcarisporiellomycota | 1 | 0 |
| Chytridiomycota | 4 | 1 |
| Entomophthoromycota | 4 | 0 |
| Glomeromycota | 4 | 1 |
| Kickxellomycota | 4 | 1 |
| Microsporidia | 4 | 0 |
| Monoblepharomycota | 2 | 0 |
| Mortierellomycota | 4 | 1 |
| Mucoromycota | 4 | 0 |
| Neocallimastigomycota | 4 | 0 |
| Olpidiomycota | 1 | 0 |
| Rozellomycota | 1 | 0 |
| Zoopagomycota | 4 | 0 |

## Support in the 12 genomes with evidence

Coding introns: 385,742; supported: 124,026 (32.2% pooled). Per genome: median 31.7%, range 4.8% to 47.1%.

| tier | introns of family proteins | supported | share |
|---|---|---|---|
| B_partial | 1,085 | 352 | 32.4% |
| C_hog | 11,529 | 3,360 | 29.1% |

| genome | phylum | introns | supported | share |
|---|---|---|---|---|
| Malassezia furfur | Basidiomycota | 5,715 | 272 | 4.8% |
| Linderina pennispora | Kickxellomycota | 10,679 | 1,107 | 10.4% |
| Gigaspora rosea | Glomeromycota | 93,973 | 20,914 | 22.3% |
| Coelomomyces lativittatus | Blastocladiomycota | 16,187 | 4,410 | 27.2% |
| Agaricus bisporus | Basidiomycota | 73,894 | 20,618 | 27.9% |
| Sporisorium graminicola | Basidiomycota | 3,009 | 857 | 28.5% |
| Glarea lozoyensis | Ascomycota | 25,917 | 9,051 | 34.9% |
| Actinomortierella wolfii | Mortierellomycota | 25,721 | 9,571 | 37.2% |
| Dothistroma septosporum | Ascomycota | 12,833 | 4,987 | 38.9% |
| Apiotrichum mycotoxinovorans | Basidiomycota | 30,751 | 12,349 | 40.2% |
| Batrachochytrium salamandrivorans | Chytridiomycota | 36,902 | 16,262 | 44.1% |
| Paraphysoderma sedebokerense | Blastocladiomycota | 50,161 | 23,628 | 47.1% |

## Reading limits

- Twelve genomes is too few to say anything by lineage. Six of the 12 are Ascomycota or Basidiomycota.
- The 30% share reflects transcript coverage of the sampled conditions as well as annotation quality. It does not estimate the false-intron rate.
- The intronfate rerun on supported introns (stage 2) is not done.
