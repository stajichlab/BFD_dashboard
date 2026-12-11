# BFD intron analysis: trends, motifs, size variation, splicing structure (2026-12-11)

Branch `intron-analysis`. Every number below comes from a script in `bin/` and an output file in this folder or in `Fungi_BFD_runs/analysis/intron_survey/`. Decision rules were written in the script headers before the results were viewed. All results are descriptive. Where a test is missing, the text says so.

## Status of each part
| Part | Status | Where |
|---|---|---|
| Genome-level trends and correlates of intron length (18,984 genomes) | done | `trends/trends_report.md` |
| De novo 3' motif search per phylum (1,997 genomes) | done | `motifs_report.md` |
| Placement and phase (Tier A, 468 genomes) | done | `splicing_report.md` |
| First vs later intron length (429 genomes) | done | this file |
| Intronic ncRNA scan with shuffled control (Tier A, 500 introns per genome) | done (pilot: 500 introns per Tier A genome) | `ncrna/ncrna_report.md` |
| Phase 2 k-mer gate (introns vs CDS control) | done: FAILED condition 1 (both nulls); Tier B agreement passes | `phase2_gate_report.md` |
| Introner null (shuffled introns) and host-gene filter (Pfam-sharing proxy), 40 genomes | submitted, job 32947150 (cluster run), then `bin/introner_host_filter.py` | `introners/` |
| Phylogenetic length correlations | done, exploratory, on the candidate genus tree | section 2 |
| intronfate gain/loss | not done (needs ortholog alignments and a tree decision) | |

## 1. Trends across clades
- Median intron length is 29 to 124 nt across the 37 classes with at least 10 genomes. Most classes lie at 55 to 75 nt. Longer medians: Kickxellomycetes 94, Ustilaginomycetes 98, Mortierellomycetes 105, Neocallimastigomycetes 124. Shorter: Malasseziomycetes 29, Wallemiomycetes 46, Taphrinomycetes 47.
- Introns per transcript range from 1.26 (Pichiomycetes) to 5.60 (Pneumocystomycetes). Agaricomycetes (5.34), Tremellomycetes (5.46) and Microbotryomycetes (5.46) are high. Sordariomycetes (2.34), Dothideomycetes (2.19) and Saccharomycetes (1.32) are low.
- The fraction of introns with length divisible by 3 is below 1/3 in every class listed. It ranges 0.277 to 0.344.
- GC-AG introns are a small fraction in every class (median 0.2% to 3.8%). The highest is Kickxellomycetes (3.75%). Every intron in the tables is GT-AG or GC-AG, plus 45 other cases, so AT-AC cannot be studied here.
- Full table: `trends/by_class.tsv`.

## 2. Possible explanations for size variation
Spearman correlations on genus medians (1,601 genera; 95% genus-bootstrap intervals; notable = |rho| >= 0.30 and interval excludes 0). There is no phylogenetic control.
- Intron length vs assembly size: rho -0.083, not notable. Vs genome GC: 0.023, not notable. Vs intron GC: 0.015, not notable.
- Intron length vs introns per transcript: rho -0.222, not notable (weak, negative). Genera with more introns per gene tend to have slightly shorter introns.
- Introns per transcript vs assembly size: rho 0.316, notable in the full set. In PASA-trained genomes only (336 genera) rho is 0.229, interval [0.117, 0.335], so it falls below the rule.
- Intron GC vs genome GC: rho 0.849 (PASA only 0.883). Within genus, 0.482. Intron GC follows genome GC.
- 3n fraction vs median length: rho 0.522 (PASA only 0.562, within genus 0.316). Genomes with shorter median introns have a lower 3n fraction. I did not test the mechanism.
- GC-AG fraction vs length: rho -0.229 in the full set, -0.350 in PASA only (notable there, not in the full set).
- Within-genus correlations of length with the other variables are all below 0.15 in absolute value.
- Reading: in this data set, intron length is not explained by assembly size or GC at genus level. The strongest relations are GC with genome GC and the 3n fraction with length. Annotation class changes some estimates (PASA only vs all), so the annotation pipeline is a possible confounder.
- Intron length within a gene: the first intron is longer than later introns in most genomes. Median difference in log2 length 0.069 (about 5%), with 93.5% of 429 genomes positive. The difference is below the 0.15 margin overall. Only Mortierellomycota (0.209) exceeds it.

| phylum | genomes | median log2 difference, first minus later | fraction of genomes positive |
|---|---|---|---|
| Ascomycota | 175 | 0.069 | 0.943 |
| Basidiomycota | 91 | 0.046 | 0.967 |
| Mucoromycota | 40 | 0.062 | 0.975 |
| Chytridiomycota | 36 | 0.115 | 0.917 |
| Glomeromycota | 15 | 0.069 | 1.000 |
| Kickxellomycota | 15 | 0.120 | 0.667 |
| Mortierellomycota | 14 | 0.209 | 1.000 |
| Microsporidia | 11 | 0.137 | 0.727 |

### Phylogenetic control (exploratory)
`bin/intron_pic.py`: Felsenstein independent contrasts on the candidate genus tree (`v1_candidate`, 1,796 tips, FastTree on 80 fungi_odb12 markers; not a CURRENT reference tree, so the reference choice is still the owner's). 1,559 tips had data, giving 1,558 contrasts. Rule fixed before the run: notable = |r| >= 0.30 and the 95% bootstrap interval over contrasts excludes 0.

| x | y | r | 95% interval | notable |
|---|---|---|---|---|
| intron GC | genome GC | 0.567 | [0.499, 0.636] | yes |
| 3n fraction | log2 median length | 0.303 | [0.224, 0.390] | yes (at the margin) |
| log2 median length | log10 assembly size | -0.020 | [-0.220, 0.139] | no |
| log2 median length | genome GC | -0.124 | [-0.256, -0.016] | no |
| log2 median length | intron GC | -0.125 | [-0.296, 0.038] | no |
| log2 median length | introns per transcript | -0.133 | [-0.261, -0.009] | no |
| introns per transcript | log10 assembly size | -0.080 | [-0.218, 0.065] | no |

Reading: with phylogeny controlled, intron length still shows no notable relation with assembly size, GC or intron number. The earlier genus-level correlation of introns per transcript with assembly size (rho 0.316) does not survive (r -0.080), so it followed clade structure. The intron GC to genome GC relation and the 3n fraction to length relation remain. Intervals are wide for some pairs because contrasts are heavy-tailed. Branch lengths are substitutions per site from a FastTree LG tree. Table: `trends/pic_correlations.tsv`.

## 3. Motifs
See `motifs_report.md`. The search over all 6-mers in the 3' window, with no assumed motif, recovers CTAAC-core 6-mers in Ascomycota (GCTAAC, CTAACA, ACTAAC) and CTGAC-core 6-mers in Basidiomycota (GCTGAC, ACTGAC), concentrated 14 to 20 nt from the 3' end. Other phyla show CTAAC or CTGAC variants at other distances. This is motif enrichment against two controls. It is not a branch-point call.

## 4. Splicing structure
See `splicing_report.md`. Phase 0 is the most frequent phase in every phylum (0.35 to 0.45). Single-intron genes carry the intron at 0.28 to 0.30 of the CDS in Ascomycota and Kickxellomycota (5' side) and at 0.87 in Microsporidia (3' side). The stored `codon_frame` agrees with a recomputed phase for 99.968% of 14.2 M Tier A introns.

## 5. Encoded RNAs and regulatory elements
- BFD holds Rfam results for only 14 genomes (3,925 hits in `infernal_rfam`). That table cannot support a survey of intronic ncRNA.
- Rfam 14.5 scan (`bin/intron_ncrna_scan.py`, job 32946908) of 500 introns >= 80 nt per Tier A genome (219,472 introns) with a dinucleotide-shuffled control: 887 real hits in 263 of 468 genomes and 0 control hits. 31 families meet the rule fixed before the run (at least 3 real hits and 0 control hits).
- By category: snoRNA family names 246 hits in 115 genomes (210 of them in Ascomycota; the hit covers about half of the host intron; consistent with intron-hosted snoRNA genes, not validated); tRNA 238 hits in 124 genomes (small element inside a longer intron); TPP riboswitch 37 hits in 36 genomes; rRNA 278 hits, 46% covering 90% or more of the intron, so treated as a gene-model artefact signal. Details and caveats: `ncrna/ncrna_report.md`.
- Regulatory elements (motif enrichment only, as the spec allows): the 3' window search is in section 3. A second search of the 5' interior (positions 13 to 64, introns >= 200 nt) against a 3'-side control found no 6-mer that passes the rule in any phylum with at least 10 genomes (`motifs_report.md`). Absence at this margin does not exclude weaker or longer elements.

## What this does not show
- No claim about branch points, regulation or introner mobility.
- Correlations in section 1 and the first table of section 2 have no phylogenetic control. The contrast table in section 2 has one, on a candidate tree.
- Genome counts per phylum reflect the Tier A/B design, not the BFD composition.
- The Phase 2 gate failed (introns scored below the CDS control), so by the spec the encoder is dropped.
