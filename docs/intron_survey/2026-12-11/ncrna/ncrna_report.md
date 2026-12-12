# Intronic Rfam hits, Tier A pilot scan

Real hits: 887 in 729 introns of 263 genomes. Control (shuffled) hits: 0.
Families with real hits: 57. Supported (>= 3 real hits, 0 control hits): 31.

| Rfam | family | real hits | genomes | control hits | supported |
|---|---|---|---|---|---|
| [RF00005](https://rfam.org/family/RF00005) | tRNA | 238 | 124 | 0 | yes |
| [RF02540](https://rfam.org/family/RF02540) | LSU_rRNA_archaea | 60 | 32 | 0 | yes |
| [RF02541](https://rfam.org/family/RF02541) | LSU_rRNA_bacteria | 51 | 25 | 0 | yes |
| [RF01262](https://rfam.org/family/RF01262) | snR44 | 39 | 39 | 0 | yes |
| [RF00059](https://rfam.org/family/RF00059) | TPP | 37 | 36 | 0 | yes |
| [RF02543](https://rfam.org/family/RF02543) | LSU_rRNA_eukarya | 35 | 18 | 0 | yes |
| [RF00335](https://rfam.org/family/RF00335) | snoZ13_snr52 | 35 | 34 | 0 | yes |
| [RF00213](https://rfam.org/family/RF00213) | snoR38 | 34 | 31 | 0 | yes |
| [RF01263](https://rfam.org/family/RF01263) | snR191 | 30 | 30 | 0 | yes |
| [RF01959](https://rfam.org/family/RF01959) | SSU_rRNA_archaea | 29 | 12 | 0 | yes |
| [RF00177](https://rfam.org/family/RF00177) | SSU_rRNA_bacteria | 29 | 12 | 0 | yes |
| [RF00001](https://rfam.org/family/RF00001) | 5S_rRNA | 28 | 25 | 0 | yes |
| [RF01960](https://rfam.org/family/RF01960) | SSU_rRNA_eukarya | 24 | 11 | 0 | yes |
| [RF00473](https://rfam.org/family/RF00473) | snosnR54 | 24 | 23 | 0 | yes |
| [RF00309](https://rfam.org/family/RF00309) | snosnR60_Z15 | 22 | 22 | 0 | yes |
| [RF00069](https://rfam.org/family/RF00069) | SNORD24 | 22 | 21 | 0 | yes |
| [RF00093](https://rfam.org/family/RF00093) | SNORD18 | 20 | 18 | 0 | yes |
| [RF01511](https://rfam.org/family/RF01511) | Afu_304 | 20 | 20 | 0 | yes |
| [RF01513](https://rfam.org/family/RF01513) | Afu_335 | 17 | 17 | 0 | yes |
| [RF02542](https://rfam.org/family/RF02542) | SSU_rRNA_microsporidia | 15 | 9 | 0 | yes |
| [RF00028](https://rfam.org/family/RF00028) | Intron_gpI | 8 | 3 | 0 | yes |
| [RF00002](https://rfam.org/family/RF00002) | 5_8S_rRNA | 7 | 5 | 0 | yes |
| [RF01197](https://rfam.org/family/RF01197) | snR39 | 5 | 5 | 0 | yes |
| [RF00015](https://rfam.org/family/RF00015) | U4 | 5 | 4 | 0 | yes |
| [RF00026](https://rfam.org/family/RF00026) | U6 | 4 | 4 | 0 | yes |
| [RF01218](https://rfam.org/family/RF01218) | snR41 | 3 | 3 | 0 | yes |
| [RF01256](https://rfam.org/family/RF01256) | snR43 | 3 | 3 | 0 | yes |
| [RF00476](https://rfam.org/family/RF00476) | snosnR61 | 3 | 3 | 0 | yes |
| [RF01185](https://rfam.org/family/RF01185) | snR75 | 3 | 3 | 0 | yes |
| [RF01214](https://rfam.org/family/RF01214) | snR51 | 3 | 3 | 0 | yes |
| [RF01502](https://rfam.org/family/RF01502) | Fungi_SRP | 3 | 3 | 0 | yes |
| [RF01207](https://rfam.org/family/RF01207) | snR73 | 2 | 2 | 0 | no |
| [RF01501](https://rfam.org/family/RF01501) | Afu_199 | 2 | 2 | 0 | no |
| [RF00472](https://rfam.org/family/RF00472) | snosnR55 | 2 | 2 | 0 | no |
| [RF00009](https://rfam.org/family/RF00009) | RNaseP_nuc | 2 | 2 | 0 | no |
| [RF01514](https://rfam.org/family/RF01514) | Afu_513 | 2 | 2 | 0 | no |
| [RF00134](https://rfam.org/family/RF00134) | snoZ196 | 1 | 1 | 0 | no |
| [RF00030](https://rfam.org/family/RF00030) | RNase_MRP | 1 | 1 | 0 | no |
| [RF00049](https://rfam.org/family/RF00049) | SNORD36 | 1 | 1 | 0 | no |
| [RF00020](https://rfam.org/family/RF00020) | U5 | 1 | 1 | 0 | no |

## Pilot scan summary (job 32946908, 2026-12-11)
Scan: 500 randomly ordered introns of at least 80 nt per Tier A genome (219,472 introns, 53.1 Mnt) against Rfam 14.5 with `cmscan --cut_ga --rfam --nohmmonly`, and the same introns after dinucleotide shuffling as a control. Hits are Rfam gathering-threshold hits. They are not validated RNAs.

- Real hits: 887 in 729 introns of 263 genomes (of 468). Control hits: 0.
- 31 families meet the rule fixed before the run (at least 3 real hits and 0 control hits). The control gave no hit in any family, so the control shows no hits at all but cannot give a finer false-positive rate than 0 in 887 hits. A shuffle keeps composition but removes structure, so it is a weak null for composition-driven hits.

| category (by Rfam family name) | hits | introns | genomes | median hit span (nt) | median fraction of the intron covered | fraction of hits covering >= 90% of the intron |
|---|---|---|---|---|---|---|
| rRNA | 278.0 | 153.0 | 69.0 | 244 | 0.80 | 0.46 |
| snoRNA (family name) | 246.0 | 243.0 | 115.0 | 98 | 0.45 | 0.00 |
| tRNA | 238.0 | 215.0 | 124.0 | 74 | 0.08 | 0.00 |
| other Rfam ncRNA (Afu_*, ACEA_*, SRP, RNase) | 40.0 | 40.0 | 38.0 | 100 | 0.48 | 0.00 |
| riboswitch (TPP) | 37.0 | 37.0 | 36.0 | 134 | 0.36 | 0.00 |
| spliceosomal snRNA | 9.0 | 9.0 | 8.0 | 135 | 0.17 | 0.00 |
| group I/II intron | 8.0 | 8.0 | 3.0 | 284 | 0.39 | 0.00 |

## Reading
- **snoRNA families (family name): 246 hits in 115 genomes, 210 of them in Ascomycota.** The hit covers about half of the host intron (median fraction 0.45) and none covers 90% or more. The families with most hits are snR44 (39), snoZ13_snr52 (35), snoR38 (34), snR191 (30), snosnR54 (24), snosnR60_Z15 (22), SNORD24 (22) and SNORD18 (20). This is consistent with intron-hosted snoRNA genes. I did not check box motifs, host-gene function or expression, so these are candidates.
- **TPP riboswitch (RF00059): 37 hits in 36 genomes (Ascomycota 28, Basidiomycota 9).** A match to this model inside an intron is consistent with the TPP riboswitch known to regulate splicing in some fungi. I did not test that role.
- **tRNA: 238 hits in 215 introns of 124 genomes.** The hit covers a median 8% of the intron (74 nt), so a tRNA-sized element sits inside a longer intron. I did not check whether these are tRNA genes inside host-gene introns or annotation overlaps.
- **rRNA: 278 hits. 46% cover 90% or more of the intron.** Microsporidia carry 119 of them and Ascomycota 79. A hit that spans the whole intron points to a gene model laid over rDNA, or to contamination. I treat the rRNA category as a gene-model quality signal, not as intronic ncRNA.
- Spliceosomal snRNAs (U4, U6, U5): 9 hits in 8 genomes. Group I/II intron models: 8 hits in 3 genomes (7 in Mucoromycota).
- No novel ncRNA discovery was attempted. Only Rfam families can be found this way. The scan sampled 500 introns per genome, so a snoRNA host intron outside the sample is not seen.
