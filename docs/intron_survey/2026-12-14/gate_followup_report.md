# Phase 2 gate follow-ups: results (run 2026-12-14)

Rules: spec section "Phase 2 gate follow-ups: fixed rules (2026-12-14)", commit `0f0d355`, written before any run. Scripts `bin/gate_followup_windows.py` and `bin/gate_followup_analysis.py`; jobs 33080084 (windows, 40 min), 33080085 (F5, F2, F3), 33080086 (F4), 33080087 (F1); all completed. Raw outputs: `Fungi_BFD_runs/analysis/intron_survey/2026-12-14/`. Tables and JSON beside this report.

**These results do not change the Phase 2 gate result.** The gate failed with the CDS control. The encoder stays dropped. Everything below is descriptive. Same classifier, folds (genus-grouped), nulls and bootstrap (1,000 genus resamples, seed 1) as the gate. Windows with a non-ACGT base are removed, as in the gate (gate windows: 195,524 intron windows after this filter).

## F5. The 13 dropped genomes
All 13 are Microsporidia. Each has fewer than 20 introns of length 132 nt or more (0 to 18; total introns per genome 1 to 109). No other reason applies. List: `F5_dropped_genomes.tsv`. Consequence: the gate rule removes 13 of the 33 Microsporidia genomes it could have used (13 dropped here, 20 kept in F3 below). Microsporidia introns are short, so a 132-nt floor leaves them under-represented.

## F2. Strand asymmetry: composition skew or localized tract
S = ((C+T) - (G+A)) / 60 per window.

| | Intron windows | CDS windows |
|---|---|---|
| AUROC of S alone (vs reverse complement) | 0.685 | 0.441 |
| AUROC of the k = 1 model | 0.697 | 0.650 |
| Share of the k = 1 excess over 0.5 explained by S alone | 93.6% | negative (S points the opposite way) |
| Mean S | +0.084 | -0.020 |

Mean S per 10-nt block (window positions 12-21 first, 62-71 last), introns: +0.150, +0.103, +0.076, +0.063, +0.057, +0.055. All six blocks are positive. The largest block is 2.7 times the smallest.

Reading by the fixed rule: the rule needs a share of at least 90% (met, 93.6%), the same sign in all blocks (met), and a max/min ratio below 2 (**not met**, 2.70). The rule therefore gives **localized**. What the numbers show: the skew is present in the whole window, and it is strongest at the 5' end of the window and falls toward the interior (about 2.7-fold). A single scalar (pyrimidine minus purine content) carries almost all of the k = 1 signal. The window lies on the 5' side, so this is not the polypyrimidine tract of the masked 3' end. The cause of the decline was not tested. The 5' splice region (masked, positions 0 to 11) lies next to the first block. A spillover of the 5' splice-site signal into the first block is one possibility; it was not tested. The CDS verdict also reads "localized" by the same rule (ratio 3.35, all blocks negative). Do not read the CDS result as an intron signal.

## F3. Phyla at or below 0.5 in the pooled model
Within-phylum model (trained and tested inside the phylum, reverse complement null, folds grouped by genus). Table: `F3_phylum_within.tsv`.

| Phylum | Genomes | Genera | Windows | Mean GC | Mean S | Genomes with mean S > 0 | Within-phylum AUROC (95% interval) | Pooled model (gate) |
|---|---|---|---|---|---|---|---|---|
| Microsporidia | 20 | 19 | 1,601 | 0.276 | -0.065 | 10% | 0.640 (0.596-0.688) | 0.367 |
| Glomeromycota | 22 | 15 | 2,144 | 0.274 | -0.003 | 59% | 0.591 (0.564-0.622) | 0.534 |
| Mucoromycota | 80 | 40 | 7,887 | 0.342 | -0.026 | 33% | 0.601 (0.578-0.625) | 0.510 |
| Ascomycota (reference) | 1,146 | 361 | 113,108 | 0.467 | +0.098 | 83% | 0.747 (0.732-0.762) | 0.742 |

Reading by the fixed rule: all three intervals are above 0.5. A signal exists inside each phylum. The pooled model points the wrong way, or not at all, for these phyla. Ascomycota supply 1,146 of the 1,984 genomes, so they dominate the pooled training data (the effect on the weights was not measured). Descriptive link: in Microsporidia and Mucoromycota the mean strand skew S is negative (purine-rich on the intron strand), the reverse of Ascomycota. This fits a below-0.5 pooled AUROC. Whether the skew has a biological cause, or follows GC content or annotation method, was not tested. The Microsporidia and Glomeromycota genomes have low window GC (0.27 to 0.28) compared with Ascomycota (0.47). The 13 excluded Microsporidia genomes (F5) are not in this table.

## F4. Signal in the masked regions (positive control)
Same intron identifiers as the gate. 5' window = positions 0-59. 3' window = last 60 nt.

| Window | Null | AUROC | Interior AUROC (gate windows, same run) | Difference (95% interval) |
|---|---|---|---|---|
| 5' (0-59) | reverse complement | 0.9996 | 0.722 | +0.278 (0.266-0.290) |
| 3' (last 60) | reverse complement | 0.9998 | 0.722 | +0.278 (0.266-0.290) |
| 5' (0-59) | dinucleotide shuffle | 0.934 | 0.640 | +0.295 (0.292-0.297) |
| 3' (last 60) | dinucleotide shuffle | 0.946 | 0.640 | +0.307 (0.304-0.310) |

Top k-mers: 5' window GT (+6.6) and its complement AC (-6.6); 3' window AG (+7.3) and CT (-7.3), then CAG and TAG. These are the 5' splice-site GT and the 3' splice-site AG. The masked regions carry far more signal than the interior, as expected. This shows that the classifier finds a known signal. It does not show a new signal. The 5' window includes the splice-site dinucleotide itself, so the result is close to trivial.

## F1. Intergenic negative control (not a gate)
196,886 intergenic windows in 1,984 genomes (after the ACGT filter), each genome with as many windows as introns (all genomes had enough gaps; none dropped). Windows lie at least 200 nt from any gene on the same scaffold. Strand is random. Table: `result_F1.json`.

| Null | AUROC introns | AUROC CDS | AUROC intergenic | Margin intron minus intergenic (95% interval) |
|---|---|---|---|---|
| reverse complement | 0.722 | 0.790 | 0.496 | 0.226 (0.214-0.238) |
| dinucleotide shuffle | 0.640 | 0.755 | 0.615 | 0.025 (0.022-0.028) |

- Reverse complement: intergenic AUROC is 0.496, close to 0.5, as expected for random strand. This checks the code. It is not a finding.
- Dinucleotide shuffle (the informative null): intergenic windows score 0.615, only 0.025 below the introns (interval above 0). Intergenic sequence is itself separable from a shuffle by 3-mers and 4-mers. The introns' margin over it is small. For reference only: the gate rule asked for a margin of at least 0.03. This follow-up has no threshold, and the value is below 0.03.
- With the CDS control (gate) the introns score below the control for both nulls. With the intergenic control they score above it, by a large margin for the reverse complement and a small one for the shuffle. The control choice decides the sign of the comparison. The gate was fixed with CDS and stays failed.

## What changes, and what does not
- No change to the gate result or to the decision to drop the encoder.
- The strand asymmetry is a single-scalar pyrimidine-purine skew, positive in all parts of the window and larger at the 5' end of the window (F2).
- The pooled model scores Microsporidia, Glomeromycota and Mucoromycota poorly, and in these phyla the mean skew differs from Ascomycota. Those introns do carry signal inside their own phylum (F3). A phylum-specific model finds signal (0.59 to 0.64).
- The 13 dropped genomes are all Microsporidia with short introns (F5).
- Masked splice-site regions carry the known signal (F4).
- Intergenic sequence is a weaker control than CDS for the shuffle null (F1).

## Limits and deviations
- One deviation in reading: the F2 rule produced "localized" because the max/min ratio was 2.70. Other numbers in the same rule met the "uniform" criteria. Both are given above.
- Cause of the F2 decline across the window, the cause of the sign reversal in F3 and the content of the intergenic signal in F1 were not tested.
- F3 within-phylum AUROCs use few genomes in Microsporidia (20) and Glomeromycota (22). The intervals reflect genus resampling only.
- AUROC values from a classifier on k-mers do not say which biological process creates the pattern.
