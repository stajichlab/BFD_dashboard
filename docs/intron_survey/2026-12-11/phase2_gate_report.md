# Phase 2 gate result (2026-12-11): FAILED

Rules: spec section "Phase 2 gate: fixed values", commit `e6a816c`, written before the run. Scripts `bin/gate_windows.py`, `bin/phase2_gate.py`; job 32946816. Thresholds were not changed after the result. One code fix was made after a first job (32946354) stopped: a Tier A genome with no genus name (FF1FC3B3) now forms its own group. This does not touch the gate rules.

Data: 1,984 genomes (of 1,997 in the cut set; I did not list why 13 dropped out, the rules drop genomes with fewer than 20 qualifying introns), 702 genera, 195,391 intron windows and 197,745 CDS control windows (60 nt each, 5-fold cross-validation grouped by genus, 1,000 genus-level bootstrap resamples).

## Result
| Null | AUROC introns | AUROC CDS control | Margin | 95% interval of margin | Condition 1 (margin >= 0.03, interval above 0) | Tier B minus all, 95% interval | Condition 2 (inside +/-0.03) |
|---|---|---|---|---|---|---|---|
| reverse complement | 0.722 | 0.790 | -0.068 | [-0.080, -0.056] | **fail** | 0.012 [0.008, 0.016] | pass |
| dinucleotide shuffle | 0.640 | 0.755 | -0.116 | [-0.119, -0.113] | **fail** | 0.002 [0.001, 0.003] | pass |

Overall: **fail**. Condition 1 fails for both nulls: the intron AUROC is below the CDS control, not above it. Condition 2 (Tier B agrees with the full set) passes for both nulls. Tier B is inside the full set, so the two are not independent.

By the spec, the encoder is dropped. The spec also warned that the CDS control is demanding because CDS carries a codon signal. The result matches that warning. It does not show that introns carry no sequence signal.

## What the numbers do show
- Intron interiors are separable from their own reverse complement (AUROC 0.722) and from a dinucleotide shuffle (0.640) by k-mers of length 3 and 4. With k = 1 and 2 only, the dinucleotide-shuffle AUROC is exactly 0.5 (a check that the shuffle keeps 1-mer and 2-mer content), so that signal is in 3-mers and 4-mers.
- Against the reverse complement, the strongest features are single bases: the intron strand carries more C and T and fewer G and A (weights about +0.65 for C and T, -0.65 for G and A). The strand asymmetry is real. Whether it reflects a pyrimidine-rich tract or composition skew was not tested.
- Per phylum (rc null, phyla with at least 10 genomes): Ascomycota 0.742, Basidiomycota 0.744, Blastocladiomycota 0.831, Chytridiomycota 0.676, Kickxellomycota 0.681, Mortierellomycota 0.678, Glomeromycota 0.534, Mucoromycota 0.510, Microsporidia 0.367. A value below 0.5 means the classifier trained on pooled data scores these introns in the reverse direction. I did not investigate why. Full table: `gate/gate_phylum_auc.tsv`.

## Not done / limits
- The CDS control scores higher than introns because coding sequence carries strong 3-mer structure. A different negative control (for example intergenic sequence, or intron sequence from a clade in which the signal is absent) would answer a different question and needs a new dated spec section before it is run.
- The classifier is logistic regression on k-mer frequencies. A larger model could find more. The gate was designed to decide whether such a model is justified; by the fixed rule it is not.
- This test uses 60-nt windows and masks the splice sites and the last 60 nt. It does not test signals inside the masked region.
