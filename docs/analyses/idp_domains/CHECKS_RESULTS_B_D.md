# Checks B and D: results (summarised 2026-12-20)

The jobs ran on 2026-12-12 (job logs `idp_export.32982423.log`, `idp_checks.32982642.log`, `idp_lowcomp.32982643.log`). The result parquet files were not summarised until now. Summary script: `14_summarize_B_D.py` (run on 2026-12-20; tables in `results/checks/`). The rules are those of `CHECKS_DESIGN.md`, applied as written. Unit: one genome per genus (`is_genus_rep`); classes with at least 8 representatives. The data problems of the parent README apply (predictor settings; no-row handling; genomes without AIUPred output not removed). Nothing here was re-run by a second method.

## B. Introns relative to IDRs
Data: 1,609 genomes with at least 200 introns on proteins with a gene model (median 21,783 introns per genome). Observed = share of introns whose residue lies inside an IDR segment. Null "matched": each intron keeps its protein; its position is redrawn from the genome's pool of relative positions in the same length bin (200 draws). Null "uniform": position uniform within the protein.

| Statistic | Value |
|---|---|
| Median share of introns inside IDRs | 16.2% |
| Median observed/expected, matched null | 0.711 |
| Median observed/expected, uniform null | 0.733 |
| Genomes with observed/expected below 1 (matched) | 96.1% |
| Genomes with empirical p below 0.05 (matched) | 94.4% |

Per class (39 classes; `introns_idr_class_summary.tsv`): the class median observed/expected lies between 0.60 and 0.90 in 37 classes. The two exceptions are Saccharomycetes (0.964) and Pichiomycetes (0.970), where about 61% to 64% of genomes are below 1 and the rule's sign condition (75%) is not met.

**Rule result as written:** association (here a depletion) in 37 of 39 classes (94.9%), above the 75% needed. Introns fall inside IDRs about 30% less often than in the matched null. Phase (median share of introns): phase 0 is 39.7% inside versus 40.3% outside; phase 1 36.5% versus 32.9%; phase 2 23.5% versus 26.9%. Not tested for significance.

Caveats (not tested): (a) 9 of the 39 classes have fewer than 5 evaluable genomes, 6 of them one genome, because the 200-intron floor leaves few genomes there; the "75% of classes" count includes them. (b) The matched null keeps the 5' bias of introns but not any link between intron position and local sequence. (c) The residue index of `codon_position` (0- or 1-based) was not checked. (d) Introns are known to avoid some regions near gene starts; the null controls for relative position only through length bins. (e) The intron-poor yeast classes may differ because of few introns per gene, not because of IDR biology.

## D. Low complexity and homorepeats inside IDRs
Data: 1,626 genomes. SEG (`segmasker`, BLAST+ 2.15 image used by the script; the design text says 2.16) on the protein FASTA.

Low complexity (SEG-masked share), median over genomes: **20.8% of IDR residues** against **3.9% of residues in proteins with no IDR**. The design says this is expected by construction (SEG scores disordered, biased sequence as low complexity), so it is reported and not interpreted.

Homorepeats (runs of 6 or more of one residue) inside IDRs against a composition-preserving shuffle of IDR residues (20 shuffles per genome): `homorepeat_summary.tsv`.
- **The rule cannot be met as written.** The rule needs shuffle p below 0.01. With 20 shuffles the smallest possible p is 1/21 = 0.0476 (the table's `min_possible_p`). No genome reached p below 0.01, for any residue. The fixed rule is therefore unevaluable. I did not change it. A rerun with at least 1,000 shuffles would be needed.
- Observed/expected is dominated by near-zero expectations. The median observed/expected is above 1.5 for every residue examined (for example S 40.9, A 87.0, P 177.8, E 389, Q 2,055, among genomes with a non-zero expected count). A 6-residue run is rare in a shuffled sequence, so the ratio is very large and unstable. Do not quote these medians as effect sizes.
- Homorepeats are rare inside IDRs in absolute terms: the median counts are 0.02 to 0.10 runs per 1,000 IDR residues for S, P, E, D, A, G, T (Q 0.075, N 0.007, K 0.015, H 0.008). Per 1,000 residues in proteins without an IDR the medians are 0 to 0.006.
- What the data support: runs of 6 or more of one residue are much more common inside IDRs than in proteins without IDRs, and much more common than a position shuffle predicts. The shuffle removes all local clustering, so it is a weak null for runs. This is not a finding about selection.

## What these results change for the IDR plan
- B is a new, interpretable result (introns are depleted in IDR segments, with a yeast exception). It is not in the organization pre-registration. If it is to be a result on the Disorder pages, rerun it after the data freeze (no-row handling; processed genomes only) and add a dated rule for the class-size floor.
- D needs a rerun with more shuffles and a stronger null (for example a shuffle within windows or dipeptide-preserving) before any homorepeat claim.
