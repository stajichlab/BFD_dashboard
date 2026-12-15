# IDR organization analysis: pre-registration

Written 2026-12-14, before any organization metric was computed. This file fixes the rules. Change a rule only by adding a dated section at the end. Do not edit the text above it after results exist. Source of the rules: `plan-idr-disorder.md` section 6 (Opus review, proposals) and the owner decisions D1 and D2 in section 10.

## 0. Status of inputs (checked 2026-12-14)
- `idp.parquet` columns: `species_prefix, protein_id, IDP_start, IDP_end, IDP_length, mean_score`. `idp_summary.parquet` columns: `species_prefix, protein_id, IDP_residues, IDP_fraction, length`. `aa_freq.parquet` has one row per genome and amino acid (`species_prefix, amino_acid, frequency`), so the grain is per genome. `busco_genome.parquet` is keyed by `ASMID`. The mapping from `ASMID` to `species_prefix` is NOT CHECKED.
- Coverage today: 983 of 24,354 protein-coding genomes have no `idp_summary` rows (see plan section 10). **No metric below is run until the data freeze (section 1) is met.**

## 1. Data freeze (run condition)
Run only when all of these hold. Record the file size and modification time of both IDP tables in the run log.
1. The D1 pipeline pass is finished and the merge (MERGE_IDP) was run after it.
2. Every protein-coding genome has `idp_summary` rows, or a documented empty AIUPred output (no run of 30 aa or more). A genome with no output file at all is excluded and listed in the report.
3. An IDP manifest exists (genomes, row counts, file times).

If a later pass adds genomes, rerun everything. Do not mix table versions.

## 2. Fixed definitions
- **Disordered residue:** AIUPred score at least 0.5 (module `aiupred` 2.1, default mode; version to confirm in the report). **Segment:** a run of at least 30 aa (`--idp_length 30`). The 30-aa floor comes from the pipeline. It is not a biological threshold.
- **Primary long-IDR threshold (D3, default, pending owner):** segment length at least 30 aa. Sensitivity run: at least 50 aa. Both are always reported. The primary statistic below uses the default.
- **Gap merging (D4, default, pending owner):** no merging in the primary analysis. Sensitivity run: merge segments separated by fewer than 5 aa. Both are reported.
- **Unit (D5, default, pending owner):** one genome per genus, the genome with the highest BUSCO complete percent among processed genomes; ties go to the lowest `species_prefix` by sort order. The `ASMID` mapping must be checked first. If BUSCO is missing for a genus, the lowest `species_prefix` is used and the genus is flagged.
- **Class stratum:** classes with at least 8 genus representatives.
- **Protein length bins (aa):** 49-99, 100-299, 300-999, 1,000 and over. Proteins shorter than 49 aa cannot hold a segment with room for a null and are left out of the terminal analysis. They stay in the coverage table.
- **Metrics come from segments (`idp.parquet`).** A protein with no segment counts as zero segments. This is valid only inside a processed genome (freeze condition 2).
- **Terminal touch:** a segment touches the N-terminus if `IDP_start` = 1. It touches the C-terminus if `IDP_end` = protein length. Protein length comes from `idp_summary.length`. Proteins without a summary row have no segment, so they add nothing to the touch counts.
- **Expected terminal touch (null, analytic):** for a segment of length s in a protein of length L, placed uniformly among the L - s + 1 possible positions, P(N-touch) = 1 / (L - s + 1). Expected N-touches in a genome and bin = the sum of this over its segments. Observed/expected (O/E) = observed N-touches divided by expected N-touches. No random draws.

## 3. Controls (a failed control caveats every result that depends on it)
| Control | Test | Pass |
|---|---|---|
| OC1 integrity | Segments are at least 30 aa, do not overlap, segment sum is at most `IDP_residues`, no included genome has zero rows | 100%. Any failure stops the analysis. |
| OC2 predictor sanity | Transcription-factor proteins have more long-IDR residues per 100 aa than mitochondrial carriers ([PF00153](https://www.ebi.ac.uk/interpro/entry/pfam/PF00153/)) at matched length | positive in at least 90% of classes |
| OC3 terminal null | Observed/expected N-terminal touch per bin (section 2) | reported per bin; no pass rule |
| OC4 gene-model control | Repeat O1 on a quality subset: proteins in genomes with BUSCO complete at least 90% (BUSCO mapping NOT CHECKED), or BUSCO single-copy genes if a per-gene table exists | pass if the O/E excess (O/E - 1) does not fall by more than half |
| OC5 targeting-peptide control | Repeat O1 after removing proteins with a SignalP call or a DeepLoc mitochondrion call | the excess remains above 1.0 in at least 90% of classes |

How the TF set is defined for OC2 is NOT FIXED here. Define it from Pfam domain families before the run, in a dated addendum, and list the accessions.

## 4. Hypotheses and primary statistics
One primary statistic per hypothesis. Benjamini-Hochberg over O1 to O3 only (three tests). Everything else is descriptive and labelled so. Thresholds are proposals from the review. They are not justified by data. Owner review pending.

| # | Primary statistic | Supported if | Killed if |
|---|---|---|---|
| O1 | Per class, the median across genus representatives of the N-terminal O/E in the 300-999 bin | O/E above 1.2 in at least 90% of classes, and OC4 and OC5 pass | O/E at or below 1.0 in at least 40% of classes |
| O2 | Contrast between Microsporidia and all other fungi: segments per protein in the 300-999 bin (genus-level median difference); interval from 1,000 genus-level bootstrap resamples (seed 1) | median contrast below 0 and the 95% interval excludes 0 | median contrast at or above 0 |
| O3 | Spearman rho between proteome size (protein-coding genes) and the share of proteins with a segment of at least 50 aa, in the 300-999 bin, after subtracting the class mean from both | rho at least 0.20 | absolute rho below 0.10 (two-sided) |
| O4 | Spearman rho between genome-wide proline + serine + glutamine frequency (`aa_freq`) and long-IDR residues per 100 aa | descriptive. rho at least 0.30 triggers adjusted versions of O1 to O3 (class-demeaned, plus the composition term). | not applicable |

If a primary statistic falls between the "supported" and "killed" bounds, report the number and call the result inconclusive.

## 5. Reported without a hypothesis
- Segment-length ECDF per bin; segments per protein; share of proteins with segment coverage of at least 0.5 and at least 0.9; the same per class.
- C-terminal touch O/E. The sharp peak of segments at the termini (32.7% of segments start at residue 1 and 28.9% end at the C-terminus in a 40-genome sample) has an untested cause. Gene-model start and stop errors, signal and targeting peptides and AIUPred edge effects are all candidates. OC4 and OC5 test two of them.
- Sensitivity runs (50 aa; merged gaps; candidate genus tree as a labelled sensitivity only, D6).
- "Mostly disordered proteins lack Pfam hits" is not tested. It is partly true by construction.

## 6. Limits stated in advance
- AIUPred is one predictor. CAID benchmarks show no single best predictor (literature report, not re-verified). Other predictors (D7) are out of scope here.
- Class-level tests use genus representatives. Genera are not independent of each other in a tree. Class strata only partly address this.
- The 30-aa floor removes shorter disordered regions. Results speak about long IDRs only.
- Annotation quality varies by genome. OC4 checks one side of this.
- No phase-separation, prion-like or low-complexity claim.

## 7. Outputs
Scripts in `bin/idr/`. Reports in `docs/analyses/idr_organization/`. Site pages after the reports are checked. Each report states the table versions (section 1), the representative list, any genome excluded and why, and every rule change made after this date.
