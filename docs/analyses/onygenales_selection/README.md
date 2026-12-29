# Onygenales positive-selection screen (site models, branch-site, secretome)
Running log, phases 1-3. Design: `docs/superpowers/specs/2026-12-12-onygenales-selection-screen-design.md`. Scripts: `bin/selscan/`, jobs: `workflows/selscan_*.sh`. Only code, this log and the small tables under `data/` are in the repository; alignments, codeml output and result tables stay on HPCC in `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/` (called `$ONY` below).

## What the screen found (summary; the numbered steps below are the evidence)
1. **Genome-wide omega.** 2,450 single-copy orthologs over 30 Onygenales genera: median whole-gene omega (M0) 0.103, 5-95% 0.036-0.208 (step 7b, figure `figures/omega_distribution.png`). This is the reference distribution the design asked for. Drk1's omega (0.033) was measured on a different taxon set and is not plotted; placing it here needs a re-run on these 30 taxa and was not done.
2. **Site models.** 111 genes at M7-M8 q < 0.05, but 65 of them have omega_s pinned at 1.00 (a neutral class, not positive selection) and 34 lose significance when ragged alignment ends are trimmed. After both filters, 28 positive candidates remain, median omega_s 1.24 on 1.1% of sites (steps 7b-11). The strongest raw hit, RAD50, is N-terminal annotation variation and is not counted (step 11); the gene-model screen drops it and 6 more of the 28 (step 23).
3. **Edge artefacts are the dominant false signal.** 54% of BEB sites in q < 0.05 genes lie within 20 codons of an alignment end, against 9.6% expected; among genes that fail the trimmed re-test it is 96% (steps 8, 9).
4. **No dimorphism-specific branch-site signal.** The Ajellomycetaceae clade has 0 hits, as does its size-matched control clade. Coccidioides, Histoplasma and Blastomyces sit inside the range of four non-dimorphic terminal controls; Paracoccidioides is above it and was not followed up (steps 14, 15, 17).
5. **Branch-site tests on single branches are inflated in the real data, not by the test setup.** Terminal branches give 8-19% of genes at p < 0.05 and single stem branches 35-69%, in dimorphic and control lineages alike, while the same pipeline on null-simulated alignments gives 0-4% (steps 17, 18). The cause in the real data was not identified, so no stem or terminal branch-site result here is interpretable.
6. **Secretome.** The single-copy set has almost no secreted proteins (3.0%), so 333 secreted multi-copy orthogroups were screened on gene trees: 12 hits at q < 0.05, of which 9 have omega_s between 1.00 and 1.5 (near-neutral). OG0006241 (Pect-lyase + subtilisin S8, ~2,100 aa, secreted) is the one strong candidate: LRT 105, omega_s 2.65, robust to dropping short members, to paralog choice and to re-alignment with a different MAFFT algorithm, and localised to the C-terminal block (steps 16, 19, 20). The screen is calibrated: on 111 null-simulated genes the same gene-tree pipeline gives 0 genes at p < 0.05 (step 22). The gene-model screen drops 3 of the 12 and finds no model defect at OG0006241's sites (step 23).
7. **No link to virulence.** PHI-base virulence homologs are not enriched among the selection hits (21.6% of hits vs 21.0% of all screened genes, p = 0.47; step 16c). Any virulence reading of the secreted candidates rests on family-level annotation alone.

## What is not finished
- ~~The secretome screen has no null calibration.~~ Done 2026-12-24, step 22: 0 of 111 simulated genes reach M7-M8 p < 0.05, against 13 of the same 111 in the real data. The gene-tree procedure does not generate the excess, so the 12 secreted hits keep their q-values. What the excess *is* remains untested, as in phase 1.
- ~~No gene model was inspected.~~ Done 2026-12-28, step 23: all 63 candidates screened against their GFF3 models. 10 dropped (RAD50 among them), 1 stands, the rest doubtful or without a BEB site to judge. The models are formally clean everywhere, so the screen removes artefacts and cannot confirm a gene; no gene model has yet been looked at in a browser, and G6 (a second genome per genus) was not run.
- **No power estimate anywhere.** Both null simulations contain no positive selection, so they bound false positives and say nothing about sensitivity. "0 hits in the Ajellomycetaceae clade" is not evidence of no selection.
- **Not run:** HyPhy aBSREL/BUSTED (no module on the cluster), a branch-site power simulation, the Paracoccidioides follow-up, Drk1 re-measured on these 30 taxa, and a trimmed-end re-test for the secreted set.
- **Species tree topology problem (step 5) is unresolved**: Eurotiales and Chaetothyriales fall inside the BFD Onygenales with high support in both FastTree and IQ-TREE. Phase 1 worked around it by dropping those taxa; it still affects the stem region used in phase 2.

## Step 1. Taxa (2026-12-12) `01_select_taxa.py`, `data/taxa.tsv`
Rule as in the design. Pool: BUSCO complete >= 90, files present, not excluded, not FC3CA7AA. Result: 53 genomes: 40 Onygenales (32 genera, a second species for genera with >= 5 pool genomes), 10 Eurotiales (10 genera, families in turn), 3 Chaetothyriales (3 families). 66 genomes skipped (65 BUSCO < 90, 1 excluded). Dimorphic-associated genera included: Histoplasma (2 species), Blastomyces (2), Paracoccidioides (2), Emergomyces (2), Emmonsiellopsis, Helicocarpus, Coccidioides (2).

## Step 2. OrthoFinder 3.2 (2026-12-12/13) `selscan_02_orthofinder.sh`, job 32997775
53 proteomes, DIAMOND, MSA gene trees. Wall time 3 h 53 min on 24 CPUs. 21,986 orthogroups.

## Step 3. Single-copy orthogroups and sequences `03_extract_og.py`, `$ONY/screen/filter_counts.tsv`
| step | n |
|---|---|
| orthogroups total | 21,986 |
| strict single-copy (no taxon has > 1 copy) | 11,308 |
| ... and present in >= 80% of 53 taxa | 2,637 |
| ... and in >= 70% of 32 Onygenales genera | 2,637 |
| sequences checked (CDS translated = protein, 3 frames) | 136,756 |
| sequences with CDS matching protein | 136,756 (100%) |

## Step 4. Codon alignment and artefact filters `04_codon_align.py`, `$ONY/screen/aln_stats/`
MAFFT --auto, back-translation, columns with > 50% gaps removed, window mask (15 codons; a sequence is masked when its best identity to any other sequence in the window is below 0.30, or when it has private gaps in more than 40% of the window), stop-codon columns removed, sequences with > 50% gaps dropped, at least 20 sequences and 150 codons.
Test on the Drk1 Coccidioides case (46-sequence Drk1 alignment rebuilt as a test orthogroup): the segment `D-----HRGRQHH-----GR…` of F0194F85_000047-T1 was masked (46 codons at cutoff 0.30; 47 at 0.40; 43 at 0.20). Total masked sequences: 7 of 46 at 0.30.
The cutoff was first 0.40. Masked codons per sequence per gene on 20 orthogroups then were 11.7 (Onygenales), 29.9 (Eurotiales), 45.5 (Chaetothyriales). I lowered the default to 0.30 after that result and after confirming that the Coccidioides segment is still masked. This choice was made after seeing the test data, not blind.
Full run: 22 array tasks (job 33002841), 2,637 orthogroups: ok 2,474; fail 163 (reasons in `aln_stats/chunk_*.tsv`).

## Step 5. Species tree `05_species_tree_aln.py`, `selscan_05_speciestree.sh`, job 33002895
IQ-TREE 3.0.1, LG+G4 (one model, no partitions), 1,000 UFBoot, 400 single-copy orthogroups present in >= 50 taxa (`$ONY/species_tree/og_used.tsv`), concatenated. Tree: `$ONY/species_tree/ony53.contree`. CPU time 34 h on 16 threads (2 h wall).
Topology check (not part of the plan, added after the OrthoFinder species tree failed it):
- The OrthoFinder tree (FastTree) did not keep the Onygenales together, and Onygena fell inside the Arthrodermataceae.
- The IQ-TREE tree does the same: Eurotiales + Chaetothyriales group with Arachnomyces (Arachnomycetaceae) and Ascosphaera (Ascosphaeraceae) inside the BFD Onygenales, with UFBoot 99-100; Onygena and Myotisia are inside the Arthrodermataceae clade. The Ajellomycetaceae (with Spiromastigoides, Polytolypa, Emmonsiellopsis, Helicocarpus) form their own clade and the rest of the family structure matches expectation.
- Reading: both methods agree, so this is not a FastTree error. Possible causes (not tested): long branches of Ascosphaera, Arachnomyces and the Chaetothyriales; real placement; wrong BFD taxonomic labels. Effect on the screen: a wrong topology around two or three long-branch taxa can raise false positives. Decision pending, see Step 6.

## Step 6. codeml site models `06_codeml_sites.py`, `05b_subset_aln.py`
Benchmarks (one core each; results are single measurements, one orthogroup):
| setting | taxa | codons | time | note |
|---|---|---|---|---|
| M0 + M1a/M2a/M7/M8, all branch lengths free, method 0 | 53 | ~570 | > 1 h, not finished | cancelled |
| M0 alone, free branch lengths, method 0 (OG0001945) | 53 | 418 | 29.5 min | |
| M1a, M2a, M7, M8, branch lengths fixed from M0 (OG0001945) | 53 | 418 | 9 min | |
| M0 alone, method 0 (OG0001924) | 30 | 566 | about 29 min (from the 38 min total of the first pilot) | |
| M0 alone, method 1 (OG0001924) | 30 | 566 | 1.5 min, lnL -28898.695 (method 0: -28898.699) | same likelihood, about 20 times faster |
| M0 (method 1) + M1a/M2a/M7/M8 fixed branch lengths (OG0001924) | 30 | 566 | 20.6 min | stage 2 (M7, M8 with 10 site classes) dominates |
Decisions after the benchmarks (my calls, made after seeing these numbers):
1. Two-stage scheme: M0 with free branch lengths and `method = 1`, then M1a, M2a, M7, M8 with those branch lengths fixed (`fix_blength = 2`). Branch lengths are not re-estimated under the site models, a standard shortcut for large screens. Effect: the LRTs compare models on the same branch lengths, but the lengths are fitted under M0.
2. Taxa for codeml reduced to the Onygenales, one genome per genus, without Eurotiales, Chaetothyriales, Ascosphaera and Arachnomyces (`$ONY/ony30/taxa_codeml.tsv`, 30 taxa). Reasons: (a) with Eurotiales and Chaetothyriales the M0 tree had dS length 34 and tip branches above 1 substitution per codon, so dS is saturated; (b) cost; (c) the placement of Ascosphaera and Arachnomyces in the species tree is doubtful (step 5). This departs from the design, which had Eurotiales outgroups. Site models on an unrooted tree need no outgroup. Consequence: no polarisation of changes and no Onygenales-vs-Eurotiales contrast in phase 1.
3. Alignments subset by `05b_subset_aln.py`: 2,455 orthogroups remain with >= 24 of 30 taxa and >= 150 codons (18 lost for too few taxa, 1 for too few codons). Median 30 taxa and 448 codons.
4. Full run: array job 33006721, 164 tasks of 15 orthogroups, up to 40 at once (the account has many other jobs running). 2,452 orthogroups (3 pilot genes run separately: OG0001924, OG0001927, OG0001930). Expected time about 5 h per task.
Caveats to keep: BEB site numbers refer to the filtered codon alignment; the column map is in `$ONY/ony30/aln/<OG>.cols`. Species tree topology issue (step 5) remains.

## Step 7. Interim collection (2026-12-13, 2,291 of 2,455 genes finished; final numbers come when the array ends)
`07_collect.py` (results in `$ONY/ony30/results_interim/`). All 2,291 genes have status ok. Median whole-gene omega (M0) 0.103 (5-95%: 0.037-0.209); median dS tree length 22.8; one gene above 50.
Numerical checks: M7 vs M8 never gave an LRT below -0.07 (noise; clipped to 0). M1a vs M2a gave 3 genes below -0.1 (M2a stuck in a local optimum: OG0002712, OG0002977, OG0004214; flagged, treated as non-significant).
| test | p < 0.05, uncorrected | q < 0.05 (BH) | q < 0.01 |
|---|---|---|---|
| M7 vs M8 (2 df) | 260 (11.4%) | 102 | 54 |
| M1a vs M2a (2 df) | 27 | 4 | 2 |
102 genes with M7-M8 q < 0.05; 40 of them have at least one BEB site at P > 0.95. The 11.4% uncorrected rate is above the 5% expected under a null; whether the excess is selection, artefact or a miscalibrated test is not yet known (calibration pending).

## Step 8. Check of the hits (in progress)
`08_annotate_hits.py`, `selscan_08_annotate.sh`: reference protein per orthogroup (Histoplasma capsulatum F0DD1005, else Blastomyces, Coccidioides), Swiss-Prot best hit, Pfam domains, BEB sites mapped to reference residues (a 5-residue gap-free window must match once). 1,879 of 2,291 genes have a Swiss-Prot hit and 2,006 have Pfam.
**Finding: the hits are enriched for edge sites.** BEB sites in genes with q < 0.05: 38 of 70 (54.3%) lie within 20 codons of an alignment end; 9.6% would be expected if sites were spread evenly over each gene. Among all genes' BEB sites it is 63 of 181 (34.8%; 9.1% expected). In 18 of the 40 q < 0.05 genes with BEB sites, all sites are within 20 codons of an end. The top hits include RAD50 (OG0003601: BEB sites 3-6), a Rhp54 homolog (site 6), AVO2 (sites 4-10). This pattern fits start-codon and terminus mis-annotation or ragged alignment ends, not selection. It is a pattern in interim results; the cause has not been confirmed by looking at the gene models.
**Re-test with trimmed ends** (`05c_trim_edges.py`): the rule was fixed before any re-test result existed. From each end, remove codon columns until the first window of 10 columns in which at least 80% of sequences have a residue in every column and the mean frequency of the commonest amino acid is at least 0.60. Genes with no such window or fewer than 150 codons are dropped. Mean trim: 7.8 codons at the start, 5.9 at the end (258 genes).
Candidates re-tested: every gene with M7-M8 p < 0.05 (uncorrected) or M1a-M2a q < 0.05 or an optimizer failure in the interim data: 263 genes, 258 re-run (5 lost: fewer than 150 codons after trimming). Array 33013570, results in `$ONY/ony30trim/codeml_res/`. Genes that fall out of significance after trimming are reported as edge-dependent. Genes first reaching p < 0.05 in the 164 not-yet-finished genes will be re-tested in a second batch.
Caveat on the retest: it applies different filtering to candidates than to the other genes, so q-values from the original screen do not carry over to the re-test; it is a confirmation step, not a second FDR-controlled screen.

## Step 7b. Final screen (2026-12-13; `$ONY/ony30/results/`, `summary.txt`)
Run: array 33006721 plus restarts (33014473). Of 2,455 genes (2,452 in the array and 3 pilot genes): 2,450 ok, 5 `timeout stage 2` (excluded from all tests; listed in `codeml_res/c*.tsv`). Stuck cause: some stage-2 runs (M1a, M2a, M7, M8 with fixed branch lengths) did not converge; one used about 9.5 h CPU. The timeouts (stage 1 3 h, stage 2 2 h) were added to `06_codeml_sites.py` after the first 2,288 genes had finished; the earlier genes ran without a limit and all finished.
- omega (M0, whole gene, 30 Onygenales): median 0.103, 5-95% 0.036-0.208.
- M7 vs M8: 278 genes (11.3%) p < 0.05 uncorrected; 111 genes q < 0.05; 62 genes q < 0.01.
- M1a vs M2a: 29 genes p < 0.05; 4 genes q < 0.05 (3 of them with an M2a that did not optimise, flagged `optimizer_failure` = 4 genes in total; those are non-significant by rule).
- 48 of the 111 M7-M8 genes have at least one BEB site with P > 0.95.
**What an M7-M8 hit means here.** In M8 the extra class has omega >= 1 by construction. In 65 of the 111 genes (59%) the estimate sits on the boundary (omega_s = 1.00): the extra class is neutral (omega = 1), not positive selection. Across all 2,450 genes, 1,059 (43%) have omega_s <= 1.01. Only 46 of the 111 have omega_s > 1.01 (34 between 1.01 and 2; 12 above 2). Median proportion of sites in that class is 1.1% (90th percentile 3.1%). So the screen has two groups: (a) a small fraction of sites at omega = 1 (relaxed constraint, or sites that are misaligned or mis-annotated, which look neutral), and (b) 46 genes with omega_s > 1. I treat only group (b) as positive-selection candidates; this cut was chosen after seeing the distribution, not before.

## Step 9. Re-test comparison (2026-12-13; `09_retest_compare.py`, `$ONY/ony30/results/retest_comparison.tsv`)
Batch 1 (selected from interim results): 258 genes re-run on edge-trimmed alignments. Batch 2 (24 more genes that became eligible; 19 ok after the trim): all 12 array tasks completed. Criterion fixed in advance: a candidate survives if its M7-M8 p on the trimmed alignment is < 0.05.
| M7-M8 candidates (q < 0.05 in the original screen) | n |
|---|---|
| total | 111 |
| re-tested ok | 105 |
| re-test timeout | 4 |
| not re-tested (trim left < 150 codons or no re-test) | 2 |
| survive (p < 0.05 after trimming) | 71 of 105 |
| do not survive | 34 of 105 |
BEB sites (P > 0.95, original alignment): survivors 49 sites, 15 (31%) within 20 codons of an original end; non-survivors 28 sites, 27 (96%) within 20 codons of an end. Median LRT original 18.2, re-test 14.9. For all 278 genes with original p < 0.05: 269 re-tested ok, 191 have re-test p < 0.05. M1a-M2a: 4 candidates, 1 survives, 3 ok, 1 timeout.

## Step 11. Categories of the 111 M7-M8 candidates (`11_final_tables.py`; `m7m8_candidates_by_category.tsv`, `final_summary.txt`)
The omega_s cut (1.01) was chosen after seeing the omega_s distribution (step 7b). It is not a pre-registered rule.
| Category | n |
|---|---|
| edge-dependent (fails the trimmed re-test) | 34 |
| neutral-class (survives; omega_s <= 1.01 in both fits) | 41 |
| positive candidate (survives; omega_s > 1.01 in both fits) | 28 |
| survives, omega_s differs between fits | 2 |
| unresolved (timeout, not re-tested) | 6 |
Of the 28 positive candidates: 20 have a BEB site; 6 of those have all sites within 20 codons of an original end; 14 have interior sites; 8 have no BEB site (the LRT is significant but no site reaches P > 0.95). Median omega_s 1.24 and median site fraction 1.1%. No Pfam family occurs in >= 3 candidates, so no enrichment test was possible (the test needs more candidates).
Candidates: RAD50 (OG0003601), OG0002014 (no Swiss-Prot hit), eS4 (OG0002661), OG0003519, RRP42 (OG0002604), PEPCK (OG0004119), ADP/ATP translocase (OG0003208), Pop1 (OG0002475), Telomerase reverse transcriptase (OG0004283), FAB1 (OG0002282), and 18 others (full table in the file).
**Check of the top gene, RAD50 (OG0003601).** The strongest M7-M8 signal (omega_s 20 in the original fit, 52 after trimming). I read the first 30 alignment columns. Columns 1-16 are ragged: N-terminal starts differ in length and content, and several sequences carry gaps or divergent segments (Uncinocarpus, Paracoccidioides, Helicocarpus, Spiromastigoides, Epidermophyton, Coccidioides, Microsporum are partly or fully missing there). The conserved block starts near column 17. All four BEB sites are in columns 3-6. I read this as N-terminal annotation variation (start codon choice), not selection. It is a reading of 30 columns of one alignment; I did not inspect the gene models. RAD50 is therefore not counted as a result. The 6 genes with all BEB sites at an end need the same check.

## Step 10. Null calibration (2026-12-14; `10_simulate_null.py`, `$ONY/ony30sim/`)
Design: every 20th gene (sorted by OG; 123 genes) was re-simulated with PAML evolver 4.10.10 under M7 (the null of the M7-M8 test; no site has omega > 1). Inputs per gene: stage-1 branch lengths, kappa, F3x4 frequencies and the 10 fitted beta-class omegas of the real gene. Same taxa, same codon count; the real alignment's gap pattern was copied. Evolver 4.10.10 reads only a single omega, so each class was simulated separately and each site took its codon from a randomly chosen class (equal weights). Simulated identity between distant sequences is lower than real (0.21 vs 0.32 in one test gene, OG0001924), so the simulation is not an exact copy of the real data. The same two-stage codeml pipeline (06) was run on the simulated alignments.
Result on all 123 genes (all ok): M7-M8 p < 0.05 in 0 genes (0.0%), p < 0.01 in 0. Maximum LRT 0.08. In 34 genes the M8 omega_s is <= 1.01.
Reading: under this null the M7-M8 test is conservative. It does not produce the 11.3% rate seen in the real data, so chi-square miscalibration in the LRT does not explain the real rate. The simulation contains no alignment error, no mis-annotated ends and no variation in selection between lineages. The real excess is therefore from properties the simulation lacks (alignment and gene-model error, and possibly real selection or relaxed constraint). The simulation cannot tell these apart. A 0% rate also means this check gives no estimate of power.

## Step 12. Checks of the 5 remaining site-model candidates with all BEB sites at an alignment end (2026-12-14)
I printed the alignment around each BEB site (original alignment, 30 taxa).
| Gene | BEB sites (codon) | Alignment | Reading |
|---|---|---|---|
| OG0002014 (no Swiss-Prot hit) | 3, 6, 7, 8, 10 of 730 | variable starts with many gaps; one taxon fully gapped | N-terminal annotation variation; artefact |
| OG0004119 PEPCK | 606, 608, 616 of 618 | Ala/Ser/Gly-rich tail, 8+ taxa gapped | alignment uncertainty; artefact |
| OG0003561 | 9 of 198 | variable N-terminus; 3 taxa with indels | ambiguous |
| OG0003999 uS7 | 16 of 214 | beside an indel present in 6 taxa | ambiguous |
| OG0004015 uS17A | 157 of 161 | clean alignment; Q/G/S/A/K at the last residues | could be real; one site |
These are readings of short alignment windows. I did not inspect gene models.

## Step 13. Omega distribution (`figures/omega_distribution.png`, `12_omega_figure.py`)
Panel A: whole-gene omega (M0) for 2,450 genes, median 0.103, 5-95% 0.036-0.208. Panel B: M8 omega_s against the M7-M8 LRT for the 111 q < 0.05 genes, coloured by category. The Drk1 whole-gene omega (0.033, different taxa including Eurotiales) is not drawn, because it is not comparable.

## Step 14. Phase 2: branch-site screen (2026-12-14; `13_codeml_branchsite.py`, `14_collect_branchsite.py`, `15_review_bs_hits.py`)
Design (my calls, not pre-registered beyond what is stated):
- Alignments: edge-trimmed for all genes (rule 05c from phase 1). 2,410 of 2,455 genes remain (45 dropped: < 150 codons or no window passing the rule).
- Tree: the species tree pruned to the taxa of each gene; branch lengths from the stage-1 M0 fit; fixed in the branch-site runs.
- Test: codeml branch-site model A, omega2 free vs omega2 = 1, LRT with chi-square 1 df (p = erfc(sqrt(LRT/2)); conservative, a 50:50 mixture would halve it). BH q per foreground. Hit = q < 0.05 and foreground omega2 > 1.
- Foregrounds (`data/foregrounds.tsv`): AJE6 = Ajellomycetaceae clade (Blastomyces, Histoplasma, Emergomyces, Paracoccidioides, Helicocarpus, Emmonsiellopsis; stem branch plus all branches inside; needs >= 3 tips and monophyly in the pruned tree); COCC1 = Coccidioides terminal branch (secondary: single genus, single branch; see Drk1 C-8d); DERM4 = Epidermophyton, Nannizzia, Trichophyton, Microsporum (control clade); GYMNO6 = Arachniotus, Ophidiomyces, Gymnascella, Sporendonema, Malbranchea, Verweija (control clade, size matched to AJE6).
- Runtime: pilot 30 min for 3 genes; 201 chunks of 12 genes (job 33024200), about 10 h wall.
Result (`$ONY/ony30bs/results/branchsite_summary.txt`):
| Foreground | Genes ok | p < 0.05 | Hits (q < 0.05, omega2 > 1) | Hits flagged as segment-like |
|---|---|---|---|---|
| AJE6 (dimorphic clade) | 2,409 | 10 (0.4%) | 0 | - |
| COCC1 (dimorphic, terminal) | 2,383 | 240 (10.1%) | 18 | 11 |
| DERM4 (control clade) | 2,378 | 108 (4.5%) | 13 | 6 |
| GYMNO6 (control clade) | 2,399 | 11 (0.5%) | 0 | - |
Not tested rows: AJE6 1 gene, COCC1 27, DERM4 32, GYMNO6 11 (too few foreground tips). No run failed or timed out.
What this shows:
1. The Ajellomycetaceae clade has no branch-site hit. The size-matched Gymnoascaceae-like control also has none. DERM4 has 13. The two 6-tip clade foregrounds behave alike (0.4-0.5% p < 0.05, LRT exactly 0 in 96-97% of genes). This is below the 2.5% expected under the null with a 1-df chi-square, so the test with this foreground size has low or unknown power. No power estimate exists (no branch-site simulation was run). Zero hits in AJE6 does not show that selection is absent there.
2. Coccidioides has 240 genes with p < 0.05 (10.1%). Whether this exceeds a non-dimorphic terminal branch is tested by the four terminal controls (Uncinocarpus, Byssoonygena, Chrysosporium, Amauroascus; `data/foregrounds_terminal_controls.tsv`; job 33045458). Result pending.
3. Hit review (`15_review_bs_hits.py`; the rule was set after seeing the hit list): a hit is flagged when its BEB sites cluster (>= 4 sites in 10 codons or >= 3 contiguous), when >= 30% of sites sit at a reference gap, or (COCC1) when the Coccidioides sequence is divergent or gapped around its sites. Example: OG0005036 has 27 BEB sites across a Cys/His-rich region where the Coccidioides amino-acid column identity is 0.17 against 0.62 gene-wide. OG0003557 (SNRPB) has 9 sites in a Gly/Pro-rich tail. These match the Drk1 C-8d pattern. Unflagged COCC1 hits (7): OG0002167 (Sfc3), OG0003075 (MSB), OG0003033 (Chk1), OG0001972 (RING finger protein), OG0002918 (gamma-glutamylcyclotransferase), OG0004513 (mitochondrial TyrRS), OG0005211 (polyphenol oxidase, no BEB site). Unflagged means only that this filter did not catch them. No gene model was inspected.

## Step 15. Terminal-branch controls and the Coccidioides result (2026-12-15; job 33045458, `$ONY/ony30bs2/`, `$ONY/ony30bs/results/branchsite_summary.txt`)
Four non-dimorphic terminal branches were run with the same pipeline (`data/foregrounds_terminal_controls.tsv`): Uncinocarpus (TERM_UNC), Byssoonygena (TERM_BYS), Chrysosporium (TERM_CHR), Amauroascus (TERM_AMA). 201 chunks, no failures.
| Foreground | Genes ok | p < 0.05 | Hits (q < 0.05, omega2 > 1) |
|---|---|---|---|
| COCC1 (dimorphic) | 2,383 | 240 (10.1%) | 18 |
| TERM_AMA | 2,383 | 200 (8.4%) | 17 |
| TERM_BYS | 2,323 | 188 (8.1%) | 21 |
| TERM_CHR | 2,378 | 204 (8.6%) | 13 |
| TERM_UNC | 2,343 | 395 (16.9%) | 77 |
Fisher exact (uncorrected, 4 comparisons): COCC1 vs AMA p = 0.051, vs BYS p = 0.020, vs CHR p = 0.081, vs UNC p = 7e-12 (UNC higher). Hit counts: COCC1 18 vs 17, 21, 13 (p = 1.0, 0.63, 0.47) and vs UNC 77 (p = 2e-10, UNC higher).
Findings:
1. A terminal branch in this screen gives a p < 0.05 rate of 8-17% in all five terminal tests, against 0.4-4.5% for the clade foregrounds. Under the null a 1-df chi-square should give at most 5% (2.5% with the boundary mixture). The terminal tests are therefore inflated. Likely contributors are single-sequence errors (gene models, divergent segments); I did not test the cause.
2. Coccidioides is not different from the three other non-dimorphic terminal controls in hit count, and its p < 0.05 rate (10.1%) is at most slightly above them (p 0.02-0.08, uncorrected). I find no Coccidioides-specific branch-site excess in this screen.
3. Of the 18 COCC1 hits, 5 are also hits in at least one terminal control and 13 are not. Of the 13, 8 are flagged segment-like by `15_review_bs_hits.py` and 5 are not: OG0001972 (RING finger protein), OG0002918 (gamma-glutamylcyclotransferase), OG0003033 (Chk1), OG0003075 (MSB), OG0004513 (mitochondrial TyrRS). These 5 are the only Coccidioides-specific branch-site candidates that survive all filters here. No gene model was inspected, and there is no evidence linking any of them to dimorphism.
4. Ajellomycetaceae clade (AJE6): 0 hits, 10 genes with p < 0.05 (0.4%). Control clade GYMNO6 (same size): 0 hits, 11 genes. DERM4: 13 hits, 6 flagged segment-like. The test has unknown power at clade level; no branch-site simulation was run. The data do not support a pervasive branch-site signal on the Ajellomycetaceae stem and clade in these 2,409 genes, and they do not exclude one.
5. Relation to Drk1: the Drk1 Coccidioides terminal-branch signal (C-8d) is the same kind of test as COCC1 here, and the same inflation applies to terminal-branch tests in general.
Limits: (a) 30 taxa, one genome per genus, 2,410 single-copy genes with strong conservation; (b) Drk1 and other multi-copy families are not in the screen; (c) stem-only foregrounds and the other dimorphic genera as separate terminal branches were not run; (d) HyPhy (aBSREL, BUSTED) was not run because no hyphy module was found (design doc).

## Step 16. Phase 3: selection and virulence (2026-12-15; scripts 16-21, workflows selscan_16 to selscan_21)
Question (user): which genes are under selection in these species, if not linked to dimorphism, and can any be related to virulence?
Why a new screen: the phase 1 genes are strict single-copy orthologs. Only 73 of 2,450 (3.0%) have a SignalP-positive majority of members, so phase 1 has almost no coverage of secreted proteins. Secreted proteins are often multi-copy.
Resources: BFD function tables (`BFD_function_full/tables`: SignalP, DeepLoc, MEROPS, CAZy, Pfam, Swiss-Prot) and PHI-base (current release from GitHub, downloaded 2026-12-14; 10,011 sequences; `$ONY/phibase/`).

### 16a. Annotation of all proteins in the 30 taxa (`16_secretome_ogs.py`)
247,257 proteins in 18,511 OGs. SignalP 12,947 (5.2%); DeepLoc "Extracellular" 16,091; MEROPS hit (e <= 1e-10) 7,223; CAZy 7,309.
### 16b. PHI-base search (`selscan_17_phibase.sh`; diamond 2.1.24, --sensitive, e <= 1e-10; kept pident >= 30 and subject coverage >= 50%)
256,346 query proteins; 65,247 (25.5%) have a PHI-base hit. "PHI-virulence" = best hit with phenotype reduced_virulence, loss_of_pathogenicity or increased_virulence. PHI-base is biased toward well-studied conserved genes, so a PHI hit is weak evidence of virulence relevance for a conserved housekeeping gene.
### 16c. Do phase 1 hits relate to virulence? (`19_virulence_annotate.py`; `$ONY/virulence/selection_virulence_enrichment.txt`)
| Group | n | PHI-virulence OG | p (one-sided Fisher) |
|---|---|---|---|
| all 2,450 screened genes | 2,450 | 514 (21.0%) | - |
| M7-M8 q < 0.05 | 111 | 24 (21.6%) | 0.47 |
| positive candidates | 28 | 5 (17.9%) | 0.73 |
| survives re-test | 71 | 14 (19.7%) | 0.65 |
| edge-dependent | 34 | 9 (26.5%) | 0.27 |
No enrichment of PHI-virulence homologs among the selection hits in conserved single-copy genes. Secreted OGs: 1 of 111 hits (0.9%) vs 3.0% in the screen (p = 0.97 for over-representation).
### 16d. Secretome screen (multi-copy allowed; gene trees)
Selection of OGs (`03b_extract_og_list.py`): SignalP-positive fraction of members >= 0.5, present in >= 8 of the 30 taxa, <= 3 copies per taxon, not already in phase 1. 457 OGs, 8,965 sequences, all matched their CDS. Alignment (`04_codon_align.py` with SEL_MIN_SEQ = 10, otherwise the phase 1 filters): 334 OGs aligned, 123 failed (65 fewer than 10 sequences with CDS, 26 too few columns after the gap filter, 28 fewer than 10 sequences after masking, 4 fewer than 150 codons). Tree: FastTree (-lg) per OG on the protein alignment, unrooted (`18_codeml_genetree.py`). codeml: same two-stage M0 then M1a/M2a/M7/M8 as phase 1 (`06_codeml_sites.py` functions), gene tree instead of species tree.
Result for the 333 OGs that finished (1 more OG timed out in stage 2 and is excluded; the final run has no unfinished OGs): median whole-gene omega 0.131 (5-95%: 0.076-0.255), higher than the single-copy set (0.103). M7-M8: p < 0.05 uncorrected 38 (11.5%), q < 0.05 12, q < 0.01 7. M1a-M2a: q < 0.05 2. M7-M8 q < 0.05 genes with BEB sites: 7. No edge re-test was done for this set; BEB distance to the alignment ends is reported instead.
The null calibration of phase 1 (0 of 123 simulated genes at p < 0.05) was done for the species-tree set only. It was not repeated with gene trees.
### 16e. The 12 secreted-OG hits (`$ONY/secretome/results/secretome_hits_annotated.tsv`; `21_secretome_hits.py`)
| OG | Members | LRT | q | omega_s | BEB sites (near end) | Annotation |
|---|---|---|---|---|---|---|
| OG0006241 | 11 | 105.2 | 5e-21 | 2.65 | 18 (0 near an end) | Pect-lyase_RHGA_epim + Peptidase S8 (subtilisin-like) in one ~2,100-aa protein; GH55 family call; best Swiss-Prot hit: Arthroderma benhamiae exo-1,3-beta-glucanase |
| OG0010138 | 10 | 16.1 | 0.013 | 11.6 | 1 (0) | DUF4360, all members have a signal peptide; 0.13% of sites in the omega_s class |
| OG0005932 | 23 | 13.6 | 0.036 | 1.89 | 2 (1) | CLU5D |
| OG0008700 | 12 | 13.4 | 0.036 | 1.51 | none | feruloyl esterase (CE1), Peptidase S9 |
| OG0005997 | 30 | 14.1 | 0.031 | 1.45 | none | DUF3455 |
| OG0005631 | 23 | 21.7 | 1.3e-3 | 1.23 | none | serine carboxypeptidase (Peptidase S10) |
| OG0000089 | 30 | 18.4 | 4.7e-3 | 1.22 | 1 (0) | Kelch domain protein |
| OG0005983 | 29 | 22.4 | 1.3e-3 | 1.15 | 1 (0) | BiP/HSP70 (ER chaperone) |
| OG0001128 | 29 | 13.1 | 0.039 | 1.10 | none | GH31 alpha-glucosidase (PHI-virulence homologs: 30) |
| OG0004239 | 29 | 22.7 | 1.3e-3 | 1.08 | 1 (0) | no annotation |
| OG0005080 | 29 | 21.0 | 1.5e-3 | 1.03 | 1 (1) | alkaline phosphatase / sulfatase |
| OG0001107 | 29 | 22.1 | 1.3e-3 | 1.00 | none | subtilisin (S8 with I9 inhibitor domain; SUB8-like); PHI-virulence homologs: 30 |
Reading:
1. OG0006241 is the strongest candidate. 17 of its 18 BEB sites lie in alignment columns 1356-1618, a block of about 260 columns, which corresponds to the region around the C-terminal S8 domain (Pfam S8 at residues ~1480-1775 in the members). The architecture (N-terminal Pect-lyase_RHGA_epim domain, C-terminal subtilisin domain, about 2,050-2,170 aa) is found in 9 genomes with similar lengths, so it is probably not a single-genome gene-fusion error. Two members (1,102 and 1,183 aa) lack the C-terminal region. This is a reading of annotation and domain coordinates; I did not align or inspect the gene models in a browser, and I did not test whether the S8 region alone shows the signal.
2. OG0010138 has a very high omega_s from a very small site class (0.13%) in a small secreted DUF protein; this pattern is typical of one or a few variable sites and carries little weight.
3. For 9 of the 12 hits the omega_s is between 1.00 and 1.5 (sites at or near neutral). These look like relaxed or neutral sites like the neutral-class hits in phase 1, not clear positive selection. The subtilisin OG0001107 has omega_s = 1.00: it is a PHI-base virulence-linked family, but this test finds a neutral site class, not positive selection.
4. No hit was tested for gene-model errors by looking at sequences or by a trimmed re-test.
### What this does and does not show
- In both screens the hit rate at M7-M8 p < 0.05 is about 11% (single-copy 11.3%, secreted 11.5%), and neither screen has a calibration that explains it (phase 1 simulation gave 0%).
- No enrichment of PHI-base virulence homologs among conserved selection hits. No test of secreted-OG hits for PHI enrichment is possible with 12 genes (two have PHI-virulence homologs).
- Everything above is a candidate list. The link to virulence rests on family-level annotation (subtilisin, glucanase, carboxypeptidase, esterase, ER chaperone) and PHI-base homology, not on any phenotype in these species.

## Step 17. Stem-only and per-genus dimorphic foregrounds; the branch-site test is not calibrated (2026-12-16)
Run: `data/foregrounds_stem_dimorphic.tsv` (job 33081264, `$ONY/ony30bs3/`): AJE6_STEM (stem branch of the Ajellomycetaceae clade only) and terminal branches of Histoplasma (TERM_HIS), Blastomyces (TERM_BLA), Paracoccidioides (TERM_PAR). Same pipeline, trimmed alignments, 2,410 genes.
| Foreground | Genes ok | p < 0.05 | Hits (q < 0.05, omega2 > 1) |
|---|---|---|---|
| AJE6_STEM | 2,409 | 1,479 (61.4%) | 1,326 |
| TERM_HIS | 2,389 | 221 (9.3%) | 7 |
| TERM_BLA | 2,362 | 226 (9.6%) | 30 |
| TERM_PAR | 2,370 | 460 (19.4%) | 132 |
Non-dimorphic terminal controls (step 15): p < 0.05 8.1-16.9%, hits 13-77. So Histoplasma and Blastomyces are inside the control range. Paracoccidioides (19.4%, 132 hits) is above it, but Uncinocarpus (16.9%, 77 hits) is also high.
**The stem-only result is not interpretable.** 61% of genes at p < 0.05 cannot reflect 1,326 genes under selection. Median foreground omega2 is 14.6 on a median 1.9% of sites. I ran the same stem-only test on the stems of the two control clades, on the first 300 genes (`data/foregrounds_stem_controls.tsv`, job 33107131, `$ONY/ony30bs4/`):
| Stem-only foreground (300 genes) | p < 0.05 | LRT > 10 | Median LRT |
|---|---|---|---|
| AJE6_STEM (dimorphic) | 61.3% | 35.0% | 5.85 |
| GYMNO6_STEM (control) | 68.9% | 39.1% | 7.11 |
| DERM4_STEM (control) | 34.6% | 11.7% | 1.52 |
The control stems are as inflated as the dimorphic stem. The elevated rate is a property of this test setup applied to a single internal branch, not of dimorphism. Branch lengths do not explain it: the AJE6 stem has a median length of 0.48 substitutions per codon (400 genes), similar to many terminal branches (`23_branch_lengths.py`). I did not find the cause. Candidates I have not tested: arbitrary rooting of the unrooted species tree next to the stem, topology error at the stem (the species tree has known problems in this region, README step 5), branch lengths fixed from a one-ratio fit, and codon-model misfit on deep branches.
Summary of the three foreground types in this screen: clade foregrounds (6 tips) are conservative (0.4-0.5% p < 0.05), single terminal branches are inflated (8-19%), single stem branches are strongly inflated (35-69%). No branch-site result from this screen can be read as evidence for or against selection on dimorphic lineages until the test is calibrated. A calibration run on null-simulated alignments (123 genes from step 10) was submitted as job 33108934 (`$ONY/ony30sim_bs/`); its result is in step 18.

## Step 18. Branch-site calibration on null-simulated alignments (2026-12-16; job 33108934, `$ONY/ony30sim_bs/summary.txt`, `24_simcal_summary.py`)
The 123 alignments simulated under M7 without positive selection and with a homogeneous process (step 10) were run through the same branch-site pipeline (`data/foregrounds_calibration.tsv`: AJE6 clade, AJE6 stem, GYMNO6 stem, COCC1, TERM_UNC, TERM_PAR).
| Foreground | Genes ok | p < 0.05 | Rate | p < 0.01 | LRT > 10 |
|---|---|---|---|---|---|
| AJE6 (clade) | 123 | 0 | 0.0% | 0 | 0 |
| AJE6_STEM | 123 | 1 | 0.8% | 0 | 0 |
| GYMNO6_STEM | 123 | 5 | 4.1% | 2 | 0 |
| COCC1 | 120 | 2 | 1.7% | 0 | 0 |
| TERM_UNC | 121 | 2 | 1.7% | 1 | 0 |
| TERM_PAR | 123 | 0 | 0.0% | 0 | 0 |
Reading:
1. Under a null without positive selection and without lineage-specific variation, the test gives 0-4% at p < 0.05, so it is not inflated by the setup itself (tree marking, fixed branch lengths, 1-df chi-square). This corrects the wording in step 17, where I listed "the test setup" as a possible cause: the simulation rules out an intrinsic false-positive problem of the test as run.
2. The real-data rates are much higher: stems 35-69%, terminal branches 8-19%. The difference comes from properties of the real data that the simulation lacks. I did not test which one. Candidates: lineage-specific shifts in omega affecting many genes (for example relaxed constraint on a branch), gene-model and alignment errors, tree error near the stem, and saturation. A genome-wide shift would raise the rate in the same direction for every gene; this fits the pattern that the control stems are as elevated as the dimorphic stem.
3. The simulation also does not give a power estimate: it has no foreground with omega > 1, so I cannot say how many true cases the tests would detect. At clade size (0.4-0.5% in real data, 0% in simulation) the test has no demonstrated power.
Consequence for the dimorphism question: none of the branch-site results (Ajellomycetaceae clade 0 hits; Coccidioides, Histoplasma, Blastomyces similar to non-dimorphic terminal controls; Paracoccidioides above them; the stem result uninterpretable) shows selection specific to dimorphic lineages. The Paracoccidioides excess (19.4% at p < 0.05, 132 hits) was not followed up.

## Step 19. OG0006241 follow-up (Pect-lyase + subtilisin S8 group; 2026-12-16)
Data: `$ONY/og6241/` (alignments, codeml output), scripts `bin/selscan/25_og6241_region.py`, `26_og6241_variants.py`, `27_og6241_domains.py`, job `workflows/selscan_26_og6241.sh`.
Question: is the M7-M8 signal (LRT 105, 17 of 18 BEB sites in codons 1356-1618) an artefact of short or gappy members, of mixed paralogs, or of one region?
Checks:
1. Domain architecture (Pfam): all 9 long members (1,808-2,166 aa) carry Pect-lyase_RHGA_epim ([PF12708](https://www.ebi.ac.uk/interpro/entry/pfam/PF12708)) and Peptidase_S8 ([PF00082](https://www.ebi.ac.uk/interpro/entry/pfam/PF00082)). Two short members (F0DD1005_005416, 1,102 aa; FC452C90_004042, 1,183 aa) have 221 and 228 gap codons inside the BEB block. Their gene models may be truncated; I did not inspect the genome.
2. Block conservation: mean major-allele frequency per column is 0.88 (codons 1-1000), 0.80 (1000-1355), 0.65 (1356-1618), 0.70 (after). The whole block is variable, not only the BEB sites.
3. Paralogs: Paracoccidioides has 3 copies and Histoplasma 2 in the alignment, and the gene tree does not group them by genus.
Re-runs of the same two-stage codeml scheme (M0, then M1a/M2a/M7/M8; FastTree gene tree each time):
| Variant | Seqs | Codons | LRT M7-M8 | p | ω_s (M8) | Site class | BEB sites | LRT M1a-M2a |
|---|---|---|---|---|---|---|---|---|
| Original (step 16) | 11 | 1,923 | 105.2 | 1.5e-23 | 2.65 | 2.0% | 18 | 59.2 |
| Drop 2 short members | 9 | 1,923 | 105.4 | 1.3e-23 | 3.12 | 1.8% | 17 | 70.9 |
| One Paracoccidioides copy (s004) | 7 | 1,923 | 57.5 | 3.3e-13 | 2.98 | 1.8% | 14 | 0.0 |
| One Paracoccidioides copy (s006) | 7 | 1,923 | 110.6 | 9.8e-25 | 2.80 | 3.1% | 16 | 0.0 |
| Codons 1-1355 only | 9 | 1,355 | 12.3 | 0.002 | 4.39 | 0.3% | 1 | 0.0 |
| Codons 1356-1618 only | 9 | 263 | 31.0 | 1.9e-7 | 2.42 | 6.6% | 4 | 20.8 |
| Codons 1356-1618, one copy (s004) | 7 | 263 | 20.2 | 4.1e-5 | 2.23 | 7.0% | 1 | 6.5 |
Reading:
1. The M7-M8 signal does not depend on the two short members or on paralog choice. It is present with one Paracoccidioides copy (either one), with p < 1e-12 in all full-length variants.
2. The signal comes from the C-terminal block. The N-terminal 1,355 codons give a weak result (p = 0.002, 0.3% of sites).
3. M1a-M2a is 0 in the one-copy full-length runs although M7-M8 is significant. M7-M8 here may reflect a skewed distribution of ω in a fast-evolving region more than a distinct class with ω > 1. The data do not separate these.
4. With 7-11 sequences the power of the test is low and the gene tree is not the species tree. I did not run a null simulation for this gene. Other genes in this screen had the same tests with no null calibration (step 16).
5. Not tested: alignment quality of the variable block by independent aligner, gene-model correctness in the genome, lineage-specific selection, and which residues are exposed. I have no data for a functional interpretation. The group is secreted and carries a subtilisin domain, which is a known virulence-associated class in fungi, but this study has no data linking these sites to virulence or dimorphism.

## Step 20. Alignment-sensitivity check of the 12 secretome hits (2026-12-16)
Data: `$ONY/secretome_alt_linsi_identical/` and `$ONY/secretome_alt2/`; jobs `workflows/selscan_27_secretome_realign.sh`, `selscan_28_secretome_realign_fft.sh`; `04_codon_align.py` now reads `SEL_MAFFT_ARGS` (default `--auto`).
1. First attempt, MAFFT L-INS-i: all 12 codon alignments were byte-identical to the originals. `--auto` had already selected L-INS-i. This was not an independent check.
2. Second attempt, MAFFT FFT-NS-2 (`--retree 2 --maxiterate 0`), then the same codeml scheme (M7-M8 LRT, nominal p; no BH re-correction):
| OG | LRT original | LRT FFT-NS-2 | p (FFT-NS-2) | ω_s original / new | BEB sites original / new |
|---|---|---|---|---|---|
| OG0006241 | 105.2 | 102.9 | 4.4e-23 | 2.65 / 2.89 | 18 / 23 |
| OG0001107 | 22.1 | 18.7 | 8.8e-5 | 1.00 / 1.00 | 0 / 0 |
| OG0005983 | 22.4 | 26.3 | 2e-6 | 1.15 / 1.36 | 1 / 2 |
| OG0004239 | 22.7 | 31.1 | 1.8e-7 | 1.08 / 1.12 | 1 / 5 |
| OG0005631 | 21.7 | 19.1 | 7e-5 | 1.23 / 1.15 | 0 / 0 |
| OG0005080 | 21.0 | 23.4 | 8.5e-6 | 1.03 / 1.09 | 1 / 1 |
| OG0000089 | 18.4 | 16.3 | 3e-4 | 1.22 / 1.30 | 1 / 1 |
| OG0010138 | 16.1 | 16.5 | 2.7e-4 | 11.6 / 10.2 | 1 / 1 |
| OG0005997 | 14.1 | 13.7 | 0.0011 | 1.45 / 1.54 | 0 / 0 |
| OG0005932 | 13.6 | 2.7 | 0.26 | 1.89 / 3.45 | 2 / 0 |
| OG0008700 | 13.4 | 11.7 | 0.0029 | 1.51 / 1.59 | 0 / 0 |
| OG0001128 | 13.1 | 10.7 | 0.0047 | 1.10 / 1.00 | 0 / 0 |
Reading: 11 of 12 keep nominal p < 0.05 under a different alignment algorithm. OG0005932 loses the signal (p = 0.26), so its original hit depends on the alignment. OG0006241 is stable (LRT 103 vs 105). OG0001128 ends with ω_s = 1.00, so the signal there is a neutral class. FFT-NS-2 is one alternative aligner. I did not test trimmed alignments or other tools for this set, so a stable result here does not exclude alignment error.

## Step 21. Null calibration of the secretome (gene-tree) screen — design (2026-12-23; run in step 22)
Why it is needed: the secreted set (step 16d) reaches 11.5% of orthogroups at M7-M8 p < 0.05, the same rate as the single-copy set, but phase 1's calibration (step 10) was run on the species tree with fixed topology. The secreted screen differs in three ways that can each raise the rate: the tree is estimated per gene with FastTree from the same alignment that is then tested, orthogroups carry paralogs, and the sets are smaller (10-30 sequences). None of this is covered by the phase 1 result, so the 12 hits currently have no false-positive rate of their own.
Design (fixed before running; deterministic so it can be rebuilt):
- Genes: every third orthogroup with status ok in `$ONY/secretome/results/site_model_results.tsv.gz`, sorted by OG (about 110 of 333, the size of the phase 1 calibration set). `bin/selscan/28_secretome_sim_list.py`.
- Simulation: `10_simulate_null.py` unchanged, with `--real $ONY/secretome`. Per gene it takes that gene's own stage-1 branch lengths (on its FastTree gene tree), kappa, F3x4 frequencies and its 10 fitted M7 beta classes, simulates with PAML evolver, and copies the real gap pattern. M7 is true by construction, so no site has omega > 1.
- Test: `18_codeml_genetree.py` on the simulated alignments, which re-estimates a FastTree gene tree from each simulated alignment and then runs the same two-stage codeml scheme. Tree estimation error is therefore inside the calibration, which is the point of running it separately from step 10.
- Collection: `07_collect.py`, same as the real screen.
Jobs: `workflows/selscan_29_secretome_sim.sh` (evolver), `selscan_30_array_secretome_sim.sh` (codeml array; the array size is printed by step 29), `selscan_31_collect_secretome_sim.sh`.
Reading fixed in advance: the uncorrected M7-M8 rate in `$ONY/secretome_sim/results/summary.txt` is the false-positive rate of the gene-tree screen under a null without positive selection. If it stays near the phase 1 result (0-4%), the real 11.5% is not produced by the gene-tree procedure and the 12 hits keep their q-values. If it approaches 11.5%, the secreted hits are not distinguishable from the null and the whole list, OG0006241 included, has to be reported as uncalibrated. As in step 10, the simulation contains no alignment or gene-model error and no positive selection, so it bounds false positives only and gives no power estimate.

## Step 22. Result of the secretome null calibration (2026-12-24; jobs 33592123, 33592147, 33592148; `$ONY/secretome_sim/`)
Run exactly as fixed in step 21: 111 of the 333 orthogroups with status ok (every third, sorted by OG), each simulated once under its own fitted M7 (PAML evolver, no site with omega > 1, real gap pattern copied), then put through `18_codeml_genetree.py`, which re-estimates a FastTree gene tree from each simulated alignment before running the same two-stage codeml scheme. All 111 simulated and all 111 codeml runs finished with status ok; no failures and no timeouts. Median 21 taxa and 413 codons, so the simulated set matches the real one in size (same median taxa).
| | simulated null | the same 111 orthogroups, real data |
|---|---|---|
| M7-M8 p < 0.05 (uncorrected) | **0 (0.0%)** | 13 (11.7%) |
| M7-M8 q < 0.05 | 0 | 2 |
| maximum LRT | 5.68 (p = 0.058) | - |
| median LRT | 0.00 | - |
| BEB sites at P > 0.95, all genes | 0 | - |
| genes with M8 omega_s <= 1.01 | 47 of 111 (42%) | 28 of 111 (25%) |
Readings:
1. **The gene-tree procedure does not produce the excess.** Estimating the tree with FastTree from the same alignment that is then tested, with paralogs present and only 10-30 sequences, gives 0% where the real set gives 11.7% on the same genes. So the 11.5% rate of the secreted screen (step 16d) is not an artefact of the procedure, and the 12 hits keep the q-values reported there. This matches phase 1 (step 10: 0 of 123 on the species tree) and extends it to the set the hits actually come from.
2. **What the real excess is remains untested.** The simulation has no alignment error, no gene-model error, no paralogy that the gene tree gets wrong, and no variation in selection between lineages. The excess comes from something the simulation lacks; this run does not say which, exactly as in step 10. For the secreted hits, step 20 (re-alignment with FFT-NS-2) is the only test of one of those causes, and OG0005932 failed it.
3. **The test is conservative here, so there is still no power estimate.** 0% where a correctly calibrated 2-df chi-square would give 5% is the same conservatism seen in phase 1. Nothing in this run says how many true cases the screen would find.
4. **A boundary omega_s is a normal outcome under the null.** 47 of 111 simulated genes have M8 omega_s <= 1.01 even though no site in them has omega > 1. The "neutral class" group in the real hits (step 7b, and 9 of the 12 secreted hits in step 16e) is therefore what M8 does when there is nothing to find, which supports treating those hits as uninformative rather than as weak positive selection. It is also why the significance, not omega_s, is what the calibration bears on.
5. Of the 12 secreted hits, 2 (OG0001128, OG0005080) fall in this calibration subset; both are near-neutral hits (omega_s 1.10 and 1.03). OG0006241 was not in the subset, which was chosen by position, not by result.
Jobs were run from a clone of merged `main` at `$ONY/_calibration_repo` because the shared `BFD_dashboard` checkout was on another branch with uncommitted work; nothing outside `$ONY/secretome_sim/` was written.

## Step 23. Gene-model screen of the candidates (2026-12-28; jobs 33805133/33805219/33805322; `$ONY/gene_model_screen/`)
Rules fixed before any model was looked at: `docs/superpowers/specs/2026-12-26-candidate-gene-model-screen-design.md`. Script `bin/selscan/29_gene_model_screen.py`, reading the funannotate GFF3, CDS and scaffolds of each member's genome. 63 candidates, 1,789 member gene models, 115 BEB sites.
| Set | n | drop | doubtful | stands | no sites |
|---|---|---|---|---|---|
| A positive candidates (28 + 2 with differing omega_s) | 30 | 7 | 14 | 0 | 9 |
| B all-BEB-sites-at-an-end genes (the step 12 control) | 14 | 10 | 4 | 0 | 0 |
| C Coccidioides branch-site candidates (suspect = false) | 7 | 0 | 6 | 0 | 1 |
| D secreted hits | 12 | 3 | 3 | 1 | 5 |
**The control works.** Set B is the genes whose BEB sites all sit within 20 codons of an alignment end, which README steps 8 and 12 read as annotation artefacts without looking at a model. 10 of 14 are dropped by the fixed rule, and none stands. RAD50 (OG0003601), the strongest site-model hit and the gene step 11 declined to count, is dropped (2 of its 4 sites flagged). So the screen reproduces the earlier eyeball calls on the cases where those calls were confident.
**The gene models are formally clean, and that is the limit of this screen.** Of 1,789 member models, none has a non-ATG start, a missing terminal stop or a CDS length that is not a multiple of 3; 27 lie within 1 kb of a contig end. 141 (7.9%) have an alternative in-frame ATG upstream of the annotated start within 300 bp, so their N-terminus is a predictor choice rather than a determined boundary. An intact ORF is not evidence that a model is right, which is why "stands" is reached by one candidate in 63: the rule requires no flag anywhere, and that is a high bar in a 30-genome alignment, not a verdict that the other 62 are artefacts.
**What actually flags a site.** Of 40 site flags, 27 are columns where at least 30% of members have no residue, and 13 are exon-exon junctions within 2 codons of the site in at least two members (the foreground member for a branch-site candidate). 10 of 115 sites could not be mapped to a member's protein by a unique 5-residue window and are counted as unflagged, which biases the screen towards keeping candidates.
**Per set.**
1. **A (site-model positives).** 7 dropped: OG0003601 (RAD50), OG0003519, OG0002475 (Pop1), OG0004846, OG0003410, OG0004027, OG0002282 (FAB1). 14 doubtful, 9 have no BEB site at all and so cannot be judged from sites. No candidate stands. The 5 genes read by hand in step 12 all come out doubtful rather than drop: their models are intact, and the end-of-alignment variation that step 12 saw is not visible in the GFF3. That is a limit of the check, not a contradiction of step 12.
2. **B (control).** As above.
3. **C (Coccidioides branch-site).** None dropped, none stands, 6 doubtful. One site-level finding: in OG0002918 (gamma-glutamylcyclotransferase) the Coccidioides model alone has an exon junction within 2 codons of BEB site 26, while 17 to 20 other members carry junctions beside sites 3 and 28 and Coccidioides does not. A foreground-specific intron position next to a foreground-specific signal is the pattern that would produce a false branch-site result, so OG0002918 is the weakest of the seven. OG0005211 has no BEB site.
4. **D (secreted).** Dropped: OG0005080, OG0000089 and OG0005932, all on gappy columns (33-48% of members with no residue). OG0005932 is the hit that already failed the FFT-NS-2 re-alignment test in step 20, so two independent checks now reject it. OG0005983 (BiP/HSP70) is the only candidate in the whole screen that stands, and its omega_s is 1.15, i.e. near-neutral.
5. **OG0006241, the headline secreted candidate: doubtful, and the doubt is not about the models.** Its 9 long members have CDS of 6,165-6,501 bp in 19-23 exons, none near a contig end, all with complete ORFs; the gene is not a fusion artefact. Of its 18 BEB sites, 17 sit in columns with 9-18% gaps and no exon junction within 2 codons in any member; only site 1859 is flagged, on a 36%-gap column. The candidate is "doubtful" solely because 10 of 11 members carry a member-level flag, which is masking by `04_codon_align.py` in 9 cases and the two short members in the others — and step 19 already showed the signal survives dropping both short members. On the evidence of the gene models alone, there is nothing wrong with this orthogroup.
**Corrections made during the run, both after seeing output and before any call was written up.** (a) The first run treated a member-level flag (length or exon-count outlier, or any masking anywhere in that member) as flagging every site in that member; G4 was then the reason for 93% of flagged sites and OG0006241 came out 18/18 flagged on nothing site-specific. The spec flags a masked or gapped segment *where it covers the signal region*, so the site rule was rewritten to the site-specific form above and everything re-run; run 1 is kept in `$ONY/gene_model_screen_run1/`. (b) The branch-site sites were read from `branchsite_hits_reviewed.tsv`, which has no BEB column, so all seven C candidates had no sites in runs 1 and 2; they now come from `branchsite_hits.tsv`.
**Not done.** G6, the second genome from the same genus, was not run: it needs an orthologue search per flagged member and would change a call in at most two places (the Coccidioides intron in OG0002918, and the N-terminus of RAD50). G5 found no same-orthogroup neighbour within 5 kb anywhere, so there is no evidence of a split model, but for 61 of 63 candidates the orthogroups are single-copy and G5 could not have found one. No RNA-seq exists for these genera, so no exon boundary in this screen is confirmed against a transcript.
**What this changes in the candidate list.** 10 candidates are dropped (7 of set A, 3 of set D). The remaining site-model and secreted candidates are not confirmed by this screen; they are candidates whose gene models show no defect at the sites, which is a weaker statement, and the one gene that formally stands is a near-neutral hit.
