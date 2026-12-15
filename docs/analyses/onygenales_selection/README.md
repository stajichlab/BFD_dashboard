# Onygenales positive-selection screen, phase 1 (site models)
Running log. Design: `docs/superpowers/specs/2026-12-12-onygenales-selection-screen-design.md`. Nothing here is committed. Scripts: `bin/selscan/`, jobs: `workflows/selscan_*.sh`. Large files: `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/` (called `$ONY` below).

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
