# Plan: intrinsic disorder (IDR/IDP) menu, organization analysis, and later clustering

Written 2026-12-14 by a Claude Sonnet 5.5 session (`bfd-wgd-introns`). It draws on two Opus subagent reports (a menu and analysis review, and a literature search on clustering). Nothing in this file is implemented. No result here is final.

Evidence labels used below:
- CHECKED-BY-ME: I read the code or ran the query myself.
- REVIEWER: a subagent ran the query on a sample; I did not re-run it.
- LIT: from the literature subagent. It read full text for Zarin 2019, Ruff 2025, Pritisanac 2026, CAID2 and Sangster 2025. Other papers: abstract or metadata only.
- UNVERIFIED: no source confirmed it.

## 1. What exists

| Item | Where | State |
|---|---|---|
| Pre-registered DeepLoc + IDR report (H1-H7, controls C1-C5, post hoc checks) | `docs/analyses/deeploc_idp/README.md`, results in `results/`, scripts 01-04 | Done 2026-11-16 (post hoc 2026-11-21). Not on the site. |
| Two genome-level IDR figures | `docs/quarto_summary/05_functional_domains.qmd` ("Intrinsic disorder"); notes in `06_data_notes.qmd` | On the site |
| Disorder numbers in other reports | `docs/analyses/kingdom_domains/README.md` (around lines 513-551), `antarctolithica`, `kickxellomycota` | Not on the site |
| Segment table (one row per IDR segment) | `Fungi_BFD_runs/tables/idp.parquet` (2.4 GB, 234.5 M segments) | Not used by any analysis |
| Per-protein summary | `Fungi_BFD_runs/tables/idp_summary.parquet` (1.2 GB) | Used by all earlier work |

Earlier results (from the report; verdicts by its pre-set rules): H1 TFs more disordered than other nuclear proteins, supported (+0.124, 19 of 20 classes). H2 unannotated more disordered, supported (+0.162, 20 of 20). H3 secreted less disordered, supported (-0.137, 18 of 20). H4 GC dependence, mixed (rho 0.19). H5 nuclear share rises with proteome size, killed (rho -0.23, opposite sign). H6 Microsporidia less disordered, supported (-0.19, 30 genomes). H7 effector-like candidates, weak. Control C4 failed (43% of CFEM, LysM, CAP and Chitin_bind_1 proteins pass the strict secretion filter).

## 2. How the IDR tables were made (CHECKED-BY-ME, code)

Source: `Fungi_BFD*/nextflow/bin/gather_AIUPred.py` (copy seen in `Fungi_BFD_wt_telomere_run`); module in `nextflow/modules/BFD/IDP/main.nf` (REVIEWER: AIUPred 2.1 module, default disorder mode, no binding mode).
- A residue is disordered when its score is at least 0.5.
- A segment is a maximal run of such residues. Segments shorter than 30 aa are dropped (`--idp_length 30`). Short dips are not merged.
- A summary row is written only for a protein with at least one run of 30 aa or more.
- `IDP_residues` counts ALL residues with score >= 0.5, short runs included. `IDP_fraction` = `IDP_residues` / length.
- So the segment sum is always <= `IDP_residues`. This explains the mismatch noted in the 2026-11-16 report. It is a definition difference, not a data error (REVIEWER: segment sum equal in 17.5% of 248,047 sampled proteins, lower in 82.5%, never higher; median deficit 16 residues; segments never overlap).
- A protein with no row means "no run of 30 aa or more at score 0.5" only in a genome that was processed.
- The raw per-residue score files (`*.iupred.txt.gz`) may still exist. NOT CHECKED.

## 3. Problems found before any new work

1. **Unprocessed genomes (REVIEWER).** 983 of 24,354 genomes have no IDP row at all (719 Ascomycota, 204 Basidiomycota, 29 Mucoromycota, 21 Microsporidia, 8 others). "No row" there means "not run".
2. **Effect on earlier work (CHECKED-BY-ME).** `01_build_cube.py` counts a missing row as 0 (`no row = 0`). In the current database, 70 of 1,696 annotated genus representatives (4.1%) have no `idp_summary` rows (33 Ascomycota, 23 Basidiomycota, 8 Microsporidia, 2 Sanchytriomycota, 1 each Chytridiomycota, Mucoromycota, Rozellomycota, Entomophthoromycota). The 2026-11-16 analysis used 1,669 representatives. NOT CHECKED: how many of its 1,669 were unprocessed then. If any were, their IDR_all0 was 0 by construction. This is a risk to H4, H5, H6 and the genome figures. H6 (Microsporidia) is the most exposed: 8 Microsporidia representatives lack rows now.
3. **"Median disorder" on the kingdom-domains page and in the site figures** may be conditional on having a row (REVIEWER; the site data notes say proteins without a row are not counted). In Microsporidia only about 10% of proteins have a row, so a median among proteins with a row is not comparable with other clades. NOT CHECKED in the kingdom-domains code.
4. **Row share depends on length (REVIEWER, sample).** Proteins 50-99 aa 33.7%, 100-299 aa 48.1%, 300-999 aa 67.6%, 1,000 aa or more 90.2%. Part of this is mechanical (a longer protein has more chances to hold one 30-aa run).
5. **Terminal effect (REVIEWER, sample of 40 genomes).** 32.7% of segments start at residue 1 and 28.9% end at the C-terminus. Residue 1 holds 129,615 segment starts; residues 2 and 3 hold 694 and 425. This sharp edge is not tested. Causes could be signal or transit peptides, gene-model start errors, or predictor edge behaviour.
6. **Fragmentation.** 7.3% of gaps between consecutive segments are shorter than 5 aa (REVIEWER), so segments per protein depends on the no-merge rule.
7. **Segment length percentiles (REVIEWER, all 234.5 M segments).** 5% 33; 25% 51; median 81; 75% 144; 95% 367; 99% 679; maximum 14,832; 76.5% are at least 50 aa.

## 4. Decisions for the owner

| # | Decision | Default I would use if you do not choose |
|---|---|---|
| D1 | Rerun AIUPred on the 983 unprocessed genomes, or exclude them | Exclude them in every analysis and say so. Do not count them as 0. |
| D2 | Recompute the old IDR figures and tables with unprocessed genomes removed and no-row = 0 inside processed genomes, or relabel them conditional | Recompute, then replace in place, as you asked for the WGD pages. |
| D3 | Primary long-IDR threshold: 30 aa (the table floor) or 50 aa | 30 primary, 50 as sensitivity. |
| D4 | Merge gaps shorter than 5 aa between segments | Report both merged and unmerged. |
| D5 | Genus representative: current flag, or best BUSCO among processed genomes | Best BUSCO among processed genomes, fixed before any run. |
| D6 | May the candidate tree (v1) be used as a labelled sensitivity analysis | Yes, labelled, never for verdicts. |
| D7 | Add other predictors (low complexity, prion-like, phase separation) or keep AIUPred only | Keep AIUPred for the organization analysis. Add others only in the clustering stage. |
| D8 | Keep raw per-residue scores for re-thresholding | Check whether they exist first. |
| D9 | Scope and acceptance criteria of the clustering stage | See section 7. |

## 5. Menu ("Disorder"), after the review

1. **Overview, method and status.** What exists, what is done. A method box: AIUPred (version to confirm), 0.5 threshold, 30-aa floor, row rule, `IDP_fraction` definition, 983 unprocessed genomes. Coverage table (genomes processed per phylum; row share per length bin). Limits are merged into this page (no separate notes page).
2. **Genome and clade patterns.** IDR density per class with unprocessed genomes removed and no-row = 0 (D2). Density against proteome size at matched length. The kingdom-domains table, recomputed.
3. **Hypothesis results (earlier work).** H1-H3 and H6, controls C1-C3 and C5, post hoc GC-adjusted tables. Cut the DeepLoc material that does not bear on disorder. State the unprocessed-genome risk on this page until D2 is done.
4. **Organization (new).** Segment length distribution, segments per protein, terminal placement against a null, share of mostly and fully disordered proteins (coverage from segments), by length bin.
5. **Composition and context (later).** Amino-acid composition of IDRs against the rest of the proteome; overlap with Pfam domains; signal peptide and transmembrane overlap; BUSCO and annotation-class strata.

Out of scope for now (needs new tools and tables): phase separation, prion-like and low-complexity scans.

## 6. Organization analysis: pre-registration (to be committed BEFORE any run)

Rules for all metrics:
- Unit: one representative genome per genus (D5). Processed genomes only (D1). Class as stratum (classes with at least 8 genus representatives, as before).
- Metrics are computed from segments (`idp.parquet`), not from `IDP_fraction`. Segment-based residue counts are exact once the 30-aa floor is stated.
- Length bins: 49-99, 100-299, 300-999, 1,000 and over. Where terminal share is compared, also use finer bins or the null model below, because terminal share falls from 79% to 20% across the bins.
- One primary statistic per hypothesis. Benjamini-Hochberg over primary statistics only. Everything else is descriptive and labelled so.
- A burden check is run for gene-model quality: BUSCO completeness and annotation training class as strata (availability per genome NOT CHECKED).

Controls (a failed control caveats every result that depends on it):

| Control | Test | Pass |
|---|---|---|
| OC1 integrity | Segments are at least 30 aa, do not overlap, segment sum is at most `IDP_residues`, no included genome has zero rows | 100%. Any failure stops the analysis. |
| OC2 predictor sanity | TF proteins have more long-IDR residues per 100 aa than mitochondrial carriers (PF00153) at matched length | positive in at least 90% of classes |
| OC3 terminal null | Observed terminal-touching share against a null that moves each segment to a random position inside its own protein | report observed/expected per bin |
| OC4 gene-model control | Repeat OC3 on a quality subset (for example BUSCO single-copy genes, or proteins with transcript support) | pass if the excess does not drop by more than half |
| OC5 targeting-peptide control | Repeat the N-terminal metric after removing proteins with a SignalP call or a DeepLoc mitochondrion call | the excess remains |

Hypotheses (proposed by the reviewer; thresholds are proposals for owner review):

| # | Hypothesis | Supported if | Killed if |
|---|---|---|---|
| O1 | Segments touch the N-terminus more often than the null in the 300-999 bin | observed/expected above 1.2 in at least 90% of classes, and OC4 and OC5 pass | at or below 1.0 in at least 40% of classes |
| O2 | At matched length, Microsporidia have fewer long IDRs per protein and shorter median segments | median genome contrast below 0 and bootstrap interval excludes 0 | median at or above 0 |
| O3 | Share of proteins with an IDR of at least 50 aa rises with proteome size (class-demeaned, per bin) | rho at least 0.20 | absolute rho below 0.10. Test two-sided. |
| O4 | Long-IDR density tracks genome amino-acid composition (proline + serine + glutamine share; `aa_freq` grain NOT CHECKED) | rho at least 0.30 triggers adjusted versions of O1-O3 | descriptive only |

Not tested as a hypothesis: "mostly disordered proteins lack Pfam hits" (partly true by construction, because Pfam models rarely match disordered sequence).

Outputs by page: page 1 method box and coverage table. Page 2 recomputed density per class and density against proteome size. Page 4 segment-length ECDF per bin, segments per protein, observed/expected terminal plots with OC4 and OC5 overlays, share of proteins with segment coverage of at least 0.5 and at least 0.9, per-class table.

## 7. Clustering of IDRs (later stage): best practice from the literature (LIT)

Facts:
- Alignment clustering of IDRs fails: only about 5% of disordered segments are conserved (Zarin 2019). The field uses bulk "molecular features" (composition, charge patterning, repeats, motifs) and compares them with a null.
- Zarin 2019: 4,646 yeast IDRs, hierarchical clustering (average linkage, uncentred-correlation distance), at least 23 clusters; GO enrichment (hypergeometric, BH FDR 5%) and permutation tests; composition control by k-means on composition z-scores and random clusters matched for composition.
- Ruff 2025 (GIN, human): k-means on IDRs of length 100-300 (n = 4,529) to limit length effects; the rest assigned to the nearest centroid; k = 30 chosen from inertia because silhouette was flat over k = 10-100; z-scores capped at +/-3; a rerun on all IDRs of 30 aa or more matched 23 of 30 clusters. Features: 90 z-scores (54 composition, 36 patterning against 10^5 scrambles).
- Pritisanac 2026 (human map): longer IDRs have more extreme z-scores; cosine distance reduces this; randomized GO labels gave enrichment in 4% of clusters; about 40% of clusters had no GO enrichment.
- Singleton and Eisen 2024 (Drosophila, more than 7,500 IDRs): widespread constraint, "limited evidence" of clusters with specific functions. Fungal clusters may not map to function either.
- Taxon confound (Hou 2026): absolute feature values differ across taxa; shifts relative to each taxon's own background are what carry signal. Normalize per genome or clade.
- NARDINI exists because older patterning parameters are not comparable across IDRs of different composition and length (Cohan 2022).
- Sangster 2025: a one-hot composition baseline separated IDR from domain segments about as well as protein-language-model embeddings. Always include a composition-only baseline.
- Predictors: CAID1 (Necci 2021) and CAID2 (Del Conte 2023) show no single method best on every reference set; AlphaFold-based calls detect order better than disorder; runtime and accuracy are inversely related. IDR calls differ by predictor (Ruff: 24,508 human IDRs from MobiDB, 28,864 from AlphaFold RSA). The 30-aa minimum is common (Zarin, Ruff; Ward 2004); MobiDB-lite 4.0 uses 20 aa. A formal justification of 30 is UNVERIFIED.
- UMAP and t-SNE are for display only (Chari and Pachter 2023). Leiden is preferred to Louvain (Traag 2019).
- Scale: linclust handles 1.6 billion sequences in about 10 hours (Steinegger and Soding 2018); FAISS builds kNN graphs for 10^9 vectors (Johnson et al., arXiv 2017). No IDR-specific proof at 10^8 scale; subsample-then-assign is plausible and untested here. HDBSCAN and mini-batch k-means for IDRs: UNVERIFIED.

Proposed design (a proposal, not a verified method):
1. Fix one predictor and threshold (here: the existing AIUPred segments, 30 aa) and run a second predictor (for example metapredict, whose CAID ranking is not verified) on a stratified subsample to report call agreement.
2. Cluster within a length band (for example 100-300 aa), assign other IDRs to the nearest centroid; report a sensitivity run on all IDRs of 30 aa or more.
3. Features: composition, FCR, NCPR, kappa, Omega, hydropathy, a complexity score, with NARDINI-style scramble z-scores. Normalize per genome or clade.
4. Sample representatives balanced by taxon (not by sequence redundancy removal), 10^5 to 10^6 IDRs (untested size); fit k-means or a Leiden kNN graph; assign the rest with approximate nearest neighbours; pre-register a k range; bootstrap and seed stability.
5. Required nulls: composition-preserving shuffles; a composition-only k-means baseline (report the gain over it); length-matched and GC-matched random clusters; randomized GO or Pfam labels.
6. Validation: held-out taxa and proteins; Pfam and GO enrichment with BH; DeepLoc localization; check *S. cerevisiae* IDRs against the Zarin 2019 clusters.
7. Embeddings (ESM or ProtT5) only as a secondary arm, against the composition baseline.

Open risks: GC and codon-usage bias in amino-acid composition drive clusters; gene-model errors in 24,000 assemblies create false IDRs; fungal clusters may not map to function; predictor bias across clades is not benchmarked for fungi; without orthologs there is no evolutionary-signature signal.

## 8. Order of work

1. Decisions D1-D5 (owner).
2. Check how many representatives of the 2026-11-16 analysis were unprocessed; if any, rerun H4-H6 and the genome figures with them removed. Replace figures and tables in place.
3. Write the organization pre-registration (section 6) as its own dated file and commit it before running.
4. Build `bin/idr/` scripts (segment metrics, nulls, per-class tables), run on SLURM, write the reports to `docs/analyses/idr_organization/`.
5. Build the Disorder menu pages from the reports (as the Introns pages were built).
6. Plan the clustering stage as a separate pre-registration after steps 2-5 give a clean, processed-genome-only baseline.

## 9. Key papers to read first (LIT, with DOI)

1. Zarin et al. 2019, eLife 8:e46883, https://doi.org/10.7554/eLife.46883
2. Ruff et al. 2025, Cell 189:323, https://doi.org/10.1016/j.cell.2025.10.019
3. Pritisanac et al. 2026, PNAS 123, https://doi.org/10.1073/pnas.2604562123
4. Singleton and Eisen 2024, PLoS Comput Biol 20:e1012028, https://doi.org/10.1371/journal.pcbi.1012028
5. Del Conte et al. 2023 (CAID2), Proteins 91:1925, https://doi.org/10.1002/prot.26582
6. Cohan et al. 2022 (NARDINI), J Mol Biol 434:167373, https://doi.org/10.1016/j.jmb.2021.167373
7. Sangster et al. 2025, PLoS Comput Biol 21:e1012929, https://doi.org/10.1371/journal.pcbi.1012929
8. Hou et al. 2026, Genome Biol, https://doi.org/10.1186/s13059-026-04164-1

Other tools named by the literature report (each exists as described there; not all opened): localCIDER (Holehouse 2017), SHEPHARD, ALBATROSS (Lotthammer 2024, Nat Methods), PARROT (Griffith and Holehouse 2021, eLife), metapredict V3 (bioRxiv 2024), PLAAC (Lancaster 2014), MMseqs2 linclust, FAISS.

## 10. Owner decisions and the cause of the 983 unprocessed genomes (2026-12-14)

Owner decisions: D1 = rerun AIUPred on the unprocessed genomes, launched through the BFD Nextflow pipelines (not by hand). D2 = recompute the old IDR figures and tables and replace them in place (done after D1 so that they are computed once on the final data).

The owner expected every genome to be triggered by the BFD Nextflow runs. What I found (CHECKED-BY-ME, 2026-12-14; lists in `docs/idr/data/idr_297_files_not_merged.txt` and `docs/idr/data/idr_686_never_run.txt`):
- 24,354 genomes have protein-coding genes (`gene_info`). `idp_summary.parquet` (built 2026-12-02 22:45) covers 23,371. The difference is 983.
- The pipeline keeps AIUPred output in `Fungi_BFD_runs/results/function/aiupred/<bucket>/<LOCUSTAG>.{aiupred.txt.gz,idp.csv.gz,idp_summary.csv.gz}`. That folder has IDP summary files for 23,704 genomes.
- **297 of the 983 have non-empty output files (1,797,777 summary rows in total), all newer than the merged table.** The pipeline ran them after the 2026-12-02 merge. The table was not rebuilt. These need `MERGE_IDP` only.
- **686 of the 983 have no AIUPred file at all.** They hold 6,527,083 protein-coding genes (492 Ascomycota, 146 Basidiomycota, 24 Mucoromycota, 16 Microsporidia, 6 Chytridiomycota, 1 Rozellomycota, others). They do have DeepLoc and TMHMM rows in the tables, so other functional steps ran for them and the IDP step did not.
- `nextflow/param_files/params_functional.yaml` sets `run_idp: false`. `BFD_function_full/params_full_nomerge.yaml` sets `run_idp: true`. In the full run's log (`bfd_full.32519723.log`, last written 2026-12-01 09:28) one of the 686 (F00BBBA3) has a `RUN_TMHMM` line and no `RUN_IDP` line.
- NOT DETERMINED: why those 686 were not run. The consistent explanation is that they were processed by runs with `run_idp: false`, or by a run that stopped before the IDP step. I did not confirm this from the run logs.
- Also relevant: the six re-annotated genomes with new locus-tag prefixes (`docs/NOTE_reannotated_genome_prefixes_2026-11-25.md` in `Fungi_BFD_runs`) have table rows under old prefixes. Whether any of them is among the 983 was not checked.

A live pipeline run already covers part of this (CHECKED-BY-ME 2026-12-14):
- `Fungi_BFD_runs/BFD_function_full/` runs `nextflow run Fungi_BFD/nextflow/main.nf -profile BFD -params-file params_full_nomerge.yaml -resume` (Nextflow 26.10.7), started 2026-12-12 12:04, with `run_idp: true`, `skip_merge: true`. It was still submitting tasks on 2026-12-14 09:27 (RUN_TARGETP 2,189, RUN_EGGNOG 2,187, RUN_TCDB 2,045 and RUN_IDP 93 tasks submitted in the current log).
- All 93 RUN_IDP tasks it submitted are among the 297 genomes with files newer than the merged table. None of the 686 genomes without files has had a RUN_IDP task submitted yet. Why is not known: the run may not have reached them, or something excludes them. NOT CHECKED: the order in which the run walks `samples.csv`.
- This run has `skip_merge: true`. The merge is a separate step (`BFD_function/run_BFD_merge.sh`). So the 297 will not appear in `idp_summary.parquet` until a merge runs after this run finishes.
- A second Nextflow run against the same `results/` storeDir and a different work directory would risk duplicate work and conflicting writes. So I did NOT launch one.

Decision (2026-12-14): wait for the live run. Then:
1. When `BFD_function_full` finishes (or is stopped by the owner), recount the genomes that lack AIUPred files (`docs/idr/data/idr_686_never_run.txt` is the starting list).
2. If any still lack files, ask the owner to run a targeted pass: `run_BFD_full.sh` style launcher, `run_idp: true`, a samples file with only those genomes. Do not start it while the live run is active.
3. Run the merge (`run_BFD_merge.sh`, MERGE_IDP) so `idp.parquet` and `idp_summary.parquet` cover all genomes; write a manifest (none exists for the IDP tables).
4. Check: every protein-coding genome has rows, or a documented empty output. A genome with an empty summary (no 30-aa run) is valid and is not "not run".
5. Then D2: recompute the IDR figures and tables and replace them in place.

## 11. Earlier IDR landscape work on branch `idp-domains` (found 2026-12-20; read by me, not re-run)

Where: GitHub branch `idp-domains` (commits `40615dd`, `8c20267`, `e9d04f9`), worktree `BFD_dashboard/.claude/worktrees/idp-domains`, folder `docs/analyses/idp_domains/`. It was made on 2026-12-12 in another session. It was not merged and had no remote copy until 2026-12-17 (pushed as a backup).

What it holds:
- Landscape (scripts 01-07, "not pre-registered", first pass): IDR abundance, Pfam by IDR-fraction bin, segment placement, composition, phylogenetic signal on the candidate tree. Three Quarto pages `23_idr_abundance.qmd`, `24_idr_pfam.qmd`, `25_idr_placement_evolution.qmd`, **not rendered**. **Page numbers 23 to 25 are already used by the intron pages on `main`** (`23_intron_status.qmd` and others). They must be renumbered before any merge.
- Follow-up checks A to E, with rules written before the run (`CHECKS_DESIGN.md`): A artifact audit (complete versus incomplete gene models; SignalP/DeepLoc targeting), B introns relative to IDRs, C paralog divergence of IDR content, D low complexity and homorepeats, E TF-family IDR excess against family size (phylogenetic contrasts, candidate tree).
- Results committed in `results/checks/`: audit (A), paralog class summary (C), TF contrasts (E). Results for B and D were parquet files in `Fungi_BFD_runs/analysis/idp_domains/` (dated 2026-12-12). They were summarised on 2026-12-20 (see below).

Numbers I read from the files (not re-run; not checked against its decision rules except where stated):
- A1: only 22 genomes qualified; median incomplete-minus-complete difference -0.022 (C-terminal) and -0.029 (N-terminal). Both are below its 0.03 rule.
- A2: proteins with a SignalP call have **fewer** N-terminal IDRs than proteins without one (median rate ratio 0.36 over 1,677 genomes; C-terminal 0.72). Its rule tested for excess (ratio inside 0.9-1.1 = no excess). The result is a deficit.
- C: per-class median partial rho between paralog IDR difference and dS ranges from -0.056 to +0.129 (24 classes listed in the first rows I read). I did not apply its rule.
- E: 19 TF families tested; the log reports 12 with a link (q < 0.05 and |r| >= 0.15). Most contrasts are negative (for example Fungal_trans_2 r = -0.50). Tip-level and contrast signs differ for some families (Forkhead: tip rho +0.02, contrast r -0.21).

Problems that carry over (same as section 3):
- The README says the predictor and settings are "not recorded" and "no row = 0 (not confirmed)". Section 2 now records them (AIUPred 2.1, 0.5, 30 aa; no row means no run of 30 aa or more). The "no row = 0" rule is valid only inside processed genomes.
- Genus representatives were taken as `is_genus_rep` with no processed-genome filter. 70 of 1,696 representatives had no `idp_summary` rows on the old table.

Decisions to add (proposed; owner to confirm):
1. D2 scope: after the data freeze, rerun `idp_domains` scripts 01-13 on processed genomes and replace the committed results and figures. Do not merge pages 23-25 as they are.
2. Merge the idp_domains pages into the planned Disorder menu (section 5) instead of building a second set. Renumber.
3. Overlaps with the pre-registration: A2 gives data for OC5 (targeting peptides) and A1 for OC4 (gene-model quality). E names TF families (`tf_inventory`), which can fix the TF set for OC2 in the pre-registration addendum. B and C are not in the organization pre-registration and stay as their own pre-registered checks.

### 11a. Checks B and D, summarised 2026-12-20 (branch `idp-domains`, `CHECKS_RESULTS_B_D.md`)
Rules applied as written. Read from the result parquet by `14_summarize_B_D.py`; not re-run by another method.
- **B (introns and IDRs), 1,609 genomes:** median share of introns inside IDR segments 16.2%; median observed/expected 0.71 (matched null) and 0.73 (uniform null); 96.1% of genomes below 1. The rule counts 37 of 39 classes as associated (a depletion). The exceptions are Saccharomycetes (0.96) and Pichiomycetes (0.97). Caveats: 9 of 39 classes have fewer than 5 evaluable genomes (6 have one); `codon_position` base not checked.
- **D (low complexity and homorepeats), 1,626 genomes:** SEG masks 20.8% of IDR residues against 3.9% in proteins without an IDR (expected by construction). The homorepeat rule (shuffle p below 0.01) cannot be met with 20 shuffles (smallest p 0.0476). Observed/expected ratios are unstable (near-zero expectation). Rerun with at least 1,000 shuffles and a stronger null before any claim.
- **For the plan:** B is a candidate result for the Disorder pages after a rerun on the data freeze, with its own dated rule for the class-size floor. D needs a rerun. Neither enters the organization pre-registration.
