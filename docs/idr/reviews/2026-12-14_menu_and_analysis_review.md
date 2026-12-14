# Review of the "Disorder" menu and the IDR organization plan

Source: report of an Opus subagent (read-only review), delegated by Claude Sonnet 5.5 session `bfd-wgd-introns` on 2026-12-14. Kept verbatim, only the headings level changed. It is model output. Numbers marked as from samples come from the reviewer's DuckDB queries (`checks.sql`, `checks2.sql`, which were in the session scratchpad and are not kept). The session verified only these items itself: the AIUPred code rules (threshold 0.5, 30-aa floor, row rule, `IDP_residues` definition) and the count of 983 genomes without IDP rows (24,354 genomes with protein-coding genes against 23,371 in `idp_summary`). Everything else here is NOT re-run.

---

All numbers come from read-only DuckDB queries on the parquet files, run 2026-12-14. Checks (b)–(d) and the placement shares use a sample of 40 genomes (403,016 proteins, 396,673 segments), chosen by hash of `species_prefix`, so the selection is not random by biology.

## Predictor provenance (found)
- There is no `idp*.json` manifest. The `_manifest/` folder holds 6 files and none is for IDP. The parquet files have no key-value metadata.
- The tool is found in the code. `Fungi_BFD/nextflow/modules/BFD/IDP/main.nf` runs `aiupred.py -i ... -o ...` with the `aiupred` module. `module show aiupred` reports `aiupred-2.1`, and the script header says "Version 2.0". It runs in default disorder mode, without `-b` binding.
- Segments and the summary are made by `Fungi_BFD/nextflow/bin/gather_AIUPred.py`:
  - A segment is a maximal run of residues with score ≥ 0.5. Segments shorter than 30 aa are dropped (`--idp_length 30`). Short dips are not merged.
  - A summary row is written **only if the protein has at least one run of ≥ 30 residues**.
  - `IDP_residues` counts **all** residues with score ≥ 0.5, short runs included. `IDP_fraction` = `IDP_residues` / length.
- This explains the segment-versus-summary mismatch. It is a definition difference, not a data error.

## Data checks (task 3)
- **(a) Rows.** Every protein with segments has a summary row, and every summary row has at least 1 segment (0 exceptions each way in the sample). This follows from the code. At genome level, `gene_proteins` has 24,354 prefixes but only 23,371 have any IDP row. That leaves **983 genomes with no IDP output at all**: 719 Ascomycota, 204 Basidiomycota, 29 Mucoromycota, 21 Microsporidia, 8 others. Some have up to 30,632 proteins. For these genomes "no row" means "not run". The likely cause is that genomes were added after the IDP run; I did not check this. For processed genomes, "no row" means "no run of ≥ 30 aa at score ≥ 0.5".
- **Risk to the earlier work.** The earlier `IDR_all0` set a missing row to 0. A genus representative that was never processed would score 0 for every protein. I did not check whether any of the 1,669 representatives were unprocessed in the November data.
- **(b) Segment sums against `IDP_residues`** (248,047 proteins):
  - Equal in 43,344 (17.5%). The segment sum is lower in 204,703 (82.5%) and never higher.
  - Median deficit 16 residues; 90th percentile 55; 99th percentile 108. Median relative deficit 9.3%, 90th percentile 37%.
  - On average, 85.6% of `IDP_residues` lie in segments of ≥ 30 aa.
  - Segments never overlap. `IDP_end − IDP_start + 1 = IDP_length` holds for all 234,521,485 segments, so there is no off-by-one.
  - Summary `length` equals `gene_proteins.length` for all 248,047 proteins.
- **(c) Segment lengths.** Percentiles over all 234.5M segments: 5% = 33, 10% = 36, 25% = 51, median 81, 75% = 144, 90% = 258, 95% = 367, 99% = 679 aa. Maximum 14,832; mean 125. 76.5% are ≥ 50 aa and 39.8% are ≥ 100 aa.
- **(c) Placement** (sample):

| Length bin | Segments | Touch residue 1 | Touch C-terminus | Whole protein | Median length |
|---|---|---|---|---|---|
| < 100 | 6,110 | 78.6% | 76.1% | 57.2% | 65 |
| 100–299 | 69,347 | 45.4% | 46.2% | 11.8% | 72 |
| 300–999 | 254,466 | 31.4% | 26.6% | 1.8% | 83 |
| ≥ 1000 | 66,750 | 20.3% | 15.4% | 0.4% | 96 |

  - Overall, 32.7% of segments start at residue 1 and 28.9% end at the C-terminus.
  - Segments starting at residue 2 or 3 are rare (694 and 425, against 129,615 at residue 1). This sharp edge peak suggests a terminal effect from the predictor or the gene models. It is not tested.
  - Segments per protein (proteins with a row): mean 1.60; median 1, 90th percentile 3, 99th percentile 5.
  - 7.3% of gaps between consecutive segments are under 5 residues, so segment counts depend on the no-merge rule.
- **(d) Floors.** The minimum segment is 30 aa, as set by the code. The minimum `mean_score` is 0.516. The shortest protein with a row is 50 aa in the sample and 49 aa in the full table. `gene_proteins` has almost no proteins under 50 aa (115 genomes have any). In practice the "< 100" bin is 49–99 aa.
- **Row share by length** (sample): 50–99 aa 33.7%; 100–299 aa 48.1%; 300–999 aa 67.6%; ≥ 1000 aa 90.2%. Part of this is mechanical: longer proteins have more chances to hold one 30-aa run.
- **Genome row share.** Lowest is 7.5%. The 12 lowest genomes are 11 Microsporidia and 1 *Xerocomus* (13.7% of 1,374 proteins). The *Xerocomus* value suggests a poor annotation; not checked.

## 1. Is the menu sensible?
- The structure is sensible. Page 2 has a defect. The data notes say the site figures and the "median disorder" exclude proteins with no row. So the medians (0.48, 0.32) describe only proteins that have an IDR of ≥ 30 aa. In Microsporidia that is about 10% of proteins. I did not check the kingdom_domains code. Before publishing, recompute these values counting no-row proteins as 0 within length bins, or relabel them as conditional medians.
- **Add a "Method and provenance" section** to page 1 or page 5. It should state AIUPred 2.1 (default mode), the 0.5 threshold, the 30-aa floor, the row rule, that `IDP_fraction` includes short runs, and that 983 genomes were not processed.
- **Add** abundance against proteome size, at matched length. H5 was killed in the opposite direction, which is a reason to show it.
- **Add** the long-IDR definitions as a stated choice: ≥ 30 (native floor) and ≥ 50 as sensitivity. ≥ 50 is 76.5% of segments.
- **Add** fully or mostly disordered proteins. Compute coverage from segments, not from `IDP_fraction`.
- **Add** amino-acid composition. `aa_freq.parquet` exists; I did not check its grain (per genome or per protein).
- **Add** overlap with Pfam domains. This is needed to separate "disorder between domains" from "domainless proteins".
- **Add** signal peptides and transmembrane regions: `signalp`, `tmhmm`, `deeptmhmm` and `phobius` exist. They matter for N-terminal placement (see section 2).
- **Add** annotation quality: BUSCO and genome row share.
- **Defer** phase separation, prion-like domains and low-complexity scans. They need new tools (for example PLAAC or SEG), and I found no table for them in `tables/`. State this on the limits page.
- **Cut** the separate "Notes and limits" page. Merge it into page 1.
- **Cut** the DeepLoc material on page 3 except the parts that relate to disorder (C5, H1–H3, H6).

## 2. Flaws in the proposed analysis
- **"Do not use residue counts" is now too broad.** The cause of the mismatch is known. Segment-based residue counts (≥ 30 aa) are exact. `IDP_fraction` is a different quantity. Use segments for every organization metric.
- **Missing rows.** Exclude the 983 unprocessed genomes explicitly. Do not count them as 0.
- **Length.** Within-bin comparison is not enough. Terminal share falls from 79% to 20% across bins, and the 300–999 bin spans a factor of 3. Use segment positions relative to length, finer bins, or a null model that moves each segment to random positions in its own protein.
- **N-terminal confounders.**
  - Mitochondrial transit peptides and signal peptides sit at residue 1. Transit peptides may score as disordered; not checked.
  - Wrong start codons and gene-model errors can create terminal segments.
  - The sharp peak at residue 1 needs a control before any biological claim.
- **Gene-model quality and pipeline.** BUSCO-trained and PASA-trained models, and fragmented assemblies, change terminal and spurious ORFs. There is no per-genome covariate in the plan. Add BUSCO completeness, N50, and the training class as strata or covariates. Their availability per genome is not checked.
- **Composition and low complexity.** AIUPred scores low-complexity and repeat-rich sequence as disordered. This is expected from its design but not checked here. H4 (rho 0.19) already shows partial tracking of composition.
- **Segment fragmentation.** With no merging, segment counts per protein are inflated by short dips; 7.3% of gaps are under 5 aa. Pre-register a merge rule (for example gaps of 5 aa or less) and report both versions.
- **Representative genome.** One genome per genus is arbitrary on quality. Choose the representative with the best BUSCO among processed genomes, and fix the choice before running.
- **Phylogenetic non-independence.** Class as a stratum and sign tests over 20 classes remain the unit. The v1 candidate tree is not a reference tree. Use it only as a labelled sensitivity analysis, for example PGLS on genus means. Report agreement; do not use it for verdicts.
- **Multiple testing.** 4 bins × several metrics × 20 classes gives many tests. Pre-specify one primary statistic per hypothesis. Apply Benjamini–Hochberg over the primary statistics only. Label everything else descriptive.
- **Circularity.** "Mostly disordered proteins lack Pfam hits" is partly by construction, because Pfam models rarely match disordered sequence. Do not test it as a hypothesis.

## 4. Recommended pre-registration (organization)
All metrics are computed from segments within processed genomes, in length bins, with class as the stratum.

**Controls**
- **OC1 Integrity.** Segments are ≥ 30 aa, do not overlap, and each segment sum is ≤ `IDP_residues`; no included genome has zero rows. Pass: 100%. Kill: any failure stops the analysis.
- **OC2 Predictor sanity.** TF proteins have more long-IDR residues per 100 aa than PF00153 carriers. Pass: positive in ≥ 90% of classes.
- **OC3 Terminal null.** Compare observed terminal-touch shares with a null that moves each segment to random positions within its own protein. Report the ratio observed/expected per bin.
- **OC4 Gene-model control.** Repeat OC3 on a quality subset, such as BUSCO single-copy genes or proteins with transcript support; availability is not checked. Kill rule for H-O1: if the excess falls by more than half in the subset, attribute it to the gene models.
- **OC5 Targeting-peptide control.** Repeat the N-terminal metric after removing proteins with a SignalP call or with a DeepLoc mitochondrion call.

**Hypotheses**
- **O1 N-terminal excess.** Observed/expected of N-terminal-touching segments is > 1 in the 300–999 bin. Supported if > 1.2 in ≥ 90% of classes and OC4 and OC5 pass. Killed if ≤ 1.0 in ≥ 40% of classes.
- **O2 Microsporidia organization.** At matched length, Microsporidia have fewer long IDRs per protein and shorter median segments. Supported if the median genome contrast is < 0 and the bootstrap interval excludes 0. Killed if the median is ≥ 0.
- **O3 Proteome size.** The share of proteins with an IDR ≥ 50 aa, per bin, against log proteome size, class-demeaned. Supported if rho ≥ 0.20. Killed if |rho| < 0.10. Report two-sided.
- **O4 Composition dependence.** Long-IDR density against genome composition (aa_freq, proline+serine+glutamine share; grain to confirm). Reported as a covariate; rho ≥ 0.30 triggers adjusted versions of O1–O3.

**Outputs by page**
- **Page 1:** method box, coverage table (genomes processed, row share by bin).
- **Page 2:** recomputed genome IDR density per class (no-row = 0), and density against proteome size.
- **Page 3:** existing tables, unchanged.
- **Page 4:** segment-length ECDF per bin; segments per protein per bin; observed/expected terminal plots, with OC4 and OC5 overlays; share of proteins with segment coverage ≥ 0.5 and ≥ 0.9; a per-class table.
- **Page 5:** the limits listed in section 2.

## 5. Decisions for the owner
1. Rerun AIUPred on the 983 unprocessed genomes, or exclude them.
2. Recompute the site figures and the kingdom table with no-row = 0, or relabel them as conditional.
3. Which long-IDR threshold is primary (30 or 50), and whether to merge short gaps.
4. How to choose the genus representative (current flag or best BUSCO).
5. Whether the v1 candidate tree may be used as a labelled sensitivity analysis.
6. Whether to add new predictors (low complexity, prion-like, phase separation) or keep AIUPred only.
7. Whether to store the raw per-residue AIUPred scores (`*.aiupred.txt.gz` in `storeDir`) for later re-thresholding. I did not check whether they are still on disk. (Session note: they exist in `Fungi_BFD_runs/results/function/aiupred/<bucket>/` for 23,704 genomes, checked 2026-12-14.)
8. The scope and acceptance criteria for the later clustering step.
