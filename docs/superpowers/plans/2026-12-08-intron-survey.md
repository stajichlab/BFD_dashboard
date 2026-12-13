# Intron survey Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Measure intron composition, placement, length and introner content across BFD, and decide whether an encoder is justified.

**Architecture:** Tree-free measurements run on all genomes from `gene_introns.parquet`. Sequence is cut for a two-tier sample (Tier A about 468 phylum-balanced genomes, Tier B 1,620 genomes in 336 genera for the paired PASA test). Tree-based work (intronfate, length correlations) waits for a validated tree.

**Tech Stack:** Python 3.12 (`/usr/bin/python3.12`), DuckDB, pyarrow, cd-hit-est (`module load cd-hit/4.8.1`), intronfate (`/rhome/jstajich/cargo_tgt_tol/release/intronfate`), SLURM (4 CPUs, 32 GB fits the account limit).

**Spec:** `docs/superpowers/specs/2026-12-06-intron-survey-design.md` (Decisions 1-11)

## Global Constraints

- Exclude the 105 genomes in `docs/coverage/2026-12-06/exclude_genomes.tsv` from every analysis.
- Annotation classes are reported four ways: PASA, BUSCO with Trinity, BUSCO only, ab-initio-reuse.
- Effect-size margins are fixed in `bin/tier_compare.py` (commit b922fe6) before results: frac_gtag 0.010, frac_3n 0.020, log2_len_med 0.150, introns_per_tx 0.300, gc_mean 1.0.
- Intron length is `end - start + 1`. Coordinates are 1-based closed (gate: 200,000 of 200,000 match on the first 10 genomes).
- Large outputs go to `Fungi_BFD_runs/analysis/intron_survey/<date>/`, not into the repo. Reports and scripts go into the repo.
- No horizontal-transfer claim. Introner output is "candidate introner family".

## Review Focus

- Non-canonical introns: the tables hold only GT-AG (522.4 M) and GC-AG (6.2 M) plus 45 oddities. A test that needs AT-AC introns cannot run. Expect the report to say so.
- Genomes with very few introns (Microsporidia, some yeasts): quantiles and PWMs must not fail on empty or tiny sets.
- Introns shorter than 12 or 30 nt: the 5'/3' matrices and branch-point window must skip them without error.
- Soft-masked or N-containing scaffold sequence: the gate must flag a genome, not crash.
- A tier genome with no scaffold file or no intron rows: the gate row says `no_scaffold_or_rows`.

---

### Task 1: Hygiene list, sample and per-genome summary (DONE)

**Files:** `bin/genome_cleanup_audit.py`, `docs/coverage/2026-12-06/exclude_genomes.tsv`, `bin/phase1_sample.py`, `bin/intron_genome_summary.py`, `docs/intron_survey/2026-12-08/{tier_A,tier_B_paired}.tsv`, `.../summary/*.parquet`

**Interfaces:** Produces `summary/genome_intron_summary.parquet` (24,338 genomes, 528,581,442 introns), `genome_len_hist.parquet`, `genome_splice_pairs.parquet`.

- [x] Exclusion list written (105 unique genomes).
- [x] Tier A (468) and Tier B (1,620 genomes, 336 genera) chosen, seed 1.
- [x] Per-genome summary run (local, 4 threads, 9 GB).
- [ ] Commit `exclude_genomes.tsv`, tier tables and summary parquet (about 1.7 MB) with the report.

### Task 2: Tier A and Tier B comparison (DONE)

**Files:** `bin/tier_compare.py`, `docs/intron_survey/2026-12-08/tier_compare_report.md`

- [x] Margins committed before the first PASA vs non-PASA result.
- [x] Report generated. Findings: all introns are GT-AG or GC-AG; PASA vs BUSCO-trained genomes in the same genus differ by about -0.11 in log2 median length (outside the margin); Mucoromycota differ in four metrics.
- [ ] Add a short interpretation section to the report once Task 3 gives per-intron data.

### Task 3: Sequence cut and coordinate gate (DONE 2026-12-09; see coordinate_gate_report.md)

**Files:** `bin/cut_introns.py`; output `Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/{introns_AB.parquet,gate_AB.tsv}`

**Interfaces:** Produces `introns_AB.parquet` columns `intron_id, genome, transcript_id, seq, splice_5, splice_3, strand, len, intron_number, codon_frame, GC_content` (at most 20,000 introns per genome, chosen by `hash(intron_id)`).

- [ ] Wait for the run to finish (about 4 h for 1,997 genomes at the observed rate).
- [ ] Gate: `awk` over `gate_AB.tsv`: every genome `status=ok` (both-match fraction >= 0.99). List genomes with `check` or `no_scaffold_or_rows` in the report.
- [ ] If a genome fails, record the reason (masked scaffolds, version mismatch) and exclude it from sequence-based tasks only.

### Task 4: Signal matrices (script written, untested)

**Files:** `bin/intron_signal_matrices.py`; output `signal_AB_{pwm,bp,bp_dist}.parquet`

**Interfaces:** Consumes `introns_AB.parquet`. Produces per-genome 5'ss (12 positions) and 3'ss (30 positions) base counts and the best TACTAAC-like 7-mer (at most 2 mismatches) in the window [-60,-8] with its distance.

- [ ] Run on a 3-genome subset first; assert PWM rows for positions 0-1 of the 5'ss are almost all G then T.
- [ ] Run on all of `introns_AB.parquet`. Aggregate per phylum in the report: 5'ss and 3'ss logos as tables, branch-point candidate 7-mer top 10 and distance histogram.
- [ ] State in the report that the branch-point result is a candidate and that the motif is the S. cerevisiae consensus.

### Task 5: Introner clustering (script written, untested)

**Files:** `bin/introner_cluster.py`; output `introner_AB_{clusters,summary}.tsv`

**Interfaces:** Consumes `introns_AB.parquet`. A candidate family has at least 5 introns from at least 3 transcripts at 85% identity.

- [ ] Run on 3 genomes first (cd-hit-est on PATH). Assert the summary row exists for each genome.
- [ ] Run on Tier A. Report genomes ranked by `frac_in_families`.
- [ ] Add the gene-homology filter (exclude clusters whose host proteins cluster together) before any claim beyond "candidate".

### Task 6: Per-intron validation set (not started)

- [ ] Choose the junction source: PASA/Trinity alignments in `genome_annotation/<out>/training/` or intronfate `junctions`. Test on 5 PASA genomes first.
- [ ] Output a table `intron_id, supported` for Tier B genomes. Rerun Task 2 metrics on supported introns only.

### Task 7: intronfate on Tier A with v0 (blocked: ortholog alignments needed)

- [ ] Build BUSCO single-copy ortholog alignments for Tier A tips that are in v0, cutting Microsporidia, Rozellomycota and Aphelidiomycota (decision after the v0 check).
- [ ] Run `intronfate project` on 100 genomes and record time and memory before the full Tier A (open item: scaling of `matrix` and `analyze`).
- [ ] Gain/loss scoring with v0 as the tree. Rerun later on the chosen reference tree.

### Task 8: Length correlations with phylogenetic control (blocked on tree)

- [ ] PGLS or independent contrasts on genus-level medians against genome size, GC, intron density, using v0 (or the odb12 tree). Report effect sizes against pre-set margins.

### Task 9: Phase 2 gate (not started)

- [ ] Write the gate margin into the spec and commit before running a classifier (Decision 6).
- [ ] Negative control: non-intron genomic sequence of matched length against the reverse-complement and dinucleotide-shuffle nulls. Hold out by family and by gene.
- [ ] Gate = held-out AUROC margin above the negative control; Tier B agreement by genus-level bootstrap interval inside +/-0.03.
