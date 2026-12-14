# BFD reference tree Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a versioned, reusable BFD species tree (odb12) on the genus representatives, compare it with the odb10 tree (v0), and release it as a resource.

**Architecture:** nf_phyling (commit 52b694f356, phyling v2.4.1.2) aligns fungi_odb12 (release 12.0, 1,122 markers) on 1,805 proteomes. The best 80 markers are concatenated and FastTree LG builds the tree. A species tier (later) grafts within-genus trees.

**Tech Stack:** nf_phyling, Nextflow 26.04.3, Singularity, FastTree, Python 3.12 with Biopython and DuckDB, SLURM.

**Spec:** `docs/superpowers/specs/2026-12-07-bfd-reference-tree-design.md`

## Global Constraints

- Marker set: fungi_odb12 release 12.0 (`~/.phyling/fungi_odb12`, copied to `atlas_data/phylo_odb12/phyling_db/`).
- No BUSCO floor. Flag tips with BUSCO below 30% (`low_busco`). Choose the occupancy cut-off from the distribution before inspecting the tree, and write it into the spec first.
- Tip labels are LOCUSTAGs. Exclude the 105 genomes in `docs/coverage/2026-12-06/exclude_genomes.tsv`.
- Root: Rozellomycota + Aphelidiomycota, tested on the unrooted tree; 3 to 5 non-fungal outgroups. State the root in the release.
- Release: `Fungi_BFD_runs/resources/bfd_tree/<version>/`, never edited after release, `CURRENT` pointer file, GitHub release asset with a dated tag and sha256 in the manifest.
- Job size: SLURM account limit blocked 8 CPUs; per-job requests of 4 CPUs and 32 GB ran. The alignment step needs 32 CPUs on `epyc`; expect queue wait.

## Review Focus

- Tips with almost no markers (Microsporidia): the occupancy table must list them, and the tree must be checked for long-branch attraction before they are kept.
- A tip name that differs between pep_fa, tips.tsv and species: a mismatch drops a tip silently (v0 lost 11 tips this way or another way; cause unknown). Count tips at every step.
- Outgroup proteomes with few fungal markers: the root test must report marker recovery per outgroup.
- Rooting: a tree written unrooted by FastTree; the resource must say whether the file is rooted.
- Two copies of one genome (PASA second tip and genus representative from the same species): report them as separate tips with a `role` column.

---

### Task 1: v0 check (DONE)

**Files:** `bin/tree_taxonomy_check.py`, `docs/phylo/v0_check/{summary.txt,taxonomy_check.tsv}`

- [x] 9 of 12 phyla monophyletic; all 30 classes have recall >= 0.95; median support 1.000; Rozellomycota and Aphelidiomycota sit inside a 32-tip clade with 29 Microsporidia. The user accepted this reading.

### Task 2: Tip list and staging (DONE)

**Files:** `bin/build_odb12_tip_list.py`, `workflows/phylo/stage_odb12_inputs.sh`, `atlas_data/phylo_odb12/{tips.tsv,tips_summary.txt,pep_fa/,phyling_db/}`

**Interfaces:** Produces `tips.tsv` columns `LOCUSTAG, role, GENUS, PHYLUM, CLASS, busco_complete, low_busco, training_class, pep_path, note`; 1,805 rows.

- [x] 1,649 genus representatives, 5 replacements, 150 PASA second tips, 1 Antarctolithica MAG. All 1,805 proteomes staged.

### Task 3: Outgroups (WAITING FOR USER APPROVAL)

- [ ] User approves the download list (proposal: Dictyostelium discoideum, Capsaspora owczarzaki, Monosiga brevicollis, Salpingoeca rosetta, Nematostella vectensis).
- [ ] Download UniProt reference proteomes to `atlas_data/phylo_odb12/outgroups/` and stage into `pep_fa/` with a LOCUSTAG-style name. Add rows to `tips.tsv` with `role=outgroup`.
- [ ] Test marker recovery: `hmmsearch` of 10 fungi_odb12 markers against each outgroup; record the count. Drop an outgroup with fewer than half recovered.
- [ ] Check whether nf_phyling can extend an existing alignment; if not, outgroups must be in before Task 4.

### Task 4: Alignment and tree (HELD)

**Files:** `atlas_data/phylo_odb12/{run_phyling_odb12.sh,odb12_phyling.config}`

- [ ] Submit `sbatch atlas_data/phylo_odb12/run_phyling_odb12.sh` after Task 3.
- [ ] Verify: tip count in the alignment equals the number of rows in `tips.tsv`. List missing tips.
- [ ] If nextflow marks the align task failed as in v0, finish by hand with a copy of `atlas_data/phylo/finish_atlas_tree.sh` (MS=fungi_odb12, TOPN=80, FT_MODEL=-lg, FT_BOOT=1000).

### Task 5: Occupancy cut-off and comparison with v0

- [ ] Compute markers present per tip in the 80 concatenated markers; write the distribution and the chosen cut-off to the spec before inspecting the tree.
- [ ] Run `bin/tree_taxonomy_check.py` on the odb12 tree. Add a Robinson-Foulds comparison with v0 on shared tips and a list of nodes that disagree.
- [ ] 20% vs 30% occupancy comparison: report clade agreement with taxonomy and support of the added tips.
- [ ] Root test on the unrooted tree with the outgroups; report marker recovery per outgroup.

### Task 6: Release

- [ ] Create `Fungi_BFD_runs/resources/bfd_tree/v0/` (copy of the odb10 tree, tip table, manifest) and `v1/` (odb12 reference), each with `manifest.json` (tool versions, marker set, markers used, tip count, `species.parquet` sha256, file sha256).
- [ ] Write `CURRENT`, a method and QC page, and the comparison report. Announce the version.
- [ ] GitHub release asset only after the user approves.

### Task 7: Species tier (later)

- [ ] Check whether nf_phyling can add genomes to an existing alignment.
- [ ] One job per genus or order with a sister-genus outgroup; graft onto genus tips. Include all 8 Antarctolithica MAGs. Target 1 to 1.5 hours per job.


## Status update (2026-12-08, evening)
- Outgroups approved by the user and downloaded: five UniProt reference proteomes (Dictyostelium discoideum UP000002195, Capsaspora owczarzaki UP000008743, Monosiga brevicollis UP000001357, Salpingoeca rosetta UP000007799, Nematostella vectensis UP000001593). Protein counts match UniProt (12,726; 9,794; 9,150; 11,694; 24,435). Marker recovery is untested.
- Staged as `pep_fa/OG_*.fa`; 1,810 files (1,805 fungal tips + 5 outgroups). Listed in `tips.tsv` with role `outgroup`.
- nf_phyling driver submitted as SLURM job 32848418 (pending, reason Priority at last check). Run time is an estimate only.
- Still to do after the build: choose the occupancy cut-off from the distribution before inspecting the tree, RF comparison with v0, 20% vs 30% BUSCO test, root test, release folder.
