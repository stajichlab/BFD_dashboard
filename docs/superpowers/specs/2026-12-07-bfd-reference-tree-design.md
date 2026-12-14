# BFD reference tree: design (draft, not approved)

Status: revised draft 2026-12-07 (after a Q&A session and a second Fable review). Nothing is built. The user chose the approach in section "Decisions"; the rest is the assistant's proposal and is marked as such. The user has not yet approved this revised draft.

## Intent

Build one best, reusable phylogeny for the BFD dataset. Other tools will use it (comparative analyses such as ancestral reconstruction, gain and loss, PGLS, intron-fate scoring, genus-level sampling, taxonomy checks). When it is finished, it will be described as a BFD resource. So the tree must be versioned, documented, and easy to consume without knowing how it was made.

## Decisions (user, 2026-12-07)

- Keep the existing odb10 genus-representative tree as **version 0**.
- Use **fungi_odb12 release 12.0** (`~/.phyling/fungi_odb12`, 1,122 markers) for the odb12 tree, for consistency with BFD's `busco_genome` (user, 2026-12-07).
- **Root** on Rozellomycota + Aphelidiomycota (user, 2026-12-07: "okay as root"). Rooting on the Sanchytriomycota is not possible (no usable genomes). Non-fungal outgroups are optional, for a cross-check only. State the root and its basis in the resource page.
- Build an **odb12 tree on the same 1,654 genera** and compare it with version 0.
- Use `nf_phyling` for runs. Avoid one giant analysis: sample genera first, then species within genera, constrained by the genus tree.
- Treat the result as a resource that other tools can use, and describe it when done.

### Decisions from the Q&A and the second review (user, 2026-12-07)

- **Parallel with the intron work.** The intron work does not wait for the odb12 tree. v0 is used for the first intronfate run if it passes the check below. Rerun on the chosen reference version later.
- **No BUSCO floor for tips.** All 30 Microsporidia tips in v0 have busco_complete below 30% (4.8 to about 13%), and low odb12 BUSCO in reduced lineages reflects the marker set, not assembly quality. A floor would remove them. Instead: put all 1,654 tips (plus additions) in the odb12 alignment, measure marker occupancy per tip (of the 80 concatenated markers), and choose the occupancy cut-off from the distribution before inspecting the tree. Write the cut-off into this spec first. Dropped tips are listed in the report. Flag every tip below 30% BUSCO (`low_busco`). Test Microsporidia for long-branch attraction before keeping them. The 20% against 30% question becomes a comparison of occupancy cut-offs.
- **Same 1,654 genus representatives (2026-11-08)** for the odb12 build, so v0 and odb12 are comparable. Exception: FF2B341B (Malassezia) is a suppressed genome and a v0 tip. Remove it and name its replacement. Report the 35 tips that are no longer genus representatives.
- **PASA second tip.** For genera that have a PASA-trained genome, add it as a second tip in the odb12 build (only 209 of the 1,654 v0 tips are PASA-trained, because representatives are chosen by BUSCO).
- **Antarctolithica.** Add by hand. The 8 Antarctolithica obscura MAGs have `GENUS` and `CLASS` empty in `species`, so they are not tips. Add the best-BUSCO MAG as a tip in the odb12 build (BUSCO values not yet checked), and all 8 in the species tier.
- **Outgroups.** Add 3 to 5 non-fungal outgroups to the odb12 build (candidates to be proposed; no download without the user's approval). Test the Rozellomycota/Aphelidiomycota split on the unrooted tree. A published placement of Rozellomycota with Microsporidia, apart from the aphelids, is possible (Fable, from memory, unchecked); check before relying on the root. PhyloBayes (the faster version) is a later refinement.
- **Exclusion list** of 105 unique genomes (100 suppressed LOCUSTAGs and 5 stale; none of the stale are v0 tips; written to `docs/coverage/2026-12-06/exclude_genomes.tsv`) is applied to all tree inputs.
- **Release location:** `Fungi_BFD_runs/resources/bfd_tree/<version>/` (v0, v1, ...), never edited after release. A `CURRENT` pointer file names the recommended version. A GitHub release asset, modelled on `workflows/release_site_assets.sh` with a dated tag and sha256 in the manifest, holds the web copy. Working files stay in `atlas_data/phylo/`. Maintainer: the user.
- **v0 check (all four must hold for the first intronfate run on v0):**
  1. Each phylum with 5 or more tips is monophyletic, or is broken only by named exceptions listed before the tree is viewed.
  2. For each class with 5 or more genera, at least 95% of its genera fall in its largest clade ("largest clade" = the smallest clade holding the most genera of the class; list the genera outside it). The 95% is a starting value.
  3. A backbone support summary is written (FastTree support is a report, not a numeric gate).
  4. The Rozellomycota and Aphelidiomycota tips are on the root side, tested on the unrooted tree.
  If v0 fails, intronfate waits for the odb12 tree. A failing lineage is cut from the first run only under a rule written beforehand: it failed check 1 or 2 and it is not needed for the Phase 1 sample. NCBI taxonomy is uncertain in several early-diverging groups, so a disagreement is a flag, not proof of a tree error. The check does not test branch lengths or within-class topology.

## What exists (checked 2026-12-07)

- Version 0 inputs and outputs: `atlas_data/phylo/`. Alignment of 759 `fungi_odb10` markers across 1,654 genus representatives (nf_phyling commit 52b694f356, phyling v2.4.1.2 container). Concatenation from the 80 best-filtered markers (partition file has 80 lines; the finish script sets `TOPN=80`). FastTree with LG, 1,000 support replicates (per the finish script). Trees: `results/protein/buildtree/fungi_odb10/fasttree/*.support.treefile` and `*.nosupport.treefile`. Finished 2026-11-12 by `finish_atlas_tree.sh` (job 32032053, 5 h 24 min). The first nextflow run marked the alignment task failed, so the steps after it were run by hand.
- Tips: one genome per genus, file names are LOCUSTAGs (`pep_fa/`, `genus_representatives.tsv` with LOCUSTAG, GENUS, CLASS, busco_complete, pep_path).
- Quality of version 0 has not been checked: no comparison with NCBI taxonomy, no rooting check, no support summary.
- Other trees: Kickxellomycota backbone and Coemansia trees with `fungi_odb12` (first pass, FastTree and ASTRAL; `workflows/phylo/README.md`). Their tip labels are LOCUSTAGs, and the atlas tree must be reconciled with them.
- Marker databases (checked 2026-12-07; the user pointed to both):
  - `~/.phyling/fungi_odb12`: OrthoDB 12.0, 1,122 BUSCOs, 144 species, created 2025-07-01 (phyling's own download, already present).
  - `/srv/projects/db/BUSCO/v12.2/lineages/fungi_odb12.2/`: OrthoDB 12.2, 1,019 BUSCOs, 136 species, created 2026-05-13.
  - These are different marker sets. `busco_genome.parquet` records `lineage = fungi_odb12` with `n_markers = 1122` for all 24,506 genomes, so the BFD BUSCO scores match the 12.0 set (`~/.phyling/fungi_odb12`).
  - The atlas folder's `phyling_db` holds `fungi_odb10` only (758 HMM files; the alignment log counted 759 markers, not reconciled). Version 0 used that copy.
  - Neither odb12 set has been run through `nf_phyling` here.
- Genome set hygiene (from `docs/coverage/2026-12-06/`): exclude suppressed genomes (103 still rows in `species`) and the 5 genomes with stale assembly versions from any tree.

## Build status (2026-12-08)

- v0 check run (`bin/tree_taxonomy_check.py`, `docs/phylo/v0_check/`). The user accepted the reading: named exceptions for checks 1 and 2, check 4 replaced by the outgroup test on the odb12 tree, first intronfate run cuts Microsporidia, Rozellomycota and Aphelidiomycota. The v0 tree has 1,643 tips: 11 of the 1,654 are absent from all 82 filtered marker alignments (lost before the filter step, cause unknown).
- odb12 tip list written: `atlas_data/phylo_odb12/tips.tsv` (`bin/build_odb12_tip_list.py`). 1,805 tips: 1,649 genus representatives from v0; 5 replacements (4 v0 tips are not in the current `species` table: F63008C7, F7442460, F78B8B43, FE5F3365; one is suppressed: FF2B341B); 150 PASA second tips; 1 Antarctolithica MAG (FF1FC3B3, BUSCO 93.2%). 35 tips have BUSCO below 30% and are flagged `low_busco`. All 1,805 proteomes are staged in `atlas_data/phylo_odb12/pep_fa/` and the marker set is copied to `phyling_db/fungi_odb12`.
- Run files ready, not submitted: `run_phyling_odb12.sh` and `odb12_phyling.config`. v0 PHYLING_ALIGN took 4 h 34 min on 32 CPUs with 91 GB peak memory (job 31908924). Scaling by markers times taxa to odb12 gives about 1.8 times that (roughly 8 h and 165 GB). This is an estimate, not a measurement.
- **Waiting for the user:** approval of the outgroup downloads. Proposal: Dictyostelium discoideum (Amoebozoa), Capsaspora owczarzaki, Monosiga brevicollis and Salpingoeca rosetta (holozoans), and one animal (Nematostella vectensis). Source: UniProt reference proteomes (accessions to be looked up at download time). Marker recovery of fungi_odb12 in these species is untested. Adding taxa after the alignment would need a rerun unless `nf_phyling` can extend an alignment; this has not been checked, which is why the run is held.

## Resource requirements (proposal)

Other tools will not read our logs. The release must contain:

1. **Tree files**: Newick for each version, with and without support values. One canonical file per version, plus a rooted version if a root is chosen (state the root and the reason).
2. **Tip labels**: LOCUSTAG, as in `species.parquet`. A tip-map table gives ASMID, SPECIES, STRAIN, GENUS, CLASS, PHYLUM, `busco_complete`, and whether the tip is a genus representative.
3. **Manifest** (JSON, same style as `Fungi_BFD_runs/tables/_manifest/*.json`): version, built date, tool versions, marker set and marker count, the markers used in the final concatenation, number of tips, input proteome set date, `species.parquet` sha256 at build time, file sha256 values.
4. **Method and QC page**: how the tree was made, how it was checked (see QC), known weak spots, and the intended uses and limits.
5. **Comparison report**: odb10 against odb12 for the same tips.
6. **Versioning rule**: v0 (odb10, genus representatives, as built), v1 (reference choice after comparison), later versions for species tiers or new genomes. Old versions stay available. A tool pins a version.
7. **Location**: a fixed folder on `/bigdata` for the data, and a release step modelled on `workflows/release_site_assets.sh` for the web copy. Final location is an open question.

## Plan (proposal, each step has a check)

1. **Check v0 (days).** Compare with NCBI taxonomy: monophyly of phyla, classes and orders, and a list of genera that fall outside their taxonomy. Summarize support. Check the root. Check marker occupancy per tip. Gate: a short list of problems, or none.
2. **odb12 tree on the same 1,654 genera.** Use the odb12 set chosen above (no download needed). Run `nf_phyling` with the same genera and the same filtering rule (best 80 markers, FastTree LG). Use the same workflow commit and container where possible. Record the cost: v0 needed 5 h 24 min for the finish step alone, and its alignment task had a 30 h limit on 32 CPUs. Real alignment time for 1,654 taxa is not read yet.
3. **Compare v0 and odb12.** Robinson-Foulds distance, clade-by-clade agreement with taxonomy, and a list of nodes that disagree. odb10 and odb12 use different profiles, so do not concatenate them. Gate: an agreed reference version (v1), chosen from the comparison.
4. **Optional refinement.** Use the v0 tree as the start tree for the odb12 search (IQ-TREE `-t`, FastTree `-intree`; not tested here). Use a constraint only for deep nodes that both trees support and that agree with taxonomy.
5. **Species tier (later version).** One `nf_phyling` job per genus or order, with a sister-genus outgroup from the backbone. Graft each subtree onto its genus tip. Keep each job near 1 to 1.5 hours. Very large genera (for example 107 Coemansia strains) are their own tier. If grafting is too coarse, run one constrained concatenated tree with the grafted tree as the constraint. First check whether `nf_phyling` can add genomes to an existing alignment without redoing it.
6. **Release and describe.** Write the resource page and the manifest. Announce the version.

## Non-goals

- No divergence-time dating in this project.
- No re-annotation.
- No claim that the tree equals the true species tree. State support and disagreement.

## Anti-goals

- A tree that only one tool can read (labels that do not match `species.parquet`).
- A reference tree whose provenance is not recorded.
- One huge run that cannot be resumed or checked in parts.

## Open questions

- ~~Which odb12 set~~ Decided: 12.0. Copy or link it into the resource's own `phyling_db/` and store its `dataset.cfg` in the manifest. Comparison with 12.2 (2026-12-07): the two share no marker IDs (OG numbering is new). They share 55,302 gene IDs and 81 species (of 144 and 136). 722 of 1,122 12.0 markers share genes with a 12.2 marker (715 of them with at least half their genes in one 12.2 marker); 400 share none. The 400 look like the others (mean 136.7 species and 1.0 gene per species, against 138.5 and 1.0) and average 77.6 genes from species present in both sets, so the species change does not explain them. Why 12.2 dropped or rebuilt them is not known; the release notes were not read. Table: `docs/phylo/marker_map_odb12.0_to_12.2.tsv`.
- Genus-representative rule (checked 2026-12-07 in `bin/atlas/build_labels.py` and `sql/bfd_extra_views.sql`): per species, the annotated genome with the highest `busco_complete`, then highest N50, then LOCUSTAG; the genus representative is the best species representative of the genus by the same order. There is no ANI step. ANI is used elsewhere: Fungi_BFD `nextflow/bin/pick_representative_strain.py` picks a per-species representative for ab initio parameter reuse (ANI clusters at 99%, then BUSCO_GENOME, then N50, preferring genomes that pass pre-flight). That is a different purpose and a per-species rule. The 1,654 tips are all genus representatives in the 2026-11-08 atlas labels (1,669 of them; 15 were not used, reason not checked). Against the 2026-12-03 labels (1,696 genus representatives), 1,619 tips are still representatives, 35 are not, and 77 genera have a new representative. Tip BUSCO ranges from 4.8% to about 99%, median 98.65%, and 148 tips are below 80%. Decide whether to keep the 11-08 set as v0, and what cut-off to use for the odb12 build.
- Root (checked 2026-12-07): BFD (`species.parquet`) holds no non-fungal outgroups. A search for Dictyostelium, Capsaspora, choanoflagellates, animals and similar found none (the only hits were substring matches such as Amoeboaphelidium). The 1,654 tips are all fungi. Sanchytriomycota has 2 genomes (Amoeboradix gromovi F8E7AE41, BUSCO 11.7%; Sanchytrium tribonematis FE0149E9, BUSCO 14.2%); both were skipped by predict as too small or fragmented (`preflight_small_fragmented`), have no gene models, and are not tips, so they cannot root the tree as things stand. Early-diverging tips that are in the tree: Aphelidiomycota 2, Rozellomycota 1, Microsporidia 30. Their own models have BUSCO from about 58% to 70% for the Aphelidiomycota and Rozella tips. Options: (a) add a few public non-fungal proteomes as outgroups (for example Dictyostelium discoideum and one or two holozoans; marker recovery of fungi_odb12 in them is untested) and mark them `role=outgroup` in the tip table; (b) root on Aphelidiomycota/Rozellomycota/Microsporidia tips, which depends on a contested deep topology (my understanding, not checked against the literature); (c) midpoint root, flagged as provisional. The root must be stated in the resource page.
- ~~BUSCO cut-off for tips~~ Decided: no BUSCO floor; occupancy cut-off chosen from the distribution first (see Decisions).
- ~~Release location~~ Decided (see Decisions).
- Which 3 to 5 non-fungal outgroups, and whether fungi_odb12 12.0 markers are recovered in them.
- Can `nf_phyling` add genomes to an existing marker alignment?
- Should the Kickxellomycota odb12 trees be reconciled into this resource or kept separate?

## Decision: occupancy cut-off for the odb12 tree (2026-12-09, written before the tree topology was inspected)

Data: `docs/phylo/odb12/tip_occupancy.tsv` (non-gap fraction of the 80-marker concatenation, 1,796 tips). Median 0.868; 25th percentile 0.777; maximum 0.915. Tips below 0.05: 27; below 0.1: 42; below 0.2: 84; below 0.3: 99; below 0.4: 111; below 0.5: 130.

The distribution has no clean gap. The data do not give a natural cut-off. The rule below is a judgment, not a result of the data.

Rule: no tip is removed (consistent with "no BUSCO floor"). Every tip with occupancy below 0.5 (130 tips) is flagged `low_occupancy` in the tip map and the release manifest. Placement of flagged tips is not reliable. Clade-level comparisons (RF distance, taxonomy checks) are reported for all tips and again without the flagged tips.
Cause of most low tips: phyling drops markers for genomes with duplicated genes (see `docs/phylo/odb12/missing_tips_report.md`). Replacement of representatives is deferred to the next version.
