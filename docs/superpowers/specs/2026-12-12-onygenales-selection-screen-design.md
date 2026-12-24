# Onygenales positive-selection screen, phase 1 (site-model screen)

Status: BUILT. Date: 2026-12-12. Phases 1-3 were run from this document; the running log, including every departure from the design, is `docs/analyses/onygenales_selection/README.md`. Departures worth knowing before reading this design: the Eurotiales and Chaetothyriales outgroups were dropped from the codeml taxon set (dS saturation and a species-tree placement problem; README steps 5-6), the "non-goals" of phase 2 (branch-site tests) were run after all, and a third phase on secreted multi-copy orthogroups was added.

## Intent
The Drk1 analysis (docs/analyses/hhk_drk1) asked whether dimorphic Onygenales carry a protein-level change. One gene cannot be interpreted without a genome-wide reference. This screen gives that reference and finds genes under positive selection in the Onygenales in general.

## Goals
1. A table of single-copy orthologs across the Onygenales with a per-gene test for pervasive positive selection (site models) and a per-gene whole-tree omega.
2. A genome-wide distribution of omega, so a single-gene result (for example Drk1 omega 0.033, Ajellomycetaceae 1.5 times higher) has a reference.
3. Functional enrichment of the hits (Pfam, GO if available).
4. A tested filter set that removes gene-model and alignment artefacts (see lesson below).

## Non-goals (phase 2, later)
Branch-site tests on the dimorphic stems, HyPhy aBSREL/BUSTED, tests on clade-restricted genes, dimorphic-vs-non-dimorphic contrasts. Phase 1 must produce the clean alignments and tree that phase 2 reuses.

## Anti-goals
- No claim of positive selection from one terminal branch or one protein segment. Lesson from Drk1 C-8d: the Coccidioides full-length branch-site test gave p = 4.6e-8 (omega 999). The signal was a divergent, gapped segment in one protein, probably a gene-model error.
- No result is reported without the filter counts (genes in, genes out at each step).

## Constraints
- BFD has 496 Onygenales genomes, 32 genera. Most are Arthrodermataceae (260), Onygenaceae (124), Ajellomycetaceae (78). Genomes within a genus are near-redundant.
- Per-genome files: `Fungi_BFD_runs/genome_annotation/<out>/predict_results/<out>.{proteins,cds-transcripts}.fa.gz` (`<out>` from `sample_tag()` in `bin/hhk/04_dense_select.py`). CDS is soft-masked; uppercase it.
- Heavy jobs go to sbatch, not the login node. codeml writes to /bigdata, not node-local scratch only (a job lost its results to a timeout once). Site models on small alignments are fast, so split into chunks of about 1-1.5 h each.
- Tools on the cluster: mafft/7.505, iqtree (several versions), trimal, clipkit, paml/4.10.10, busco (several). No `hyphy` or `pal2nal` module found; the Drk1 codon alignment code in `bin/hhk/22_dnds_prep.py` already does a protein-guided codon alignment and can be reused.
- An OrthoFinder run on 64 broad genomes exists (`Fungi_BFD_runs/analysis/orthology/core64`) but contains few Onygenales. It is not the ortholog source for this screen.

## Approaches considered
A. Single-copy orthologs from a new OrthoFinder run on about 50 chosen genomes. Pros: standard, gives orthogroups for later phases and for gene-family work. Cons: about 1.3 h with 64 CPUs for 64 genomes (core64 took 4,687 s); acceptable.
B. BUSCO single-copy genes (`ascomycota_odb` or `onygenales`). Pros: fast, pre-computed per genome. Cons: only about 1,000-4,000 conserved genes, biased to slowly evolving housekeeping genes, which are the least likely to show positive selection. This biases the screen.
C. Reciprocal best hits to one reference proteome. Pros: simple. Cons: misses paralogy problems; not recommended.

Recommended: A. B can serve as a sanity check on the tree and a conserved-gene baseline.

## Design
1. Taxon set (about 45-60 genomes): one or two highest-quality genomes per Onygenales genus (32 genera), a second from each large family at different depth, and 8-10 Eurotiales plus 2-3 Chaetothyriales/other Eurotiomycetes as outgroups. Rule is deterministic: highest BUSCO complete, then lowest scaffold count, ties by LOCUSTAG. Exclude FC3CA7AA (kept out of the HHK analysis; taxonomy pending) and anything in `docs/coverage/*/exclude_genomes.tsv`. Output a table with the reason for each pick.
2. Orthology: OrthoFinder (container in `projects/containers/orthofinder_container`), protein input, default MSA tree method. Take orthogroups that are single-copy in at least 80% of taxa and present in at least 70% of Onygenales genera. Allow a small number of paralogs only if resolved by the gene tree (phase 2 only).
3. Species tree: IQ-TREE on concatenated single-copy proteins. Use it as the fixed tree in codeml (pruned per gene).
4. Per gene: protein MAFFT alignment, back-translate to codons from the CDS (reuse `22_dnds_prep.py` logic), then filters:
   - drop sequences whose CDS does not translate to the protein, or has internal stops;
   - mask columns with more than 50% gaps;
   - mask sequence-specific segments: sliding window of 15 codons where one sequence has fewer than 50% identity to the column consensus, or has a gap run not shared by any other sequence (the Drk1 Coccidioides case);
   - drop genes with fewer than 20 taxa or fewer than 150 codons after masking.
5. Tests per gene (codeml, fixed tree): M0 (whole-tree omega), M1a vs M2a and M7 vs M8 (pervasive positive selection), LRT with chi-square (2 df); BEB sites from M8. Apply Benjamini-Hochberg FDR across genes, separately for each test.
6. Calibration: the null control is the same pipeline on a set of simulated or shuffled-codon alignments (codon-shuffled within column blocks) and on a random subset of genes with a reduced taxon set. Report how many genes pass FDR in the controls.
7. Outputs: `docs/analyses/onygenales_selection/` with README (running log), per-gene table (`site_model_results.tsv.gz`), filter-count table, omega distribution figure, enrichment table, and the location of Drk1 in the distribution. Sub-steps documented as Drk1 was.

## Success looks like
- A gene list with FDR-controlled site-model hits and the filter counts.
- Drk1's omega placed in the genome-wide distribution.
- A named list of the artefact filters and what they removed, tested on the Coccidioides Drk1 case (the filter must remove or flag it).

## Decisions left to the builder (my calls, open to change)
- Exact taxon count (45-60) and Eurotiales outgroup choice.
- OrthoFinder settings and the single-copy fraction thresholds.
- Chunk size for codeml jobs.

## Open data limits
- No RNA-seq for the dimorphic genera in BFD, so expression cannot be used to support function.
- Orthology from proteins predicted by the same pipeline across genomes of different quality. Gene-model errors will exist; filters reduce but do not remove them.
- Site models detect pervasive selection averaged over all branches. They do not test the dimorphic lineages. That is phase 2.
