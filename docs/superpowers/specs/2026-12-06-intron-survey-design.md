# Intron survey across BFD: phased strategy (draft, not approved)

Status: revised draft 2026-12-07. It records the user's decisions from a Q&A session and from a second independent review (Fable). Nothing is built. The user has not yet approved this revised draft. Items marked "proposal" are the assistant's calls. Items in "Decisions" are the user's.

## Decisions (user, 2026-12-07)

1. **Parallel start.** The tree work and the intron work run at the same time. The tree-free Phase 1 parts start now (length distributions, 3n fraction, splice-site and branch-point matrices, k-mer baseline, introner clustering). intronfate and the length correlations wait for a validated tree: the odb10 genus tree (v0) if it passes its check, otherwise the odb12 tree. See `2026-12-07-bfd-reference-tree-design.md`.
2. **Evidence-backed subset = PASA-trained genomes** (about 6,430; the independent count is 6,427). Report four annotation classes, not two: PASA; BUSCO-trained with a non-empty Trinity assembly (1,880); BUSCO-trained without one; ab-initio-reuse (record the parameter donor). Every result is reported for the PASA class and for the others.
3. **Per-intron validation.** PASA training is not proof of support. The validation set is defined per intron: introns with splice-junction support (intronfate `junctions`, or the Trinity/PASA alignments). Genome-level class is a covariate, not the truth set.
4. **Two-tier Phase 1 sample.** Tier A: about 500 phylum-balanced genomes, ab initio included. Tier B: PASA-trained genomes, for validation. Phyla with no PASA genomes (Zoopagomycota, Basidiobolomycota, Entomophthoromycota, Aphelidiomycota, Rozellomycota, Sanchytriomycota) stay in, labelled "ab initio only, unvalidated". Tier A is drawn from the filtered tree tips, so intronfate and the phylogenetic methods can use it.
5. **Paired design for PASA against non-PASA.** PASA status is confounded with taxon: 71% of PASA genomes are in 19 genera, and Saccharomyces alone has 1,366 (Fable's count; verify). Compare PASA and non-PASA genomes within the same genus or species. Report Tier B per phylum only where n supports it.
6. **Phase 2 gate.** Cross-validated AUROC of a k-mer classifier on signal-masked intron interiors. Nulls are real-sequence: the reverse complement of the same introns, and a dinucleotide-preserving shuffle as a second null. Run a negative control first (non-intron genomic sequence against the same nulls). The gate is a margin above the negative control, not a fixed 0.60. The margin and the covariate matching (GC, length, taxon matched in the null, not regressed) are written into this spec and committed before any classifier runs. Agreement between Tier B and the full set is a genus-level bootstrap interval of the AUROC difference lying inside +/-0.03.
7. **Hold-outs.** Hold out by family (or tree clade where family is missing), and by gene, so the same BUSCO gene never appears in train and test.
8. **Report introns in BUSCO genes and in other genes separately** within BUSCO-trained and ab initio classes, to show any training-set effect.
9. **Excluded genomes.** One list of 105 unique genomes (the audit lists 108 rows: 103 suppressed rows, of which 100 are distinct LOCUSTAGs because some share one, plus 5 stale assembly) at `docs/coverage/2026-12-06/exclude_genomes.tsv` (to be written). Every new script filters on it. The permanent fix is at the next DB rebuild. Not a DB edit now.
10. **Antarctolithica must be in the sampling.** The 8 Antarctolithica obscura MAGs have `GENUS` and `CLASS` empty in `species`, so genus-based sampling drops them. Add them by hand.
11. **Effect-size thresholds** are fixed before analysis, as in Phase 1.

## Intent

The user wants a paper on the BFD genome survey. The point of the paper: a very large dataset (24,608 fungal genomes) can reveal subtle patterns that small datasets cannot. Introns are the subject. Central question: are introns constrained, and if so by what (secondary structure, splicing and recognition, or evolution of length, composition and placement), or are most of them unconstrained?

## Questions the user raised

1. Sequence composition of introns.
2. Placement of introns in genes.
3. Regulatory elements that introns may encode.
4. Non-coding RNAs inside introns.
5. Conserved secondary structure among orthologous introns.
6. Horizontal transfer of introns.
7. How intron length variation correlates with other genomic features.
8. Whether an encoder (learned embedding) maps introns into a space where they cluster, and whether the clusters reflect structural constraint, evolutionary constraint (length, composition, placement), or no constraint.

## Instruction from the user

Use the user's own tool, intronfate, for all conservation and placement work. Repository: https://github.com/stajichlab/intronfate

## What the data holds (checked 2026-12-06)

- `Fungi_BFD_runs/tables/gene_introns.parquet`: 528,731,067 rows. Columns: intron_id, transcript_id, intron_number, chrom, start, end, strand, splice_5 and splice_3 (2 nt each), GC_content, codon_position, codon_frame. It has no intron sequence. Sequence must be cut from the assemblies using the coordinates.
- Genome coverage (audit job 32768253, `docs/coverage/2026-12-06/`): `gene_info` covers 24,354 of 24,608 genomes. `gene_introns` covers 24,343. The 254 genomes without `gene_info` rows are explained as: 147 skipped as too small or too few models, 100 suppressed (still rows in `species`), 3 with no folder, 3 with a folder but no predict results, 1 predicted but missing from the tables. The earlier "149 gap" is therefore mostly known skips, not a silent failure. The 7 remaining genomes are not yet resolved.
- Phase columns (codon_position, codon_frame) were fixed 2026-11-11. For 5'-partial models (about 0.14% of transcripts) the phase was not independently checked.
- 7,575 species representatives exist in the atlas. Atlas A2 holds per-genome intron statistics from 2026-11-08, older than the 12-03 table rebuild.
- Data hygiene that touches this project: 5 genomes still carry an old assembly version in `species` and still have result-table data from it (FB196123, FF0F005C, F9682B2F, FC9B108D, F71E12DC). 103 suppressed genomes are still rows in `species`. Exclude both groups from any intron work until fixed.
- Existing result: in core Kickxellales (Coemansia), intron number fell about 8-fold per kb of CDS but intron length did not. Surviving sole introns are biased to the 5' end. See `docs/analyses/kickxellomycota/README.md`.
- Gene-model quality varies. Known issues: inflated proteomes (for example Phakopsora 108k models), MAG gaps, uneven Pfam coverage.
- Annotation pipeline source of GFF3 files: `Fungi_BFD_runs/genome_annotation/<out>/predict_results/<out>.gff3.gz`.

## intronfate (checked 2026-12-06)

- Local copy: `/bigdata/stajichlab/jstajich/projects/intronfate_main`. Built binary: `/rhome/jstajich/cargo_tgt_tol/release/intronfate` (2026-11-21). Docs: README, `docs/USAGE.md`, `docs/HOWTO.md`, `docs/HANDOFF.md`.
- Method: projects annotated introns from GFF3 or GTF into protein space (cds_offset, codon, phase), maps them to alignment columns, builds a site x taxon presence matrix, scores sharing with Dollo, weighted Dollo, Fitch parsimony, counts, or a likelihood with per-genome annotation error. The `junctions` command turns RNA-seq splice-junction counts into soft evidence for the likelihood.
- Input it needs: a GFF3 per genome, protein alignments of orthologs (its HOWTO uses OrthoFinder and MAFFT), and a species tree. It does not read `gene_introns.parquet`.
- Scale evidence in its docs: `project` handled 1,000 genomes in one process in 52 s and 7.0 GB (bench V3). Its largest real runs listed are nine fungi (V2, V6, D1). A run with thousands of genomes and a tree is not shown. HANDOFF open item 8 lists scaling of `matrix` and `analyze` as unfinished. This is a risk for Phase 1.

## Review findings (independent review by a Fable model, 2026-12-06)

The reviewer read this plan's earlier draft and the table schema. It ran no analysis, so every point is a design judgement. It did not know about intronfate. Its literature list is from memory and must be checked before use.

Flaws found in the earlier draft:
1. The dinucleotide-shuffle null was wrong. A shuffle destroys the 5' splice site, branch point, polypyrimidine tract and 3' splice site, so any model separates real from shuffled introns on those motifs alone. Mask the core signals. Define constraint by evolution as well: the substitution rate in aligned orthologous introns against 4-fold sites in the flanking exons.
2. Intergenic sequence is a poor null. It holds promoters, UTRs and repeats.
3. The contrastive pairs were circular. Close orthologous introns are similar by descent, not by constraint. Distant ones share no alignable sequence. The model would learn GC, taxon and host gene, so clusters trained on conservation cannot be evidence of conservation.
4. Annotation is the largest confounder. Gene predictors impose GT-AG, length and phase priors. The plan needs an evidence-backed truth set (genomes with RNA-seq-supported annotation) and every result repeated there.
5. One genome per species discards power: it drops 17,033 of 24,608 genomes. Within-species genomes are the only place where intron sequence aligns well. Keep them for the constraint tests.
6. Genus as the unit is weaker than a phylogenetic method. Use PGLS or independent contrasts for length correlations.
7. Ortholog errors create false gains and losses. Restrict to BUSCO single-copy genes and filter on flanking alignment quality.
8. No expression data exists. Use proxies only (codon bias, ribosomal protein genes) and state the limit.
9. Analyse short and long introns separately. The table appears to hold CDS introns only. Whether UTR introns are absent is not confirmed.
10. With about 5e8 introns every test is significant. Fix effect-size thresholds before the analysis.
11. The encoder is not justified until the hand-built features are shown to leave residual signal.

Reviewer ranking of the user's questions (tractable first):
1. Composition and splice signals (Q1).
2. Placement and phase (Q2).
3. Length correlations (Q7), with phylogenetic control and the annotation check.
4. Intronic ncRNA (Q4): known families (snoRNAs and similar) with Infernal and Rfam are tractable. Novel ncRNAs are not.
5. Conserved structure among orthologs (Q5): weak. Covariation needs introns that still align but have diverged, a narrow window.
6. Regulatory elements (Q3): not tractable without expression data. Motif enrichment only.
7. Horizontal transfer (Q6): not tractable as stated. Reframe as an introner survey: near-identical introns in non-homologous genes within a genome.

Q8 is a method, not a question.

Literature suggested by the reviewer (unverified; two it marked uncertain):
- Gain and loss in fungi: Nielsen et al. 2004 (PLoS Biol); Stajich, Dietrich and Roy 2007 (Genome Biol); Csuros, Rogozin and Koonin 2011 (Malin); Rogozin et al. 2003 (Curr Biol).
- 5' bias and reverse-transcriptase loss: Mourier and Jeffares 2003 (Science). Population view: Lynch 2002 (PNAS).
- Introners: Worden et al. 2009; van der Burgt et al. 2012 (Curr Biol); Huff, Zilberman and Roy 2016 (Nature); Gozashti et al. 2022 (PNAS; uncertain whether it claims horizontal transfer).
- Splice signals: Kupfer et al. 2004 (Eukaryot Cell); Irimia, Penny and Roy 2007 (Trends Genet; details uncertain).
- Short-intron test: Jaillon et al. 2008 (Nature), 3n-length depletion and in-frame stop codons. This suits a large dataset.
- Intron function in yeast: Parenteau et al. 2019 and Morgan, Fink and Bartel 2019 (both Nature).
- Structure: R-scape, CaCoFold, RNAz, CMfinder, Infernal with Rfam.
- Models to compare against: SpliceAI, DNABERT, Nucleotide Transformer, GPN, and the fungal DNA language model of Karollus et al. 2024 (Genome Biol).

## Phased plan (proposal)

Each phase has a gate. A later phase starts only if the gate passes.

### Phase 0: data readiness (days)
- Build the intron analysis set: genomes with gene models and introns, minus suppressed genomes and the 5 genomes with stale assembly versions.
- Define the evidence-backed subset: PASA-trained genomes, from `docs/training_source/2026-12-07/training_source_by_genome.tsv` (decisions 2 and 3). Write the exclusion list (decision 9).
- Cut intron sequence from the assemblies for the Phase 1 sample.
- Choose the Phase 1 sample: BUSCO single-copy genes in about 500 phylum-balanced species representatives, plus one densely sampled genus with all its within-species genomes.
- Gate: sequence cut matches `gene_introns` coordinates and splice sites (the 2-nt `splice_5` and `splice_3` values agree with the cut sequence).

### Phase 1: first experiment (1 to 2 weeks)
- Length distribution per clade, the 3n-length fraction, in-frame stop frequency in short introns.
- Splice-site and branch-point matrices per clade (Q1).
- Position conservation, gains and losses, and placement and phase, using intronfate on the BUSCO families (Q2). Test intronfate at the sample's scale and record time and memory.
- Within-genome all-against-all intron clustering for introners.
- Length correlations with genome features, using a phylogenetic method (Q7).
- A k-mer baseline: classifier on signal-masked intron interiors against a matched null, evaluated within genera.
- Repeat all of it on the evidence-backed subset.
- Fix effect-size thresholds before looking at results.
- Gate for Phase 2: as in Decision 6 (margin above the negative control, real-sequence nulls, Tier B agreement by bootstrap interval, hold-outs by family and gene). If the gate fails, the paper rests on Phase 1 and the encoder is dropped.

### Phase 2: encoder (only if the gate passes)
- Train on a sample, not all 5e8 introns. Start with a small model that runs on CPUs (GPU nodes showed as unavailable on 2026-12-05).
- Inputs: masked intron interiors. Control GC, length and phylum, or evaluate within genera.
- Nulls: as in Decision 6 (reverse complement and dinucleotide-preserving shuffle, with signals masked, plus a non-intron negative control). No intergenic null.
- Do not train on orthologous pairs and then claim the clusters show conservation. Use conservation (intronfate output, and substitution rate against flanking 4-fold sites) only as an external label to test the embedding.
- Compare against the k-mer baseline and against existing models (SpliceAI, DNABERT, Nucleotide Transformer, GPN, the Karollus model).

### Phase 3: ncRNA and introner survey
- Infernal with Rfam on intron sequence for known families, such as snoRNAs (Q4).
- Introner survey across the full set: near-identical introns in non-homologous genes within a genome (the reframed Q6). Make no horizontal-transfer claim.
- Conserved structure (Q5) only for the narrow set of introns that still align but have diverged, with R-scape or similar.

## Phase 2 gate: fixed values (written 2026-12-11, before any classifier run)

This section sets the numbers for Decision 6. The margins below are my choices. No data justify them over other values. Change them only by a new dated section, not by editing this one after results exist.

**Data.** `Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet` (1,997 genomes with `status=ok`; Tier A is inside it; Tier B has 1,620 genomes). Use introns with `len >= 132`, at most 100 per genome, chosen by `hash(intron_id)`. A genome with fewer than 20 such introns is dropped from the gate.

**Masking.** The feature window is the 60 nt at 0-based positions 12..71 of the intron. This leaves out the 5' splice region (positions 0..11) and the last 60 nt (3' splice site, polypyrimidine tract, branch-point window). A fixed window length keeps length equal in all classes.

**Classes and nulls.** Real window = 1. Null window = 0, built from the same intron: (a) its reverse complement, (b) a dinucleotide-preserving shuffle (random Eulerian path, fixed first and last base, seed 1). Each real window and its null stay in the same fold. GC and length match by construction.

**Negative control.** Non-intron genomic sequence from the same genomes: for each genome, as many 60-nt windows as there are introns in the gate set, taken from CDS segments of at least 60 nt (strand-corrected, random offset by `hash`), then passed through the same two nulls. I use CDS because intergenic sequence holds promoters, UTRs and repeats (review finding 2). Known limit: CDS carries a strong codon signal, so the control is demanding and may score above the introns. If so, the gate fails by this rule. That outcome would show that this k-mer test cannot separate intron-specific signal from generic genomic structure. It would not show that introns carry no signal.

**Classifier.** Logistic regression (L2, C=1) on k-mer frequencies, k = 1 to 4 (340 features), standardised on the training fold. Evaluation by 5-fold cross-validation with folds grouped by genus. This holds out genus, family and gene at once. Score = AUROC on held-out folds, pooled out-of-fold.

**Gate (all must hold, for both nulls).**
1. Margin = AUROC(introns) - AUROC(negative control) >= 0.03, and the 2.5th percentile of the margin over 1,000 genus-level bootstrap resamples is above 0.
2. Tier B agreement: AUROC(Tier B genomes only) - AUROC(all genomes), 95% genus-level bootstrap interval inside -0.03 to +0.03. Tier B is inside the full set, so the two are not independent. The report must say this.
3. The negative control and the intron run use the same genomes, windows per genome and code.

**If the gate fails:** the encoder is dropped (Decision 6). The report states which condition failed. No threshold is changed afterwards.

**Reported but not gated:** AUROC per phylum (phyla with fewer than 10 genomes are listed as not conclusive), AUROC of the same classifier on masked windows with k = 1 to 2 only, and the weights of the top 20 k-mers.

## Non-goals
- No claim about regulation from sequence alone. Regulatory elements (Q3) get motif enrichment at most.
- No horizontal-transfer claim.
- No pipeline-wide re-annotation as part of this project.
- No use of intergenic sequence as a null.

## Anti-goals
- A cluster map that only reflects GC content, length or taxonomy.
- Significant p-values from 5e8 rows presented as biological effects.

## Open questions
- Evidence-backed subset (user's pointer 2026-12-07: `Fungi_BFD_runs/rnaseq_data`; some genomes had RNA-seq but training was rejected and fell back to BUSCO). Checked: the per-genome training outcome is in `genome_annotation/<out>/logfiles/training_decisions.tsv` (structured rows such as `final_training_source`) and in the `source` field of `predict_results/*.parameters.json` (`PASA: ...`, `BUSCO dikarya`, `ab-initio-reuse`, `own-reuse BUSCO ...`). In a random sample of 1,500 of 24,608 genomes (seed 1, `samples.csv`): 403 PASA-trained (27%), 150 BUSCO-trained although the species has a non-empty Trinity assembly (10%), 406 BUSCO-trained with no Trinity assembly (27%), 525 `ab-initio-reuse` (35%), 16 without a parameters file. Not yet known: whether `ab-initio-reuse` genomes used transcript evidence in the final models, and the rejection reason for the 150 (probably in `training_decisions.tsv`; not read). A PASA-trained genome is not proof that its introns are RNA-seq supported; test that with intronfate `junctions` on a subset. The full table needs a scan of all 24,608 genomes.
- Can intronfate run at the Phase 1 sample's scale (about 500 genomes, plus the dense genus)? Which species tree and which ortholog sets (BUSCO single-copy)?
- Which gene-model errors would look like introns (wrongly predicted introns), and how to flag them?
- Are UTR introns absent from `gene_introns`?
- Does the paper need the encoder, or do Phases 1 and 3 answer the question?
- The 7 genomes without gene models that the audit did not explain (3 no folder, 3 no predict results, 1 predicted but missing from tables).

## Phase 2 gate follow-ups: fixed rules (written 2026-12-14, before any follow-up run)

This section covers the five open items in the gate report (`docs/intron_survey/2026-12-11/phase2_gate_report.md`, "Not done / limits"). Nothing here reverses the Phase 2 result. The gate was fixed with the CDS control (section "Phase 2 gate: fixed values") and it failed. The encoder stays dropped. A new gate would need a new dated section and the owner's decision. All follow-up outputs are descriptive and labelled so. No threshold below is justified by data. Change a rule only by a new dated section.

**Data.** The 1,984 genomes, the intron windows and the CDS windows of the gate (`gate_windows.parquet`, positions 12..71 of the intron). Same classifier (logistic regression, L2, C=1, k = 1 to 4, standardised), same 5-fold CV grouped by genus, same nulls (reverse complement; dinucleotide shuffle with seed 1), same genus-level bootstrap (1,000 resamples, seed 1). Code for the follow-ups is new (`bin/gate_followup_*.py`); gate scripts are not edited.

**F5. The 13 dropped genomes.** List every genome of the 1,997 in `genomes_AB.tsv` that is not in the gate windows. For each, count its introns with `len >= 132`. Report the reason (fewer than 20 such introns, or other: state which).

**F2. Strand asymmetry: uniform composition skew or localized tract.** Define S = ((C + T) - (G + A)) / 60 for each 60-nt window. Reverse complement flips the sign of S.
- Report AUROC of S alone (intron against reverse complement), AUROC of the k = 1 model alone, and the same two for CDS windows.
- Report mean S in six consecutive 10-nt blocks of the window, for introns and for CDS.
- Reading rule: **uniform composition skew** if AUROC(S alone) explains at least 90% of the excess of the k = 1 model over 0.5, and the six block means have the same sign with max/min ratio below 2. **Localized** if the block means change sign or the ratio is 2 or more. Otherwise **mixed**. A window at 12..71 lies on the 5' side. The polypyrimidine tract lies in the masked 3' end. A localized signal inside this window would therefore not be that tract.

**F3. Phyla at or below 0.5.** For Microsporidia, Glomeromycota, Mucoromycota and, as reference, Ascomycota (reverse complement null):
- Report genomes, genera, windows, mean window GC, mean S, and the share of genomes with mean S above 0.
- Train and test inside the phylum (5-fold CV grouped by genus, same classifier) and report AUROC with a genus-level bootstrap interval. A phylum with fewer than 5 genera is listed as not conclusive.
- Reading rule: within-phylum AUROC with interval above 0.5 means the pooled model points the wrong way for this phylum, but a signal exists. An interval that contains 0.5 means no recoverable signal in these windows. Both outcomes are reported without a further claim about cause.

**F4. Signals inside the masked regions (positive control, not a gate).** For the same intron identifiers as the gate windows, build two new windows: 5' window = positions 0..59 (includes the 5' splice site), 3' window = the last 60 nt (includes the branch-point window, the polypyrimidine tract and the 3' splice site). Run both nulls as in the gate. Report AUROC and the top 20 k-mer weights. Reading rule: the masked region carries signal that the interior lacks if AUROC(masked window) minus AUROC(interior window) has a bootstrap interval above 0. Expected result: yes, because splice sites are known signals. This control shows that the classifier can detect a known signal. It does not test a new one.

**F1. Intergenic negative control (changes a stated non-goal).** The non-goal "No use of intergenic sequence as a null" is lifted for this follow-up only, because the gate report asks for an alternative control. The reason for the original exclusion stands: intergenic sequence holds promoters, UTRs and repeats, so it is a harder control for some questions and an easier one for others.
- Windows: 60-nt windows that lie wholly in a gap between gene models (any strand; `gene_info` coordinates) and at least 200 nt from any gene on the same scaffold. Per genome, the number of windows equals the number of intron windows of that genome in the gate. Choose the gap and offset by `hash` of (genome, scaffold, window index). Assign the strand by `hash` (random), so the strand carries no information.
- Consequence: the reverse-complement null is symmetric for these windows and the expected AUROC is 0.5 by construction. Report it as a check of the code, not as a result. The dinucleotide-shuffle null is the informative one.
- Report AUROC (dinucleotide shuffle) for intergenic, CDS and intron windows, and the margin intron minus intergenic with its genus-level bootstrap interval. Label it "not a gate". A positive margin does not change the Phase 2 outcome.
- Genomes without enough gaps are dropped from this control only. List them.

**Outputs.** `docs/intron_survey/2026-12-14/gate_followup_report.md` and tables beside it. The report states every deviation from this section.
