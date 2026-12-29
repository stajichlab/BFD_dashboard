# IDR follow-up checks: design and decision rules (written 2026-12-12, before any of these tests was run)

Status: exploratory. The rules below are fixed before the first run. They are my choices; the data do not give them.
Unit: one representative genome per genus (`is_genus_rep`, annotated). Class is the unit of the sign-type summaries (classes with at least 8 representatives, as in `docs/analyses/deeploc_idp/`). IDR data: `idp` (segments) and `idp_summary`. The predictor and its settings are not recorded. From one genome the minimum segment length looks like 30 aa; this is not confirmed, so a protein with no row means "no IDR segment found", and IDR fraction 0 is used only where a rule says so.
Origin: ideas come from an Opus review in this session (ideas numbered there: artifact audit, introns, paralogs). Literature statements are not used.

## A. Gene-model artifact audit
- A1. Terminal IDRs in complete versus incomplete models. Complete: `has_start` and `has_stop` both true (`v_gene_transcripts`). Incomplete: `has_start` false or `has_stop` false. Unknown flags are excluded. N-terminal IDR: a segment starts at residue 10 or earlier. C-terminal IDR: a segment ends within 9 aa of the end. Rate = share of proteins with such a segment. For each genome and each of four length bins (< 100, 100-299, 300-999, 1000+) take the rate difference incomplete minus complete; combine the bins with weights equal to the smaller protein count; require at least 30 incomplete proteins per bin used. Per class: median over genomes with a value. Rule: a median absolute difference of 0.03 or more in at least one terminal means the terminal-IDR results are artifact-sensitive; below 0.03 in all classes means no artifact signal at this resolution.
- A2. Targeting signals. Among proteins of the same length bin, compare the N-terminal IDR rate for proteins with a SignalP call (`signalp`, probability >= 0.9) or a DeepLoc mitochondrial transit-peptide call against proteins with neither. Report the rate ratio per class (median over genomes). Also report the share of N-terminal IDR segments that overlap a SignalP peptide. A ratio inside 0.9-1.1 means no excess.

## B. Introns relative to IDRs
- Data: `gene_introns.codon_position` (residue index), `codon_frame`, `idp` segments, `gene_proteins.length`. Introns with a position outside 1..protein length are dropped and counted.
- Observed: share of introns whose residue lies inside an IDR segment.
- Null: keep each intron's protein. Replace its position by a draw from the genome's own pool of relative positions (position / length) for introns of proteins in the same length bin. This keeps the 5' bias of introns. 200 draws per genome. Report observed/expected (O/E) and an empirical p from the 200 draws.
- Phase: share of phase 0, 1, 2 introns inside versus outside IDRs, within genome.
- Per class: median O/E over genomes. Rule: association if the median O/E is outside 0.90-1.10 and the sign of (O/E - 1) holds in at least 75% of the genomes of the class, in at least 75% of evaluable classes. Otherwise report as no association at this resolution.
- A second null that shuffles positions uniformly within each protein is also reported, to show how much the 5' bias matters.

## C. Paralog divergence of IDR content
- Data: `wgd_ks` pairs (status ok, `giant_family` 0, 0.01 < dS <= 1.5, `alignmentcoverage` >= 0.8, both genes' models complete), genus-representative genomes only, `idp_summary` fraction (no row = 0), protein lengths.
- Per pair: d_idr = |fraction1 - fraction2|; d_len = |log2(length1 / length2)|.
- Per genome with at least 50 pairs: partial Spearman correlation of d_idr with dS given d_len. Null: pairs of non-paralog proteins from the same genome, matched to each real pair on d_len (bins of 0.1), 1 per real pair; compare mean d_idr. Rule: supported if the partial correlation is positive in at least 75% of classes (classes with at least 5 evaluable genomes) and the pooled median is at least 0.05; killed if positive in under 60% of classes.
- The dS range stops at 1.5 because of saturation. `wgd_ks` holds sampled pairs (5 per node), not all pairs.

## D. Low complexity and homorepeats inside IDRs
- Low complexity: `segmasker` (BLAST+ 2.16, SEG, default window 12 and cut-offs 2.2/2.5) on the protein FASTA. Homorepeat: a run of 6 or more identical residues.
- Measures per genome: share of IDR residues masked versus share of residues of proteins with no IDR masked; homorepeats per 1,000 residues for each of Q, N, S, A, G, P, T, E, D, K, H inside IDRs versus outside.
- Null: composition-preserving shuffle of the residues among IDR positions of the genome (20 shuffles) to give the expected homorepeat rate; report O/E.
- Rule: O/E of 1.5 or more (or 0.67 or less) with the shuffle p under 0.01 counts as a deviation. SEG may score disordered sequence as low complexity by construction, so the masked share inside IDRs is expected to be high; it is reported, not interpreted as a finding.

## E. IDR fraction within transcription-factor families against family size
- Data: `tf_inventory` (`tf_family`), `idp_summary`, protein length, the odb12 candidate tree (`Fungi_BFD_runs/resources/bfd_tree/v1_candidate/`, 5 outgroups and 130 low-occupancy tips removed).
- Per family with at least 400 genomes holding 3 or more of its proteins: y = log10 family size per genome; x = mean IDR excess of the family's proteins, where excess = protein IDR fraction minus the average for the same length bin (all proteins, genus representatives). Tips: genomes holding at least 3 family proteins, pruned tree.
- Test: Felsenstein independent contrasts (as in `05_evolution.py`), correlation through the origin, t test with n_contrasts - 1 df, Benjamini-Hochberg over families. A family shows a link if q < 0.05 and |r| >= 0.15. Tip-level Spearman is reported next to it. The tree has no noise baseline and FastTree branch lengths are not validated.

## Limits for all checks
Unknown predictor settings; length dependence of IDR calls; composition and GC; gene-model quality; shared ancestry; genus representatives only; no literature claims; five checks mean five sets of tests, which are not corrected across checks.
