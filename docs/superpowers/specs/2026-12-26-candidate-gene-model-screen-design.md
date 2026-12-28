# Gene-model screen of the Onygenales selection candidates

Status: RUN 2026-12-28; result in `docs/analyses/onygenales_selection/README.md` step 23, which also records the two corrections made during the run. Date: 2026-12-26. Written before any gene model was looked at, because every artefact call in `docs/analyses/onygenales_selection/README.md` so far (RAD50, the five end-site genes, the segment-flagged branch-site hits, the two short OG0006241 members) was a reading of alignment columns, and the log says each time that no gene model was inspected. This document fixes what counts as evidence before the data are seen, as step 21 did for the secretome calibration.

## Intent
For every selection candidate, decide whether the signal can come from the gene model rather than from selection. The output is one call per candidate — **stands**, **doubtful**, or **drop** — with the evidence that produced it, and an explicit statement where the available data cannot settle it.

## What this screen can and cannot establish
There is no RNA-seq for the dimorphic genera in BFD (selection screen design, "Open data limits"), so exon boundaries cannot be confirmed against transcripts. An intact ORF does not show that a model is right: a wrong start codon, a missed or extra exon and a fused neighbour all produce intact ORFs. Therefore:
- The strongest positive outcome available for most candidates is "no evidence of a model error", not "model confirmed". The write-up must use that wording.
- A **drop** call is well supported (a concrete defect is visible); a **stands** call is weak by construction. The asymmetry is the point: this screen removes artefacts, it does not validate genes.

## Candidate set (fixed here, by rule, not by picking)
1. The 28 positive candidates of phase 1 (survive the trimmed re-test, omega_s > 1.01 in both fits) and the 2 whose omega_s differs between fits (`m7m8_candidates_by_category.tsv`).
2. The 5 site-model candidates whose BEB sites all sit at an alignment end (README step 12), including the 2 already read as artefacts, as a positive control: the screen must reproduce those calls or explain why not.
3. The 5 Coccidioides-specific branch-site candidates not flagged segment-like (OG0001972, OG0002918, OG0003033, OG0003075, OG0004513; README step 15).
4. The 12 secretome hits (README step 16e), with OG0006241 treated in detail.
About 50 orthogroups. Per orthogroup only the members that carry the signal are examined in full: the taxa with BEB sites, the foreground taxon for a branch-site hit, and any member flagged by G4 below.

## Inputs and their versions
- Annotation per genome: `Fungi_BFD_runs/genome_annotation/<out>/predict_results/` (`<out>.proteins.fa.gz`, `<out>.cds-transcripts.fa.gz`, and the GFF3 and genome FASTA in the same directory). Step 0 of the run inventories which of these exist for the 30 taxa and reports any that are missing before any check runs.
- Alignments, BEB sites and column maps: `$ONY/ony30/`, `$ONY/ony30trim/`, `$ONY/secretome/`, `$ONY/ony30bs*/`.
- Any pipeline table or DuckDB database read must have its modification time recorded in the log entry, because BFD reruns rewrite `tables/` (project memory). Nothing in this screen writes there.

## Checks (each produces a flag with coordinates, not a verdict)
- **G1 incomplete model.** CDS does not begin with ATG, does not end with a stop, length not a multiple of 3, or the gene lies within 1 kb of a scaffold end.
- **G2 start-codon ambiguity.** From the annotated start, read upstream in the same frame to the first in-frame stop: record that distance and every in-frame ATG in between. A member with an alternative upstream ATG has an arbitrary N-terminus.
- **G3 sites at junctions.** Map each BEB site (via `<OG>.cols` and the reference residue map) to the member's exon structure; flag a site within 2 codons of an exon-exon junction, and record how many members carry a junction at that alignment column.
- **G4 outlier structure.** Flag a member whose CDS length or exon count departs from the orthogroup median by more than 20%, or whose masked/gapped segment (from `04_codon_align.py`) covers the signal region.
- **G5 split or fused model.** Search the member's contig for another model within 5 kb whose protein assigns to the same orthogroup (split), and check whether a multi-domain architecture sits in one model in every genome that has it (fusion). This is the specific check OG0006241 needs.
- **G6 second opinion from another genome.** For a member flagged by G1-G5, take the orthologue in a congeneric BFD genome outside the 30-taxon set and compare its model. BFD has 496 Onygenales genomes, so most genera have one. A different structure in the second genome means the structure is not reproducible; the same structure does not prove it correct, only that the predictor is consistent.

## Decision rule (fixed before any result)
For each candidate, define the **signal region**: the BEB sites at P > 0.95, or, where there is no BEB site, the columns carrying the omega_s class or the divergent block that drives the branch-site LRT.
- **drop** — at least half the signal region falls in positions flagged by G1-G5 in the member or members that carry the signal.
- **doubtful** — some of the signal region is flagged, or the region is clean but the candidate rests on one member, or G6 disagrees.
- **stands** — no G1-G5 flag touches the signal region in any member, and the exon structure at those columns agrees across at least 80% of members.
Counts for all three calls are reported, with the per-candidate evidence table, whatever the totals look like. A candidate dropped here is removed from the candidate list in the README summary, not merely annotated.

## What would make this screen wrong
- The GFF3 may not match the proteins used by OrthoFinder if the annotation was rebuilt since; step 0 checks that each member's GFF3-derived protein is identical to the FASTA protein, and any mismatch stops the run for that genome.
- Exon structures all come from the same predictor across genomes of different quality, so a systematic predictor error is invisible to G3, G4 and G6 alike. This limit is stated in the result, not worked around.
- G6 uses a second genome from the same genus, which shares its assembly and annotation pipeline but not its assembly quality; it is a reproducibility check, nothing stronger.

## Decisions left to the run (to be recorded when made, with whether they were made before or after seeing data)
- The exact distance and percentage thresholds in G1 and G4, if the inventory in step 0 shows they do not fit the data.
- Whether the Paracoccidioides branch-site excess (README step 17) joins the candidate set; it is currently out, because it was never followed up and has no per-gene candidate list.
