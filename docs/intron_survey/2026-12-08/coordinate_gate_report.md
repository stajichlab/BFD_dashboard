# Sequence cutting and coordinate gate (Tier A and B genomes)

Script: `bin/cut_introns.py`. Per-genome results: `gate_AB.tsv` (1,997 rows). Cut sequences (not in the repo): `Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet`.

Rule: the first 2 nt of each strand-corrected cut intron must equal `splice_5`, and the last 2 nt must equal `splice_3`. Coordinates are 1-based closed. Off-by-one variants were counted to detect a convention error.

Result (computed from `gate_AB.tsv`):
- 1,997 genomes: all have status `ok`.
- 31,309,537 introns cut (at most 20,000 per genome, chosen by hash of the intron ID).
- Both splice sites match for 31,309,537 introns (fraction 1.000).
- Shift -1 matches: 0. Shift +1 matches: 0. Missing scaffold: 0.

Reading: the coordinate convention is correct for the sampled introns in all genomes. The gate checks only that the cut ends equal the stored splice dinucleotides. It cannot detect an annotation whose stored dinucleotides were themselves derived from wrong coordinates. Introns beyond the 20,000 cap per genome were not cut.
