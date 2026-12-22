# Check of gene_introns.codon_position and codon_frame (2026-12-22)

**Result: both columns are correct in the current table. No rebuild is needed.** The off-by-one-exon error is gone.

Table: `Fungi_BFD_runs/tables/gene_introns.parquet` and `gene_CDS.parquet`, both of 2026-12-03. Script: `bin/intron_codon_position_check.py`. Totals: `codon_position_totals.tsv`. Per genome: `codon_position_by_genome.tsv.gz`.

## Method
Each intron was matched by exact start and end to the gap between two consecutive CDS segments of its transcript. `cum` is the summed length of the CDS segments 5' of the gap. The expected values are `codon_position = cum // 3` and `codon_frame = cum % 3`. All genomes were tested, not a sample.

## Numbers
| Measure | Introns |
|---|---|
| Introns in the table (24,343 genomes) | 528,731,067 |
| Matched to a CDS gap | 528,731,067 |
| Both columns equal to the expected values | 528,551,663 (99.966%) |
| Stored offset short by 1 or 2 nt | 179,404 (0.034%) |
| Values of the next exon (the old error) | 0 |
| Empty values | 0 |

*S. cerevisiae* F0200A73: 392 of 392 introns match. In the 2026-11-06 table 0 of 392 matched.

## The 179,404 differences
All are short by 1 or 2 nt. The table builder (`build_genestats_table.py`) skips the 1 or 2 bases of an incomplete first codon when the first CDS segment has frame > 0. `gene_CDS` lengths still include those bases. So the stored values follow the reading frame, and the simple recount from `gene_CDS` does not.

In 22 genomes looked at in detail (including the 12 with the most differences), 15,646 of 15,779 differing introns are in models without a start codon. The other 133 are in models flagged with a start codon.

## Use
- Query `codon_position` and `codon_frame` directly.
- A phase recomputed from `gene_CDS` lengths alone is wrong for the 179,404 introns above.

## Limits
- This checks the columns against the CDS coordinates in the same database. It does not check that the gene models are right.
- `gene_CDS` has no frame column, so the first-CDS frame was not compared directly. The cause comes from the builder code and the size of the offset.
