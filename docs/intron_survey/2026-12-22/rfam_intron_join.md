# Labelling introns that hold a non-coding RNA, by joining the genome-wide Rfam table (2026-12-22)

The 2026-12-11 pilot scanned intron sequences with `cmscan`. It covered 219,472 introns, which is
0.04% of the table. `infernal_rfam.parquet` already holds `cmscan` hits for whole genomes. Joining
it to intron coordinates labels **every** intron of a covered genome, and needs no new `cmscan` run.

Script: `bin/intron_rfam_join.py`. Per genome: `rfam_intron_by_genome.tsv.gz`. Per family: `rfam_intron_by_family.tsv`.

## The genome key is the trap

Every other BFD table keys genomes by `LOCUSTAG` (as `species_prefix`, or as the first field of
`transcript_id`). `infernal_rfam` keys them by `genome_out`, the `genome_annotation` `<out>` name,
for example `Schizosaccharomyces_japonicus_CBS5679`. **No mapping between the two is stored.**
A join on the obvious column returns zero rows and looks like a clean negative result.

The script rebuilds the mapping from `samples.csv` as `sanitise(SPECIES + '_' + STRAIN)`, where
`sanitise` replaces every character outside `[A-Za-z0-9_.-]` with `_` and collapses runs of `_`.
It then checks the mapping instead of trusting it:

- a `genome_out` that maps to more than one `LOCUSTAG` is dropped and counted (0 of 4,745 here);
- the match rate is printed, so a change in the `<out>` naming rule appears as a fall in coverage.

Result: 4,590 of 4,745 `genome_out` values map (96.7%). The 155 that do not are not in `samples.csv`
under that name; the cause was not investigated.

> **Update 2026-12-24 — the cause, and the fix.** The 155 were not missing from `samples.csv`. They
> had **no strain**. `v_infernal_rfam_tagged` required `STRAIN IS NOT NULL`, so a genome with an
> empty strain could not be reconstructed and was dropped with no error. Measured over the 4,733
> genomes now in the Infernal store: **152 have an empty STRAIN, 0 are absent from `samples.csv`**.
>
> This is fixed at the source. Fungi_BFD #150 makes `RUN_INFERNAL` write
> `<LOCUSTAG>.rfam.tblout.gz`, and the merge reads the key off the file name, so `infernal_rfam`
> now carries `species_prefix` like every other genome-level table. `genome_out` is gone, the
> reconstruction in `bin/intron_rfam_join.py` is gone, and `v_infernal_rfam_tagged` was removed.
> Re-running this join after the next merge should cover all scanned genomes, not 96.7% of them.

## Two correctness points

**Clan competition.** `infernal_rfam` keeps clan-competition losers. Counting them turns one locus
into several hits. The script keeps winners only (`olp` in `*`, `^`), the `v_infernal_hits` rule.
`--all-olp` keeps every row.

**Overlap is not containment.** A ribosomal-RNA model that spans a whole gene model overlaps that
gene's introns. That is a gene-model error, not an intron that holds an RNA. The script reports
overlap, containment and the fraction of the intron covered as separate columns.

## Coverage and yield

| | Introns | Share |
|---|---|---|
| In the table | 528,734,204 | |
| In the 4,589 genomes with an Rfam scan | 96,569,289 | 18.3% of the table |
| Overlapping an Rfam hit | 57,238 | 0.059% of scanned genomes' introns |
| Containing a hit | 39,973 | 0.041% |
| 90% or more covered by one hit | 10,843 | 0.011% |

161 families. The pilot found 57 families in 729 introns of 263 genomes, so the join raises the
labelled set by about 79 times and the genome count by about 17 times.

## Containment separates the classes

| Category | Families | Introns | Contained | Contained |
|---|---|---|---|---|
| snoRNA | 68 | 16,870 | 16,691 | 98.9% |
| rRNA | 8 | 16,764 | 3,908 | 23.3% |
| tRNA | 2 | 13,876 | 12,115 | 87.3% |
| Afu / ACEA ncRNA | 18 | 6,694 | 6,545 | 97.8% |
| other | 54 | 1,752 | 394 | 22.5% |
| TPP riboswitch | 1 | 1,519 | 1,444 | 95.1% |
| spliceosomal snRNA | 8 | 821 | 548 | 66.7% |
| group I/II intron | 2 | 211 | 139 | 65.9% |

The pattern is consistent with the pilot and sharper, because every intron is tested:

- **snoRNA, Afu/ACEA and TPP sit inside the intron** (95 to 99% contained). These are the candidate
  intron-hosted RNA genes. The TPP riboswitch goes from 37 introns in the pilot to 1,519 in 1,373 genomes.
- **rRNA mostly spans the intron** (23% contained). This is a gene model laid over ribosomal DNA, or
  contamination. It is an annotation-quality flag, not intron biology, and the same reading as the pilot's.
- `other` behaves like the rRNA class and needs the same treatment.

## What this does not establish

- No control. The pilot's strength was 887 real hits against 0 in dinucleotide-shuffled introns.
  An interval join has no equivalent, because it re-uses hits that were called on the genome.
  Every rate here is "hits at the Rfam gathering threshold", not a validated RNA.
- 81.7% of introns are in genomes with no Infernal scan. Nothing here describes them.
- A hit is a model match. Box motifs, host-gene function and expression were not checked.
- `genome_out` to `LOCUSTAG` is reconstructed, not stored. If the `<out>` rule changes, this breaks.

## Recommended schema change

`infernal_rfam` is the only genome-keyed BFD table without `species_prefix`. The view comment
records this, and an earlier build did have the column. Adding `species_prefix = LOCUSTAG` back at
merge time, in the Fungi_BFD `MERGE_INFERNAL` step, would remove the reconstruction above and make
the table join like every other one. Until then `v_infernal_rfam_tagged` (in `sql/bfd_extra_views.sql`)
supplies the key. It exposes 1,196,031 winner hits in 4,590 genomes (of 1,395,965 rows in all).

> **Done 2026-12-24.** `MERGE_INFERNAL` writes `species_prefix` (Fungi_BFD #150) and the view was
> removed. Join `infernal_rfam` directly, adding `WHERE olp IN ('*','^')` for winners only.
