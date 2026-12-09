# nf-plastnupt

> **Status: in design.** Nothing runs yet. The planned behaviour is in
> [`SPECIFICATIONS.md`](SPECIFICATIONS.md); open questions are in
> [`DECISIONS.md`](DECISIONS.md).

A [Nextflow](https://www.nextflow.io/) workflow that assembles plant
plastomes (chloroplast genomes) from whole-genome sequencing reads
(Oxford Nanopore, PacBio HiFi and CLR, Illumina), and keeps reads from
nuclear copies of plastid DNA (NUPTs) out of the consensus.

For each sample it will publish:

- the plastome, in standard orientation (large single-copy region,
  inverted repeat B, small single-copy region, inverted repeat A), with
  the lengths and junctions of the four regions;
- its annotation;
- a table of the reads that join plastid DNA to other sequence (NUPT-like
  junction reads), clustered into candidate insertions;
- a summary row: read classes, depth, inverted-repeat checks.

Animal mitogenomes and NUMTs are handled by the sibling workflow
[nf-mitonumt](https://github.com/frederic-mahe/nf-mitonumt).

## Licence

GPL-3.0; see [`LICENSE`](LICENSE).
