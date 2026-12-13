# Annotator images

Neither plastome annotator considered for M2 (D05 in
[`DECISIONS.md`](../DECISIONS.md)) is packaged on bioconda or
conda-forge. These directories build one image each, from a pinned
upstream source and a patch kept here. The
[`containers`](../.github/workflows/containers.yml) workflow builds
them, runs [`smoke_test.sh`](smoke_test.sh) and pushes them to

    ghcr.io/frederic-mahe/nf-plastnupt/<tool>:<tag>

where `<tag>` is the content of `<tool>/TAG`. A pushed tag is never
overwritten: change the image, bump `TAG`.

The smoke test runs the tool twice on the demo plastome
(`assets/demo/NC_000932.1.fasta`), offline and as a non-root user, under
a different Perl hash seed (PGA) or Julia thread count (Chloë). The two
outputs must be byte-identical and hold at least 120 genes; PGA must
fail on a sequence with no gene. Both images honour `SOURCE_DATE_EPOCH`
for the date of the GenBank `LOCUS` line.

## `pga/`: PGA

| | |
|---|---|
| upstream | <https://github.com/quxiaojian/PGA>, commit `0683a0ec2b2061c49c60ec6c5a2293cd08623253` (2020-10-29), no release |
| licence | GPL-3.0 (as this repository) |
| check | SHA-256 of `PGA.pl` before patching: `0d55b70e53de5d677522cb8fed646898c2ea28bc3f56275a919012f8bfd65c3c` |
| base image | `quay.io/biocontainers/blast:2.17.0--hb02a186_1`, by digest (BLAST+ 2.17.0, Perl) |
| references | the two GenBank files shipped with PGA, in `/opt/pga/plastomes` |
| usage | `perl /opt/pga/PGA.pl -r REF_DIR -t TARGET_DIR -o OUT_DIR`; PGA writes temporary files into `REF_DIR` and `TARGET_DIR`, so give it copies |

[`pga.patch`](pga/pga.patch) fixes four defects found on the demo
plastome (2026-12-10):

1. temporary file names were random characters, `$` included, passed
   unquoted to the shell: when a `$` was drawn, BLAST found no input and
   PGA wrote an annotation with 0 genes, exit status 0. The prefix is now
   `pga_tmp` (a Nextflow task has its own directory);
2. hash keys were iterated in Perl's random order, which changed a gene
   end between runs: every loop over keys is sorted, and sorts on values
   break ties on the key;
3. BLAST exit statuses were ignored: a failed BLAST command now stops
   PGA with an error;
4. an annotation with no gene now stops PGA with an error.

The `LOCUS` date uses `SOURCE_DATE_EPOCH` when set.

## `chloe/`: Chloë

| | |
|---|---|
| upstream | Chloë 0.1.18, Zenodo [10.5281/zenodo.18194040](https://zenodo.org/records/18194040) (`Chloe.jl-master.zip`, MD5 `dbd709eaaf03ae08aec514999c017662`), same as <https://github.com/ian-small/Chloe.jl> |
| licence | MIT (Zenodo record) |
| check | SHA-256 of the archive: `134c6d3584b88db5a653003eccfd3242afe574083c0023708f97835c66747a63` |
| base image | `julia:1.10.14-bookworm`, by digest |
| dependencies | [`Manifest.toml`](chloe/Manifest.toml), resolved with Julia 1.10.14 on 2026-12-10 (upstream ships none) |
| references | `chloe_references` v1.0.1, pinned by SHA-256 in Chloë's `Artifacts.toml`, downloaded at build time |
| usage | `chloe annotate --no-transform -o OUT_DIR FASTA` (GFF3; `--gbk` adds GenBank) |

[`chloe.patch`](chloe/chloe.patch): feature IDs were random UUIDs, the
only difference between runs; they now come from a generator seeded
with 0, so the same input gives the same IDs (`Random` is added to
`Project.toml` for it). The `LOCUS` date uses `SOURCE_DATE_EPOCH` when
set.
