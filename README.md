# nf-plastnupt

A [Nextflow](https://www.nextflow.io/) workflow that assembles, polishes
and annotates plant plastomes (chloroplast genomes) from whole-genome
sequencing reads (Oxford Nanopore, PacBio HiFi and CLR, Illumina), and
keeps reads from nuclear copies of plastid DNA (NUPTs) out of the
consensus.

> **Status: release 0.1.0 (2026-12-13), see [`CHANGELOG.md`](CHANGELOG.md).**
> The long-read path (Nanopore, PacBio HiFi and CLR) is complete:
> assembly, polishing, standard orientation, read classification, NUPT
> report, isomer support, annotation and summaries. Illumina samples get
> the same, except the NUPT report and isomer support, which need long
> reads. The specification is
> [`SPECIFICATIONS.md`](SPECIFICATIONS.md); the design decisions are in
> [`DECISIONS.md`](DECISIONS.md).

Animal mitogenomes and NUMTs are handled by the sibling workflow
[nf-mitonumt](https://github.com/frederic-mahe/nf-mitonumt).


## Install

- [Nextflow](https://www.nextflow.io/) 25.10 or later (Java 17+); 26.10 or
  later recommended: with the local executor, 25.10 and 26.04 may
  occasionally stop launching tasks and wait forever with nothing
  running (a Nextflow bug); stop the run and restart it with `-resume`
- one of Docker, Podman, Apptainer/Singularity (each step runs in its own
  pinned image), or conda/mamba (each step gets its own pinned
  environment). Chloë, the annotator, has no conda package: under
  `-profile conda` the Chloë annotation and the GenBank file are skipped,
  with a warning, and tRNAscan-SE still runs

```bash
git clone https://github.com/frederic-mahe/nf-plastnupt.git
cd nf-plastnupt
nextflow run main.nf --help
```


## Demo

Two synthetic samples simulated from the *Arabidopsis thaliana* RefSeq
plastome (NC_000932.1, both isomers), mixed with a nuclear-like
background that carries three NUPT-like insertions: Nanopore reads
(`thaliana_demo`) and paired Illumina reads (`thaliana_demo_illumina`).
The reads, and the GetOrganelle database the Illumina sample needs, are
built locally, once, with [badread](https://github.com/rrwick/Badread)
0.4.2 and [wgsim](https://github.com/lh3/wgsim) 0.3.1-r13 (bioconda
`wgsim=1.0`; other versions draw different reads), GetOrganelle 1.7.7.1's
`get_organelle_config.py` (the database is downloaded once, 77 MB),
`python3` and `gzip`:

```bash
bash assets/demo/make_demo.sh
nextflow run main.nf -profile demo,apptainer
```

Results go to `demo_results/`. The run takes a few minutes on 4 CPUs.


## Run

```bash
nextflow run main.nf -profile apptainer \
    --input samplesheet.csv --outdir results
```

### Samplesheet

CSV or TSV:

```
sample,biosample,platform,reads_1,reads_2
plant1,SAMN0001,ont,reads/plant1.fastq.gz,
plant2,SAMN0002,pacbio_hifi,reads/plant2_hifi.fastq.gz,
plant2,SAMN0002,illumina,reads/plant2_R1.fastq.gz,reads/plant2_R2.fastq.gz
```

| Column | |
|---|---|
| `sample` | letters, digits, `_`, `.`, `-`; starts with a letter or digit |
| `biosample` | the specimen; required to combine two rows (see below) |
| `platform` | `ont`, `pacbio_clr`, `pacbio_hifi` or `illumina` |
| `reads_1` | reads (FASTQ, gzipped or not); relative paths resolve against the samplesheet's directory |
| `reads_2` | second mate of paired Illumina reads; empty otherwise |

A sample normally has one row. A sample with one long-read row and one
short-read row from the **same biosample** is assembled from its long
reads, then polished with its short reads too. Rows whose biosample
differs are refused unless `--force_combine` is given.

Per platform (`conf/platforms.config`):

| Platform | Read filter | Assembler | Polisher |
|---|---|---|---|
| `ont` | chopper (quality, length) | Flye | Medaka |
| `pacbio_hifi` | none | Flye | none |
| `pacbio_clr` | length | Flye | Racon, two rounds |
| `illumina` | none | GetOrganelle | Polypolish, then pypolca |

### Main options

| Option | Default | |
|---|---|---|
| `--seed` | 1 | seed given to every tool that takes one |
| `--flye_deterministic` | true | Flye `--deterministic` |
| `--plastome_size` | 160000 | expected plastome length (bp), used for subsampling and to break ties between candidates |
| `--plastome_min_length`, `--plastome_max_length` | 100000, 250000 | length bounds of a candidate plastome |
| `--ir_min_length` | 1000 | shortest inverted repeat; below it a plastome is IR-less |
| `--min_read_quality`, `--min_read_length` | 10, 1000 | Nanopore read filter (chopper); PacBio CLR reads are filtered on length only |
| `--bait_nucleotides` | shipped bait | FASTA of related plastomes that recruit the plastid reads (the shipped set is `assets/baits/plastomes.fasta.gz`, built by `assets/baits/build_baits.py`) |
| `--target_coverage` | 100 | coverage the reads are subsampled to before assembly and polishing |
| `--nupt_min_flank`, `--nupt_min_plastid` | 500, 500 | a NUPT-like read has an uncovered end this long and this many plastid bases |
| `--nupt_cluster_distance` | 100 | junctions this close form one candidate insertion end |
| `--iso_min_anchor` | 1000 | bases a read needs on each side of an IR copy to support an isomer |
| `--getorganelle_db` | none | GetOrganelle database directory; required when the samplesheet has an Illumina sample (see below) |
| `--getorganelle_coverage` | 500 | GetOrganelle `--reduce-reads-for-coverage` (at least 10) |
| `--skip_annotation` | false | no Chloë, no tRNAscan-SE, no GenBank file |
| `--assemblers`, `--polisher`, `--mapping_preset`, `--plastid_min_identity` | per platform | override the per-platform settings, for every sample of the run; the run stops at startup if a value does not suit a platform in the samplesheet |
| `--publish_mode` | copy | or `link`, `symlink`, `rellink` |
| `--max_cpus`, `--max_memory`, `--max_time` | this machine | ceiling on any single step |

`nextflow run main.nf --help` lists every option. Reruns with the same
seed give byte-identical results, whatever the number of CPUs (the
GenBank file's date line aside, when the runs are on different days, and
GetOrganelle's log and the read counts in its graph file, which vary
from run to run while its sequences do not).

### GetOrganelle database

Illumina samples are assembled by GetOrganelle 1.7.7.1, which needs its
plastid and mitochondrial databases (the latter to flag mitochondrial
contigs). Build them once, with the GetOrganelle the pipeline runs (a
database built by another version, or another BLAST, may be unreadable;
the run stops at startup on one written by a BLAST newer than
GetOrganelle's 2.5.0), and pass the directory with `--getorganelle_db`:

```bash
# with the pipeline's image
apptainer exec docker://quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0 \
    get_organelle_config.py -a embplant_pt,embplant_mt --use-version 0.0.1 \
    --config-dir getorganelle_db
# or with conda
conda create -n getorganelle -c conda-forge -c bioconda getorganelle=1.7.7.1
conda run -n getorganelle get_organelle_config.py -a embplant_pt,embplant_mt \
    --use-version 0.0.1 --config-dir getorganelle_db
```

### Profiles

`docker`, `podman`, `apptainer`, `singularity`, `conda` pick how tools are
provided. `slurm` and the site profiles `abims`, `genotoul`, `ifb_core`,
`meso`, `saga` submit to a cluster; combine with an engine:
`-profile abims,apptainer`.


## Outputs

```
results/
├── <sample>/
│   ├── <sample>.plastome.fa       final plastome, in standard orientation:
│   │                              LSC, IRb, SSC, IRa, starting at the LSC
│   ├── <sample>.plastome.gbk      GenBank file built from Chloë's annotation
│   ├── <sample>.summary.tsv       one-row summary: length, layout and region
│   │                              lengths, IR differences, read classes,
│   │                              depth (mean, median, minimum), NUPT
│   │                              junctions and candidates, isomer support,
│   │                              gene counts
│   ├── annotation/
│   │   ├── chloe/                 Chloë GFF3
│   │   └── trnascan/              tRNAscan-SE (organellar mode)
│   ├── qc/                        read statistics (raw, filtered, recruited),
│   │                              recruited read IDs, recruitment counts;
│   │                              Illumina: raw statistics per read file
│   ├── assembly/                  assembly graph and its layout per
│   │                              assembler (Illumina: GetOrganelle's graph,
│   │                              paths and log); candidates.tsv: every
│   │                              candidate circle and the one selected
│   ├── layout/                    lengths and junctions of the four regions,
│   │                              IR differences, orientation markers
│   ├── polish/                    draft read classes (the polishing reads;
│   │                              long reads only), differences between the
│   │                              IR copies before they were made identical
│   ├── reads/                     every filtered read classified against the
│   │                              final plastome: plastid, NUPT_like,
│   │                              low_identity, partial, unmapped
│   ├── nupt/                      NUPT junction reads, and the candidate
│   │                              insertion ends they cluster into (long
│   │                              reads only)
│   ├── isomers/                   reads spanning each IR copy, per isomer
│   │                              (long reads only)
│   └── partial/                   only when no candidate plastome was found
│                                  (the sample fails); Illumina: every path
│                                  GetOrganelle wrote
└── pipeline_info/
    ├── params.json                parameters used, per-platform values included
    ├── summary.tsv                the samples' summary rows, together; a
    │                              failed sample has status `failed`
    ├── software_versions.yml      every tool that ran, by step
    ├── execution_report.html
    ├── execution_timeline.html
    ├── execution_trace.txt
    └── pipeline_dag.html
```

An Illumina sample's summary leaves the NUPT and isomer columns empty;
its `filtered_reads` counts the reads of both files.


## Licence

GPL-3.0; see [`LICENSE`](LICENSE).
