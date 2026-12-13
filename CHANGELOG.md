# Changelog

All notable changes to nf-plastnupt are listed here. Versions follow
[semantic versioning](https://semver.org/); the format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).


## [0.1.0] - 2026-12-13

First release (milestones M0 to M3). The identifiers in brackets are
those of [`SPECIFICATIONS.md`](SPECIFICATIONS.md);
[`tests/COVERAGE.md`](tests/COVERAGE.md) maps each to its tests.

### Workflow

- One samplesheet for Nanopore, PacBio HiFi, PacBio CLR and Illumina
  samples; a long-read sample may also give short reads of the same
  biosample (`SS`).
- Per-platform settings (path, read filter, mapping preset, assemblers,
  polisher) in `conf/platforms.config` (`PLT`).
- Strict parameters, checked at startup (`PRM`).
- A failing sample does not stop the others: it gets a `failed` row in
  the run summary and, when an assembly was reached, a `partial/`
  directory; the run exits non-zero (`WF`, `ASM-03`, `RPT-02`).
- Reproducible: one `--seed` passed to every seeded tool, Flye in
  deterministic mode, thread-dependent outputs sorted before use
  (`RPR`).
- One pinned environment and container per module, Docker, Podman,
  Apptainer/Singularity and conda profiles, cluster profiles from
  nf-mitonumt (`ENV`, `CLU`); provenance in `pipeline_info/` (`PRV`).

### Long reads (Nanopore, PacBio HiFi and CLR)

- Read QC: chopper for Nanopore, length only for CLR, nanoq statistics
  (`QC`).
- Plastid read recruitment with nucleotide bait plastomes (shipped list,
  `--bait_nucleotides` to override), subsampling to a target coverage
  with rasusa (`RCR`, `SUB`).
- Assembly with Flye; the plastome is chosen from the assembly graph's
  components, laid out as LSC, IR, SSC (from the graph or from the
  sequence) or accepted as IR-less (`ASM`, `LAY`).
- Every read classified against both isomers of the plastome as
  `plastid`, `NUPT_like` or low identity; only `plastid` reads polish:
  Medaka for Nanopore, two Racon rounds for CLR, none for HiFi;
  long+short samples are then polished with Polypolish and pypolca
  (`CLS`, `POL`).
- IR copies made identical (IRb kept, differences reported) and standard
  orientation: *psbA* strand, SSC oriented by *ycf1* then *ndhF*
  (`POL-03`, `ORI`).
- NUPT report: junction reads and candidate insertions, with flank
  depth; the plastome is never edited from it (`NPT`).
- Reads spanning each IR for the two isomers (`ISO`).

### Illumina

- GetOrganelle assembly (database built by the user or by the demo
  script), Polypolish and pypolca polishing with the reads GetOrganelle
  recruited, then the same IR, orientation, classification, depth,
  annotation and summary steps as long reads; no NUPT report nor isomer
  support (`SRP`).

### Annotation and reports

- Chloë annotation (container only: skipped under `-profile conda`),
  tRNAscan-SE in organellar mode, and a GenBank file built from Chloë's
  GFF3 (`ANN`).
- Per-sample summary (layout, read classes, NUPT, isomers, depth,
  annotation) and a run summary (`RPT`).

### Demo and tests

- A synthetic demo built from the *Arabidopsis thaliana* plastome
  (NC_000932.1): one Nanopore and one Illumina sample, with simulated
  NUPT insertions (`assets/demo/make_demo.sh`, `-profile demo`; `DEM`).
- A tool-free `-stub-run` check of the whole graph (`STB`) and a test
  suite per layer (`tests/run_all.sh`).

### Not in this release

- Curation reports (homopolymers, frame check with code 11; `CUR`) are
  designed but not specified yet.
- `PRV-03` (execution report, timeline, trace and DAG) is implemented
  but has no test yet.
- GitHub CI runs on the latest stable Nextflow only; 25.10 is checked
  locally (D30).
