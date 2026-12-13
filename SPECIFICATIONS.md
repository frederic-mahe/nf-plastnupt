# Testable specifications for nf-plastnupt

> **Draft, 2026-12-09 — milestone M0 only, awaiting the developer's
> review.** Adapted from nf-mitonumt's M0 specifications (its commit
> 689fcbf). The families of the later milestones are reserved below with
> a design sketch; they get their IDs when their milestone starts. Open
> questions are in [`DECISIONS.md`](DECISIONS.md).

This document lists the observable behaviours of the pipeline that are
worth pinning down with automated tests. It is **authoritative**: a
behaviour that is not written here is not promised, and a behaviour
written here without a test shows as such in
[`tests/COVERAGE.md`](tests/COVERAGE.md). Open questions that block an ID
are in [`DECISIONS.md`](DECISIONS.md).


## Spec IDs

IDs are `FAM-NN`. A sub-case gets a letter (`SS-03a`) that lives only in
the tests. A struck-through ID is retired and never reused. IDs are local
to this repository (nf-mitonumt has its own).

| Family | Area | Milestone |
| ------ | ---- | --------- |
| `WF`  | top-level workflow (`main.nf`), `--help`, compilation | M0 |
| `SS`  | samplesheet parsing and validation (`bin/parse_samplesheet.py`) | M0 |
| `PRM` | parameter surface (strict validation, defaults) | M0 |
| `PLT` | platform dispatch (`conf/platforms.config`) | M0 |
| `RPR` | reproducibility: seeds, deterministic modes, output order | M0 |
| `ENV` | per-module environments and pins | M0 |
| `PRV` | provenance (`pipeline_info/`) | M0 |
| `OUT` | output layout | M0 |
| `CLU` | cluster and container profiles | M0 |
| `STB` | tool-free stub run | M0 |
| `DEM` | demo profile and dataset | M0 |
| `QC`  | read QC and filtering | M1 |
| `RCR` | plastid read recruitment (baits) | M1 |
| `SUB` | subsampling the recruited reads to a target coverage | M1 |
| `ASM` | assembly and choice of the draft | M1 |
| `LAY` | plastome layout: LSC, IR, SSC, junctions; writing the circle | M1 |
| `CLS` | read classification against the plastome (plastid, NUPT-like, low identity) | M1 |
| `POL` | polishing with the plastid reads; IR copies kept identical | M1 |
| `ORI` | standard orientation (start, strand, SSC orientation) | M1 |
| `NPT` | NUPT junction reads and candidate insertions | M1 |
| `ISO` | support for the two IR/SSC isomers | M1 |
| `ANN` | annotation | M2 |
| `RPT` | per-sample summary and run summary | M2 |
| `SRP` | short reads: Illumina path, long+short samples | M3 |
| `CUR` | curation reports (homopolymers, frame check with code 11) | M3 |
| `OBS` | observations — ambiguities, not assertable behaviours | – |

Status vocabulary (in `tests/COVERAGE.md`): `done`, `red`, `TODO`,
`n/a`, `blocked`.


## Ground rules

- **Out of scope.** Third-party tools (assemblers, polishers, aligners,
  annotators…) have their own test suites. We do **not** assert their
  biological output (exact consensus, exact annotation). We assert that
  the pipeline invokes them with the documented options and consumes
  their outputs correctly.
- **What we lock in.** Wiring (which processes run for which input),
  command lines (options, seeds), structural properties of outputs,
  and byte-level checks on files produced by our own `bin/` scripts.
- **Determinism.** Where a tool is deterministic for a fixed seed and
  thread count, the pipeline output must be byte-identical across runs
  (`RPR-05`). Where it is not, tests assert invariants and the tool is
  listed in `RPR-06`.
- **Scope.** Plant plastomes and the NUPTs seen in the reads. Plant
  mitochondria, nuclear assembly and species placement are out of scope
  (developer, 2026-12-09).


## 1. Top-level workflow (`main.nf`)

| ID    | Specification |
| ----- | ------------- |
| WF-01 | `nextflow run main.nf --help` exits 0 and prints the usage block, without requiring `--input`. |
| WF-02 | `main.nf` compiles on every Nextflow release `manifest.nextflowVersion` admits, including the strict parser of the latest stable (CI: latest stable; the oldest supported, locally before a push, D30). |
| WF-03 | Startup validation aborts before any process runs, with one aggregated `Parameter validation failed` report listing every problem (samplesheet, parameters, missing files). |
| WF-04 | The workflow exits 0 on the happy path and non-zero on any process failure. |
| WF-05 | Each sample is processed independently: a failure in one sample does not alter another sample's published outputs. |


## 2. Samplesheet (`--input`, `bin/parse_samplesheet.py`)

Columns: `sample, biosample, platform, reads_1, reads_2` (`reads_2` only
for paired short reads). No `genetic_code` column: plastids use
translation table 11 (D04).

| ID    | Specification |
| ----- | ------------- |
| SS-01 | CSV and TSV are accepted (detected from the header); a header with missing required columns or unknown columns is rejected, naming the column. |
| SS-02 | `platform` is one of `ont`, `pacbio_clr`, `pacbio_hifi`, `illumina`; any other value is rejected, naming the row. |
| SS-03 | `sample` matches `^[A-Za-z0-9][A-Za-z0-9_.-]*$` (it becomes a file name prefix); duplicates are allowed only as described in SS-05. |
| SS-04 | `reads_1` must exist; `reads_2` is optional for `illumina` (single-end allowed) and must exist when given; it is forbidden for long-read platforms. Relative paths resolve against the samplesheet's directory. |
| SS-05 | A sample has at most one long-read row and at most one short-read row. Two rows with the same `sample` (one long, one short) make a long+short sample (`SRP`, M3). |
| SS-06 | **Biosample guard.** Two rows combined under one `sample` must carry the same non-empty `biosample`; otherwise startup fails, unless `--force_combine` is set, in which case a warning names the sample. |
| SS-07 | The parser's normalised output (one row per sample, platform-resolved) is byte-identical for the same input (column order, row order = input order). |


## 3. Parameter surface

| ID     | Specification |
| ------ | ------------- |
| PRM-01 | An undeclared parameter aborts at startup, with the nearest declared name suggested when close enough; every undeclared parameter is listed. |
| PRM-02 | The list of known parameters matches the parameters declared in `nextflow.config` and `conf/*.config`, in both directions (drift guard). |
| PRM-03 | Every parameter `main.nf` reads has a default in `nextflow.config`; a default run emits no `Access to undefined parameter` warning. |
| PRM-04 | Booleans given on the command line as strings (`'true'`/`'false'`) are coerced; any other value is rejected. |
| PRM-05 | `--outdir` is required. |
| PRM-06 | A path option given without a value (`--input`, `--outdir`, and every later path option) is reported at startup as needing a value, on every supported Nextflow version (25.10 passes it as `true`, 26.x as the string `"true"`). |
| PRM-07 | `--plastome_size` (expected plastome length in bp, used for subsampling, SUB) is a positive integer, default 160,000 (D12); anything else is rejected at startup. |


## 4. Platform dispatch (`conf/platforms.config`)

| ID     | Specification |
| ------ | ------------- |
| PLT-01 | Every platform in SS-02 has a complete entry in `conf/platforms.config`: read-mapping preset, classification identity cut-off, assembler list, polisher. A missing key fails a config test, not a run. |
| PLT-02 | The per-platform values are overridable from the command line (`--assemblers`, `--plastid_min_identity`, …); the override applies to all samples of that run and is recorded in `params.json`. An `--assemblers`, `--polisher` or `--mapping_preset` override must be in the `suitable` lists of every platform present in the samplesheet; otherwise startup fails, naming the platform, its samples and the suitable values (nf-mitonumt's D12). |
| PLT-03 | Under `-stub-run`, each platform drives exactly the processes its entry names (checked per platform with a one-row samplesheet). |
| PLT-04 | An assembler name not implemented by a module is rejected at startup, listing the valid names. |


## 5. Reproducibility

| ID     | Specification |
| ------ | ------------- |
| RPR-01 | `--seed` is a non-negative integer, default `1`; anything else is rejected at startup. |
| RPR-02 | **Seed propagation.** Under `-stub-run --seed 42`, the `.command.sh` of every process wrapping a seeded tool contains that tool's seed option set to 42. The list of seeded processes is maintained in the test and must grow with every new seeded module. |
| RPR-03 | Flye runs with `--deterministic` by default; `--flye_deterministic false` removes it. |
| RPR-04 | Outputs whose record order depends on the thread count (minimap2 PAF/SAM, DIAMOND tabular) are sorted before any of our scripts consume them. |
| RPR-05 | Two runs of `-profile demo` with the same seed produce byte-identical final plastome FASTA and annotation files (checksums compared). |
| RPR-06 | Tools that remain non-deterministic at fixed seed and threads are listed in `OBS` with the evidence; for each, the README states how to pin its thread count. |
| RPR-07 | The seed used is written to `pipeline_info/params.json` and to the run summary printed at startup. |
| RPR-08 | `-resume` reruns a task whose command line changed: each module builds its command in an `ext` closure (`ext command: { …_command(…) }`, used as `${task.ext.command}` in `script:` and `stub:`), which the task hash covers. |


## 6. Environments

| ID     | Specification |
| ------ | ------------- |
| ENV-01 | Every module that runs an external tool declares its own environment file with exact version pins (`name=X.Y.Z`); no unpinned or range dependency. A tool with no conda package (Chloë, D05, D22) is the exception: its module has no environment file and declares an image pinned by digest. |
| ENV-02 | medaka and the annotator (D05) each live in an environment that contains no other assembler/aligner. |
| ENV-03 | The tool versions installed by CI equal the module pins (drift guard). |


## 7. Provenance

| ID     | Specification |
| ------ | ------------- |
| PRV-01 | `pipeline_info/software_versions.yml` lists every tool that ran, with its version, grouped by process. |
| PRV-02 | `pipeline_info/params.json` holds the resolved parameters, including per-platform values after overrides and the seed. |
| PRV-03 | Execution report, timeline, trace and DAG are written under `pipeline_info/`, also under `-profile demo`. |


## 8. Output layout

| ID     | Specification |
| ------ | ------------- |
| OUT-01 | All results land under `--outdir`; nothing is written beside the input reads. |
| OUT-02 | Per-sample results sit in `<outdir>/<sample>/` with fixed sub-directories (OUT-04); the final plastome is `<outdir>/<sample>/<sample>.plastome.fa`. |
| OUT-03 | `--publish_mode` accepts `copy`, `link`, `symlink`, `rellink`; default `copy`. |


## 9. Profiles

| ID     | Specification |
| ------ | ------------- |
| CLU-01 | `-profile docker`, `podman`, `apptainer`, `singularity` and `conda` each resolve (`nextflow config -flat`) with exactly one engine enabled. |
| CLU-02 | The cluster profiles copied from nf-mitonumt resolve on the oldest supported and the latest Nextflow, and keep the engine profile's settings when combined (`-profile <cluster>,apptainer`). |


## 10. Stub run and demo

| ID     | Specification |
| ------ | ------------- |
| STB-01 | Every process that invokes an external tool declares a `stub:`. Exempt: pure standard-library Python processes, which run for real. |
| STB-02 | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shadowed by a stub that exits 1 (reads not built: the check gives the demo samplesheet a placeholder read file in its sandbox). |
| STB-03 | No process reaches a real tool, checked independently of the exit status. |
| STB-04 | The declared outputs are published under the stub run (structure only). |
| STB-05 | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-run`, exercising every platform branch. |
| DEM-01 | From a fresh clone, `bash assets/demo/make_demo.sh` then `nextflow run main.nf -profile demo,<engine>` (no other flag) runs and publishes into `demo_results/`. |
| DEM-02 | The demo dataset is synthetic and built by `assets/demo/make_demo.sh` with a fixed seed (badread, pinned); the reads are not committed (15 MB, developer, 2026-12-10): the script, its inputs, the samplesheet, the insertion table and the reads' MD5 are. The data: simulated long reads from a public plastome, a nuclear-like background, and NUPT-like reads (a plastid segment joined to nuclear-like sequence). Seed plastome and read platform: D03; read numbers, isomers and insertions: D20. |
| DEM-03 | Re-running `make_demo.sh` reproduces the committed files byte for byte, and reads whose MD5 is the committed `ont_reads.fastq.gz.md5`. |
| DEM-04 | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. |
| DEM-05 | On the demo, the NUPT-like reads are excluded from polishing and listed in the NUPT report (structural check on the read tables, not on the consensus). |


## 11. Out of scope (will not be tested)

- The biological correctness of assemblers, polishers and annotators.
- Real cluster submission and real container builds (config resolution
  only; manual smoke test at the adopting site).
- Acceptance on large real datasets: `tests/acceptance/`, run by hand,
  never in CI.


## 12. M1 — long-read path (accepted 2026-12-09)

> **Reviewed by the developer on 2026-12-09.** Built on D02 (ONT
> and HiFi), D06 (selection), D07 (*ycf1*, then *ndhF*), D08, D09
> (reads only), D10, D11 (nucleotide bait) and D12. Choices the
> resolved decisions leave open are settled in D14–D20 in
> [`DECISIONS.md`](DECISIONS.md). No test or code exists for these IDs
> yet.

Per sample on the long-read path: filter the reads (QC) → recruit
plastid reads with the bait (RCR) → subsample them (SUB) → assemble
(ASM) → lay the plastome out from each assembly graph and select one
candidate (LAY, ASM) → classify every filtered read against the draft
(CLS) → polish with the plastid reads (POL) → make the IR copies
identical (POL) → orient (ORI) → classify again against the final
plastome (CLS) → NUPT report (NPT) and isomer support (ISO).

### 12.1 Platform paths

| ID     | Specification |
| ------ | ------------- |
| PLT-05 | Each platform entry gains `path` (`long` or `short`) and `filter` (`chopper`, `length` or `none`); an unknown value fails a config test (PLT-01) and startup. ONT: `long`, `chopper`; PacBio HiFi: `long`, `none`; PacBio CLR: `long`, `length` (D18); Illumina: `short`, `none`. A `short` sample takes the Illumina path (SRP-01, M3), which replaced the M0 steps (D13). |

### 12.2 Read QC and filtering

| ID    | Specification |
| ----- | ------------- |
| QC-01 | Reads of a platform whose `filter` is `chopper` are filtered with `chopper -q <min_read_quality> -l <min_read_length>`; defaults 10 and 1,000 (D14). No maximum length. |
| QC-02 | Reads of a platform whose `filter` is `length` are filtered with `seqkit seq -j 1 -m <min_read_length>`, length only (D18). With `none`, the reads go on as given. |
| QC-03 | `nanoq` statistics (reads, bases, N50, mean quality) of the reads before and after filtering are published in `<outdir>/<sample>/qc/` (`<sample>.raw.nanoq.txt`, `<sample>.filtered.nanoq.txt`); with `filter: none`, only the first. The statistics of the recruited reads (`<sample>.recruited.nanoq.txt`) give the coverage of SUB-01. |
| QC-04 | `--min_read_quality` is a non-negative number and `--min_read_length` a positive integer; anything else fails at startup. |

### 12.3 Recruitment

| ID     | Specification |
| ------ | ------------- |
| RCR-01 | The filtered reads are mapped with `minimap2 -c -x <mapping_preset> --secondary=no` to the bait plastomes: `assets/baits/plastomes.fasta.gz` by default, `--bait_nucleotides <fasta>` to override (D11). The PAF is sorted before use (RPR-04). |
| RCR-02 | `bin/filter_bait_hits.py` keeps a read when one of its hits covers at least `--bait_min_aligned_fraction` of the read ((qend − qstart) / qlen) at `--bait_min_identity` or more (matches / block length); defaults 0.5 and 0.7 (D14). Its output, the recruited read IDs, is sorted and unique, byte-identical whatever the order of the PAF lines; `<sample>.recruitment.tsv` (reads in, reads hit, reads kept) is published in `qc/`. |
| RCR-03 | The shipped bait is built by `assets/baits/build_baits.py` from the committed `assets/baits/accessions.tsv` (accession, species, lineage, IR present), in list order, one record per accession, headers `>ACCESSION species`; the same GenBank records give the marker proteins `assets/baits/markers.faa` (psbA, ycf1, ndhF where annotated; headers `>ACCESSION\|gene`). A test checks both files against the list. Accession list: D19. |
| RCR-04 | `--bait_nucleotides` must exist when given; the two cut-offs are numbers in (0, 1]; anything else fails at startup. |
| RCR-05 | A sample with no recruited read fails (`ERROR: <sample>: no read recruited by the bait`); the other samples go on and the run exits non-zero (WF-04, WF-05). |

### 12.4 Subsampling

| ID     | Specification |
| ------ | ------------- |
| SUB-01 | The recruited reads are subsampled with `rasusa reads --coverage <target_coverage> --genome-size <plastome_size> --seed <seed>` before assembly (D12). When they hold less than the target, all of them go on, with a warning naming the sample and the coverage reached. |
| SUB-02 | `--target_coverage` is a positive integer (default 100); anything else fails at startup. |
| SUB-03 | The polishing reads (POL-01) are subsampled the same way, with the same seed. |

### 12.5 Assembly and selection

| ID     | Specification |
| ------ | ------------- |
| ASM-01 | On the long-read path the platform's assemblers run on the subsampled reads. M1: Flye only, for ONT and HiFi (D15). Flye's `assembly_graph.gfa` is an output of the module beside its FASTA. |
| ASM-02 | **Selection** (D06). Each assembler's graph is laid out (LAY-01..LAY-03); the candidate circles are pooled, mapped with `minimap2 -x asm20` to the bait plastomes (PAF sorted) and `bin/select_plastome.py` keeps one: a tripartite layout (LSC, IR, SSC) first, then an IR-less one (LAY-05), then the higher bait coverage (the largest fraction of one bait plastome covered by the candidate's alignments), then the length closer to `--plastome_size`, then assembler order, then name. `<outdir>/<sample>/assembly/<sample>.candidates.tsv` lists every candidate (assembler, component, layout, length, bait accession, bait coverage, selected). The draft is named after the sample (a candidate name's colon is read as a region by medaka). |
| ASM-03 | **Partial result** (D08). With no candidate, the sample fails (WF-04, WF-05) and `<outdir>/<sample>/partial/` holds the graph segments of every assembler (`<sample>.partial.fasta`, named `ASSEMBLER:SEGMENT`) and a table per segment (length, depth, links). |
| ASM-04 | When one of several assemblers fails, it is left out with a warning naming the sample; when all fail, the sample fails (WF-05). |

### 12.6 Layout

| ID     | Specification |
| ------ | ------------- |
| LAY-01 | `bin/plastome_layout.py` reads an assembly graph (GFA: segments with a depth tag, links) one connected component at a time. A component is **tripartite** when it has one segment R linked at both ends to two segments A and B, each linked only to R, and depth(R) / mean depth(A, B) lies in [1.5, 2.5]: R is the IR, the longer of A and B the LSC, the other the SSC. |
| LAY-02 | A component made of one circular segment (a link from the segment to itself, or Flye's circular mark) is laid out from its sequence (LAY-03). Any other component is not a candidate. A component is a candidate only when its plastome length (IR counted twice) lies in [`--plastome_min_length`, `--plastome_max_length`] (defaults 100,000 and 250,000, D14). |
| LAY-03 | **IR from the sequence.** The sequence is mapped to itself with `minimap2 -c --cs -x asm5 -P` (`-P` keeps every chain: otherwise a secondary hit is reported only at 0.8 of the primary's score, and the full-length self hit hides the IR pair; no `-X`, which would drop every hit of a sequence on itself; the forward-strand self hit is ignored); `bin/find_inverted_repeat.py` takes the longest reverse-strand alignment at least `--ir_min_length` long (default 1,000, D14) as the IR pair, and the two regions between them as LSC (the longer) and SSC. |
| LAY-04 | The candidate is written as the circle LSC–IRb–SSC–IRa (IRa the reverse complement of IRb), starting at the middle of the LSC, so that no junction or IR lies at a sequence end during polishing; ORI moves the start (ORI-02). |
| LAY-05 | A sequence with no IR of `--ir_min_length` is accepted as **IR-less** (D08): the whole circle is the LSC, the layout table says `ir: none`, and the sample goes on. |
| LAY-06 | `<outdir>/<sample>/layout/<sample>.layout.tsv` gives the final plastome's layout: length, LSC, IR and SSC lengths, the four junctions (JLB, JSB, JSA, JLA; 1-based positions on the published sequence), the IR source (`graph`, `sequence`, `none`) and the IR differences before synchronisation (POL-03). |
| LAY-07 | `--plastome_min_length` ≤ `--plastome_max_length`, both positive integers; `--ir_min_length` a positive integer; anything else fails at startup. |

### 12.7 Read classification

| ID     | Specification |
| ------ | ------------- |
| CLS-01 | Every filtered read (QC, not only the recruited ones) is mapped with `minimap2 -c -x <mapping_preset> --secondary=no` to both isomers of the plastome, each written twice end to end (`bin/make_isomers.py`; ISO-01), so reads from either isomer and across the sequence ends align whole (D21); the draft's isomers come from the selected candidate's IR coordinates (LAY-03). An IR-less plastome has no isomer: the reads are mapped to the plastome written twice (`bin/double_sequence.py`). The PAF is sorted (RPR-04). |
| CLS-02 | `bin/classify_reads.py`: per read, identity = matches / block length of the primary hit with the most matches; covered = the read bases covered by any of its hits (primary or supplementary). In this order: **`NUPT_like`** when an end of the read of at least `--nupt_min_flank` (default 500, D14) is not covered and at least `--nupt_min_plastid` bases are (default 500); **`plastid`** when identity ≥ the platform's `plastid_min_identity` and covered / length ≥ `--plastid_min_aligned_fraction` (default 0.9, D14); **`low_identity`** when the fraction passes and the identity fails; **`partial`** otherwise. A read absent from the PAF is not classified (it is counted as unmapped). The target of that primary hit is the read's isomer: only the read's hits on it count as covered (D21). |
| CLS-03 | The table `<sample>.read_classes.tsv` (read, length, covered_bp, covered_fraction, matches, identity, left_uncovered, right_uncovered, class) is sorted by read; the same PAF lines in any order give byte-identical output. |
| CLS-04 | Classification runs twice: against the draft (it chooses the polishing reads, POL-01; table in `polish/`) and against the final plastome (published in `<outdir>/<sample>/reads/`, the input of NPT and ISO), with a count per class and unmapped in `<sample>.read_class_counts.tsv`. |
| CLS-05 | `--plastid_min_aligned_fraction` is a number in (0, 1]; `--nupt_min_flank` and `--nupt_min_plastid` positive integers; anything else fails at startup. |

### 12.8 Polishing

| ID     | Specification |
| ------ | ------------- |
| POL-01 | The polisher of the sample's platform entry (Medaka for ONT, none for HiFi, two Racon rounds for CLR) receives only the `plastid` reads of the draft classification (CLS-04), subsampled (SUB-03) and extracted with `seqkit grep`. |
| POL-02 | With polisher `none`, the draft goes on to POL-03 as is. |
| POL-03 | **IR copies made identical.** On the polished sequence the IR is found again (LAY-03); IRa is replaced by the reverse complement of IRb (D16), and the differences between the copies before the replacement (count, positions on IRb, bases) go to the layout table (LAY-06) and `polish/<sample>.ir_sync.tsv`. When the IR is not found again, the polished sequence goes on unchanged, with a warning. IR-less plastomes skip this step. |
| POL-04 | A long+short sample (SS-05) is polished by its platform's long-read polisher, then with its short reads (bwa-mem2 → Polypolish → pypolca, the steps of the `polypolish_pypolca` polisher), and only then goes to POL-03: both IR copies carry the short-read corrections before IRa is replaced (developer, 2026-12-10). |

### 12.9 Orientation

| ID     | Specification |
| ------ | ------------- |
| ORI-01 | The plastome from POL-03 is searched with `diamond blastx` against the marker proteins (`assets/baits/markers.faa`, RCR-03); the table is sorted before use (RPR-04). |
| ORI-02 | `bin/orient_plastome.py` writes the circle LSC–IRb–SSC–IRa starting at JLA (the first LSC base after IRa). Strand: the best *psbA* hit lies in the first half of the LSC (D17). SSC orientation (D07): the best *ycf1* hit lies in the half of the SSC next to IRa; without a *ycf1* hit, the best *ndhF* hit lies in the half next to IRb; with neither, the SSC stays as assembled and a warning names the sample. |
| ORI-03 | Without a *psbA* hit, the strand stays as assembled, with a warning. An IR-less plastome starts at the first base of the best *psbA* hit on the reverse strand (its 3′ end), or stays as assembled without one. |
| ORI-04 | Orientation only rotates, reverse-complements and reverses the SSC: the output has the input's length, and as a circle equals the input or its other isomer. |
| ORI-05 | The published header is `>SAMPLE length=N layout=LSC:a,IRb:b,SSC:c,IRa:d topology=circular strand=psbA\|none ssc=ycf1\|ndhF\|none`; `layout=none` for an IR-less plastome. |

### 12.10 NUPT report

| ID     | Specification |
| ------ | ------------- |
| NPT-01 | From the final classification (CLS-04), each uncovered end of a `NUPT_like` read gives a junction row in `<outdir>/<sample>/nupt/<sample>.nupt_junctions.tsv`: read, read side (`left`, `right`), breakpoint on the plastome (1-based, folded from the doubled sequence; from the hits on the read's isomer, CLS-02, and given on isomer A: a position in the SSC of isomer B is mirrored and its strand flipped, D21), plastome strand, flank length, identity, `in_ir` (a breakpoint in IRa is also given on IRb), flank depth (NPT-03). Rows sorted by breakpoint, then read. |
| NPT-02 | Junctions on the same strand and side whose breakpoints lie within `--nupt_cluster_distance` (default 100, D14) of each other (single linkage) form a candidate insertion end: `<sample>.nupt_candidates.tsv` (id, breakpoint median, strand, side, reads, median flank length, median flank depth, in_ir), sorted by breakpoint. |
| NPT-03 | **Flank depth** (D10). The flanks are extracted (`bin/extract_flanks.py`), the filtered reads not classified `plastid` are mapped to them (platform preset, PAF sorted), and each flank's depth is the bases aligned to it by reads other than its own, divided by its length. Reads are called `NUPT_like`, never nuclear; the README explains why (mitochondrial flanks, MTPT). |
| NPT-04 | With no `NUPT_like` read, both tables are written with their header only. |
| NPT-05 | `--nupt_cluster_distance` is a non-negative integer; anything else fails at startup. |

### 12.11 Isomers

| ID     | Specification |
| ------ | ------------- |
| ISO-01 | `bin/make_isomers.py` writes the final plastome (isomer A) and the same circle with the SSC reversed (isomer B), each doubled (also the classification target, CLS-01); the `plastid` reads longer than the IR plus twice `--iso_min_anchor` (default 1,000, D14) are mapped to both (platform preset, PAF sorted). A read supports an isomer when one alignment covers an IR copy whole and at least `--iso_min_anchor` bases on each side. |
| ISO-02 | `<outdir>/<sample>/isomers/<sample>.isomers.tsv` has one row per isomer (A, B) with the reads spanning IRb and IRa; `<sample>.isomer_reads.tsv` names each supporting read. An IR-less plastome or no spanning read gives zero counts, not an error. |
| ISO-03 | `--iso_min_anchor` is a positive integer; anything else fails at startup. |

### 12.12 Outputs and demo

| ID     | Specification |
| ------ | ------------- |
| OUT-04 | A long-path sample publishes `qc/`, `assembly/`, `layout/`, `polish/`, `reads/`, `nupt/`, `isomers/` and `<sample>.plastome.fa` under `<outdir>/<sample>/`, plus `annotation/` and `<sample>.plastome.gbk` when annotated (ANN, M2) and `<sample>.summary.tsv` (RPT-01); a failed sample, what it reached, plus `partial/` (ASM-03). No task's `versions.tsv` fragment is published under `<outdir>/<sample>/`: the fragments are gathered in `software_versions.yml` (PRV-01). |
| DEM-06 | On the demo, the layout table's LSC, IR and SSC lengths are each within 1 % of NC_000932.1's, both isomers have spanning reads, and each simulated insertion has a candidate within 100 bp of its two breakpoints (D20). |


## 13. Planned families, M2 and M3 (design sketch, no IDs yet)

Written 2026-12-09 from the design discussion; each family gets its IDs
when its milestone starts.

- **ANN**, **RPT**: specified in §15 (M2).
- **SRP.** Illumina path: specified in §16 (M3). Long+short samples are
  POL-04 (M1).
- **CUR.** Homopolymer table and resolution (ONT) as nf-mitonumt; frame
  check with code 11 and a whitelist of known ACG start codons created
  by RNA editing (e.g. *ndhD*, *psbL*).

## 14. Observations (`OBS`)

Facts about third-party tools that the pipeline works around but cannot
assert (status `n/a` in the coverage table).

| ID     | Observation |
| ------ | ----------- |
| OBS-01 | **No tool of the long-read path is non-deterministic at a fixed seed** (`RPR-06`; 2026-12-10, the demo with the module pins). Three demo runs on 4 CPUs and one on 1 CPU gave byte-identical published files, and identical chopper, rasusa, Flye (`--deterministic`), medaka 2.2.2, minimap2 (sorted PAF) and DIAMOND (sorted table) outputs. Racon 1.5.0, run directly on the demo's draft and polishing reads, gave the same consensus on 4, 4 and 1 threads. Not yet checked: bwa-mem2, Polypolish, pypolca and GetOrganelle (no short-read demo data; `SRP`, M3): see OBS-02. |
| OBS-02 | **No tool of the short-read path changes the plastome at a fixed seed** (`SRP-15`, `RPR-06`; 2026-12-11, the demo's Illumina sample with the module pins). Two runs on 4 CPUs and one on 1 CPU gave byte-identical plastome, layout, read classes, depth and summary, and identical GetOrganelle candidate and recruited reads, bwa-mem2 alignments (the SAM `@PG` line records the thread count), Polypolish and pypolca consensus, and minimap2 `-x sr` (sorted PAF). Two published files vary from run to run, at any thread count: GetOrganelle's log (timestamps) and its graph (`assembly/<sample>.getorganelle.gfa`), whose SPAdes read-count tag (`RC:i:`) differs by a few reads while its sequence and paths are the same. No thread pin helps; the README needs none. |


## 15. M2 — annotation and report (accepted 2026-12-11)

Drafted and implemented while the developer was away (2026-12-10);
accepted 2026-12-11 with D22–D24 resolved (D24 added the depth, RPT-03).

### 15.1 Annotation (`ANN`)

| ID     | Specification |
| ------ | ------------- |
| ANN-01 | Chloë (D05) annotates every final plastome (`<sample>.plastome.fa`, either path): `chloe annotate --no-transform -o . <sample>.plastome.fa` (the plastome is already oriented, ORI), from the image `ghcr.io/frederic-mahe/nf-plastnupt/chloe:0.1.18-1` pinned by digest; the GFF3 is published as `<outdir>/<sample>/annotation/chloe/<sample>.chloe.gff`. |
| ANN-02 | tRNAscan-SE 2 runs in organellar mode (`-O`) on every final plastome, as the second opinion on tRNAs; its table and secondary structures are published in `<outdir>/<sample>/annotation/trnascan/`. |
| ANN-03 | `bin/gff_to_genbank.py` writes `<outdir>/<sample>/<sample>.plastome.gbk` from the final plastome and Chloë's GFF3 (D23): LOCUS in GenBank's fixed columns (the sample, its length, `DNA`, `circular`, `PLN`, the run's start date in UTC); `DEFINITION  <sample> plastome.`; a `source` feature (`/mol_type="genomic DNA"`, `/organelle="plastid:chloroplast"`); every GFF3 feature of type gene, CDS, tRNA, rRNA, intron and repeat_region (other types left out), the lines sharing a type and an ID being one feature whose parts come in transcript order: joined in ascending order (inside `complement(...)` on the minus strand), or, when trans-spliced (parts on both strands, or not monotonic in transcript order), kept in transcript order with each minus part in `complement(...)` and `/trans_splicing`; a part running past the end of the circle split at the origin. Qualifiers: `/gene` (GFF3 `gene` attribute), `/number` on an intron (`.intron.N`), `/product` on tRNA (`trnH-GUG` → `tRNA-His`, `trnfM-CAU` → `tRNA-fMet`) and rRNA (`rrn16` → `16S ribosomal RNA`, also 23S, 4.5S, 5S), `/transl_table=11` on CDS; a repeat_region gets `/rpt_type="inverted"` (name `IR…`) and `/note` with its name instead of `/gene`. Features sorted by start, end, then the order gene, CDS, tRNA, rRNA, intron, repeat_region; locations wrapped after commas within 79 columns; the sequence in lower case under `ORIGIN`, 60 bases per line. A GFF3 feature on another sequence than the plastome is an error. The same inputs and date give the same bytes. |
| ANN-04 | `--skip_annotation` (boolean, default false) runs none of ANN-01..03. Under the `conda` profile without a container engine, Chloë cannot run (no conda package, D05): ANN-01 and ANN-03 are skipped with a startup warning naming the Chloë image, the run summary says so, and ANN-02 runs (D22). With no engine at all, Chloë runs from the host's PATH. |

### 15.2 Report (`RPT`)

| ID     | Specification |
| ------ | ------------- |
| RPT-01 | **Sample summary** (D24). Every sample that reaches a final plastome gets `<outdir>/<sample>/<sample>.summary.tsv`, one row built by `bin/sample_summary.py` from its published files: sample, platform, status (`ok`), length, layout (`tripartite`, `irless`) and the LSC, IR and SSC lengths, IR differences and IR source (layout table, LAY-06), strand and SSC markers, filtered reads (nanoq's `Number of reads`), the final read classes (CLS-04: plastid, NUPT_like, low_identity, partial, unmapped), the depth (RPT-03), NUPT junctions and candidates (NPT-01, NPT-02), reads spanning an IR copy per isomer (ISO-02: IRb plus IRa spanning reads, for A and for B), distinct gene, CDS, tRNA and rRNA names in Chloë's GFF3 (ANN-01) and tRNAscan-SE hits (ANN-02). A column whose input the sample lacks (short path, IR-less, annotation skipped) is empty. |
| RPT-03 | **Depth** (long path, D24). `bin/plastome_depth.py` computes the per-base depth of the final plastome from the final mapping (CLS-01) of the reads classified `plastid` (CLS-04): only the hits on the read's isomer count (D21), positions are folded from the doubled plastome, a position on isomer B is moved to isomer A (mirrored inside the SSC), and a read counts at most once per position. It reports the mean (one decimal), the median (the lower middle value) and the minimum over every plastome position; they are the summary's `mean_depth`, `median_depth` and `min_depth` columns (RPT-01), empty for a short-path sample. |
| RPT-02 | **Run summary.** `bin/run_summary.py` gathers the sample rows, sorted by sample, into `<outdir>/pipeline_info/summary.tsv`; a samplesheet sample without a sample summary (a failed sample, ASM-03, RCR-05) gets a row with status `failed`, its platform, and the other columns empty. The same inputs give the same bytes. |

## 16. M3 — Illumina path (accepted 2026-12-11)

An `illumina` sample (one short-read row; a long+short sample stays on
the long path, POL-04) takes the short path: read statistics →
GetOrganelle → layout → polishing → IR copies made identical →
orientation → final plastome → every read classified against it →
depth, annotation and summary. The steps after the draft are the long
path's (LAY, POL-03, ORI, CLS, RPT-03, ANN, RPT). A short read can
neither span an IR copy (~25 kb) nor show, on its own, where plastid DNA
meets nuclear DNA: the short path has no isomer support (ISO) and no
NUPT report (NPT). Choices: D25–D28 (resolved 2026-12-11).

### 16.1 Path and reads

| ID     | Specification |
| ------ | ------------- |
| SRP-01 | **Path.** A sample whose platform entry has `path: 'short'` (Illumina, PLT-05) runs the steps SRP-02 to SRP-12, replacing the M0 steps (D13): one GetOrganelle run, no consensus between assemblers (`assemblers: ['getorganelle']`, the only `suitable` one). |
| SRP-02 | **Read statistics** (D27). The reads are used as given (`filter: 'none'`). `nanoq` statistics of each read file are published in `<outdir>/<sample>/qc/` (`<sample>.raw_1.nanoq.txt`, and `<sample>.raw_2.nanoq.txt` for paired reads). |

### 16.2 Assembly

| ID     | Specification |
| ------ | ------------- |
| SRP-03 | **GetOrganelle** (D25). `get_organelle_from_reads.py -1 R1 -2 R2` (paired) or `-u R1` (single) `-o getorganelle_out -F embplant_pt -R 15 -k 21,45,65,85,105 -t <cpus> --reduce-reads-for-coverage <getorganelle_coverage> --random-seed <seed>`: the rounds and k-mers are the GetOrganelle documentation's settings for plastomes; it reads only as many reads as that plastome coverage needs. |
| SRP-04 | **Database** (D25). `--getorganelle_db` is a GetOrganelle database directory (holding `SeedDatabase` and `LabelDatabase`, each with `embplant_pt.fasta` and `embplant_mt.fasta`, as `get_organelle_config.py -a embplant_pt,embplant_mt` builds it: GetOrganelle's `-F embplant_pt` also needs the mitochondrial database, to flag mitochondrial contigs, D29); it is required when the samplesheet has an Illumina sample, and must then exist: else startup fails, naming the option. A database whose `LabelDatabase` holds BLAST version 5 files (`*.ndb`, `*.njs`, written by a `makeblastdb` newer than GetOrganelle's BLAST 2.5.0, which cannot read them) is rejected at startup too, the message saying to rebuild it with GetOrganelle's own `get_organelle_config.py`. It is staged into the GetOrganelle task and exported as `GETORG_PATH`. The README tells how to build it with the pipeline's own GetOrganelle environment or image (a database built with another BLAST version may be unreadable). |
| SRP-05 | `--getorganelle_coverage` is an integer of at least 10, default 500 (GetOrganelle's own); anything else fails at startup. |
| SRP-06 | **Candidate.** GetOrganelle's first complete path (`getorganelle_out/*.complete.graph1.1.path_sequence.fasta`; `graph1.2`, when present, is the other isomer) is the candidate: its IR is found from the sequence (LAY-03), its length must lie within the bounds of LAY-02, it is written as in LAY-04 (start in the middle of the LSC), and a path with no IR is IR-less (LAY-05). `<outdir>/<sample>/assembly/` holds GetOrganelle's selected graph (`<sample>.getorganelle.gfa`), its path sequences (`<sample>.getorganelle.fasta`) and its log (`<sample>.getorganelle.log.txt`). |
| SRP-07 | **No complete path** (GetOrganelle writes scaffolds only, or nothing), or a candidate outside the length bounds: the sample fails (WF-04, WF-05) and `<outdir>/<sample>/partial/` holds whatever GetOrganelle produced (`<sample>.partial.fasta`, its scaffolds or paths), as ASM-03 does for the long path. |

### 16.3 Polishing and orientation

| ID     | Specification |
| ------ | ------------- |
| SRP-08 | **Polishing** (D26). The candidate is polished by `polypolish_pypolca` (bwa-mem2 `-a` → `polypolish filter` for paired reads → `polypolish polish` → pypolca), with the reads GetOrganelle recruited (`extended_*.fq`; both mates for paired input). |
| SRP-09 | The polished sequence then goes through POL-03 (IR copies made identical, `polish/<sample>.ir_sync.tsv`) and ORI-01..ORI-05 (orientation, header) as on the long path, and is published as `<sample>.plastome.fa`. |

### 16.4 Reads against the final plastome

| ID     | Specification |
| ------ | ------------- |
| SRP-10 | **Classification** (D26). Every read is mapped with `minimap2 -c -x sr --secondary=no` to the final plastome's two isomers, each doubled (ISO-01's `bin/make_isomers.py`; an IR-less plastome: the plastome doubled), paired reads as pairs, whose mates minimap2 names `NAME/1` and `NAME/2`; the PAF is sorted (RPR-04). `bin/classify_reads.py` classifies each mate (CLS-02, the Illumina entry's cut-offs) and writes CLS-03's tables in `<outdir>/<sample>/reads/`. A short read has no uncovered end of `--nupt_min_flank`: it is never `NUPT_like`. |
| SRP-11 | **Depth.** RPT-03 runs on SRP-10's mapping and classes: an Illumina sample's summary has its `mean_depth`, `median_depth` and `min_depth`. |

### 16.5 Summary and outputs

| ID     | Specification |
| ------ | ------------- |
| SRP-12 | **Summary** (RPT-01). An Illumina sample's row has the layout, read-class, depth and annotation columns; `filtered_reads` is the number of reads in its read files (both mates counted; SRP-02); the NUPT and isomer columns are empty. |
| SRP-13 | **Outputs.** An Illumina sample publishes `qc/`, `assembly/`, `layout/`, `polish/` (`ir_sync.tsv` only), `reads/`, `annotation/`, `<sample>.plastome.fa`, `<sample>.plastome.gbk` and `<sample>.summary.tsv`; no `nupt/` nor `isomers/`; a failed sample, `partial/` (SRP-07). |

### 16.6 Demo and reproducibility

| ID     | Specification |
| ------ | ------------- |
| SRP-14 | **Illumina demo sample** (D28). `assets/demo/make_demo.sh` also simulates paired Illumina reads (2 × 150 bp, `wgsim` with a fixed seed, pinned) from the same two isomers and nuclear-like background; the demo samplesheet gains the sample `thaliana_demo_illumina`. The script also builds the GetOrganelle database the demo needs (SRP-04) into `assets/demo/getorganelle_db/` (not committed), with `get_organelle_config.py -a embplant_pt,embplant_mt --use-version 0.0.1` of the pinned GetOrganelle (network once, D29); the `demo` profile sets `--getorganelle_db` to it, so DEM-01 still needs no other flag. On the demo, its layout meets DEM-06's 1 % bounds, and DEM-04's time limit still holds. |
| SRP-15 | **Determinism** (RPR-06). The short path's tools (GetOrganelle, bwa-mem2, Polypolish, pypolca, minimap2 `-x sr`) are checked on the Illumina demo sample, two runs on 4 CPUs and one on 1 CPU, and the result is recorded as an observation (`OBS`); a tool found non-deterministic gets its thread pin in the README. |
