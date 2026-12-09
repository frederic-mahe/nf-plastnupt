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
| WF-02 | `main.nf` compiles on every Nextflow release `manifest.nextflowVersion` admits, including the strict parser of the latest stable (CI matrix: oldest supported + latest stable). |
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
| ENV-01 | Every module that runs an external tool declares its own environment file with exact version pins (`name=X.Y.Z`); no unpinned or range dependency. |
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
| OUT-02 | Per-sample results sit in `<outdir>/<sample>/` with fixed sub-directories (listed when M1 lands); the final plastome is `<outdir>/<sample>/<sample>.plastome.fa`. |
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
| STB-02 | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shadowed by a stub that exits 1. |
| STB-03 | No process reaches a real tool, checked independently of the exit status. |
| STB-04 | The declared outputs are published under the stub run (structure only). |
| STB-05 | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-run`, exercising every platform branch. |
| DEM-01 | `nextflow run main.nf -profile demo,<engine>` runs from a fresh clone with no other flag and publishes into `demo_results/`. |
| DEM-02 | The demo dataset is committed, synthetic and built by `assets/demo/make_demo.sh` with a fixed seed: simulated long reads from a public plastome, a nuclear-like background, and NUPT-like reads (a plastid segment joined to nuclear-like sequence). Seed plastome and read platform: D03. |
| DEM-03 | Re-running `make_demo.sh` reproduces the committed files byte for byte. |
| DEM-04 | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. |
| DEM-05 | On the demo, the NUPT-like reads are excluded from polishing and listed in the NUPT report (structural check on the read tables, not on the consensus). |


## 11. Out of scope (will not be tested)

- The biological correctness of assemblers, polishers and annotators.
- Real cluster submission and real container builds (config resolution
  only; manual smoke test at the adopting site).
- Acceptance on large real datasets: `tests/acceptance/`, run by hand,
  never in CI.


## 12. Planned families (design sketch, no IDs yet)

Written 2026-12-09 from the design discussion; each family gets its IDs
when its milestone starts, after the decisions it depends on.

**Per sample:**
QC → RCR → SUB → ASM → LAY → CLS → POL → ORI → ANN → RPT, with CLS
also feeding NPT and ISO.

- **QC.** As nf-mitonumt: chopper (ONT), length filter (PacBio CLR),
  nanoq statistics before and after.
- **RCR.** Plastid reads are 10–50 % of a plant WGS run, so recruitment
  is cheap and precise. Default bait: related plastomes mapped with
  minimap2 (plastomes are conserved within a family); fallback: DIAMOND
  on plastid proteins for distant taxa (D11).
- **SUB.** The recruited reads are subsampled to `--target_coverage`
  (e.g. 100×) of `--plastome_size` with `rasusa` (seeded), so a deep
  sample does not slow the assemblers down (D12).
- **ASM.** Per-platform assemblers (`conf/platforms.config`):
  GetOrganelle `embplant_pt` (Illumina), Flye and/or Oatk (HiFi), Flye
  and/or ptGAUL (ONT). Consensus by selection among the assemblers'
  drafts rather than Autocycler, at first (D06).
- **LAY.** `bin/plastome_layout.py` finds the inverted repeat (the
  double-depth graph node, or the longest inverted repeat of the
  sequence), the LSC and the SSC, and writes the circle
  LSC–IRb–SSC–IRa; publishes the four junctions (JLB, JSB, JSA, JLA)
  and the lengths; accepts a plastome without an IR, flagged (D08);
  fails the sample with a partial result on anything else.
- **CLS.** Every filtered read is mapped to the doubled plastome (PAF
  sorted) and classified: `plastid` (identity and aligned fraction
  pass), `NUPT_like` (one part aligns to the plastome, at least N bp at
  an end does not), `low_identity`, `partial`. From nf-mitonumt POL-01,
  adapted. At plastid:nuclear depth ratios of 100–1000× this protects
  the consensus little; its main product is the NUPT read set.
- **POL.** Medaka / Racon / Polypolish / pypolca on the `plastid`
  reads; afterwards the two IR copies are made identical again and the
  check `IRa == revcomp(IRb)` is published.
- **ORI.** Standard orientation (D07): start at the LSC start (IRa/LSC
  junction), LSC → IRb → SSC → IRa, SSC orientation fixed by a marker
  gene. Only rotates and reverse-complements (length and circular
  sequence unchanged).
- **NPT.** Per `NUPT_like` read: plastid breakpoint, aligned span,
  identity, flank length, flank depth; breakpoints within X bp
  clustered into candidate insertions with read support. Plastid DNA in
  the mitochondrion (MTPT) gives the same pattern: the report gives the
  flank's depth and does not call the flank nuclear (D10). Placement on
  a nuclear assembly is optional and later (D09).
- **ISO.** Reads spanning a whole IR and both flanks, counted per
  isomer (SSC orientation). Long enough reads are rare (IR ≈ 20–30 kb):
  a report, empty columns when no read spans.
- **ANN.** Annotator to choose (D05); tRNAscan-SE `-O` as second
  opinion; GenBank output.
- **RPT.** Per-sample summary row (lengths, junctions, IR identity,
  read classes, depth, isomer support, NUPT counts), gathered per run;
  every sample gets a row, failed ones included.
- **SRP.** Illumina path (GetOrganelle; no NUPT junctions from short
  reads) and long+short samples (short-read polishing).
- **CUR.** Homopolymer table and resolution (ONT) as nf-mitonumt; frame
  check with code 11 and a whitelist of known ACG start codons created
  by RNA editing (e.g. *ndhD*, *psbL*).
