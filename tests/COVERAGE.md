# Spec coverage

One row per spec ID declared in
[`../SPECIFICATIONS.md`](../SPECIFICATIONS.md), mapped to the test(s) that
cite it. **Status:**

| Status | Meaning |
| ------ | ------- |
| `done` | a test cites this ID and passes |
| `red` | the test exists and fails — the TDD step-3 state, before the code |
| `TODO` | no test yet |
| `n/a` | not an assertable behaviour (the `OBS` entries) |
| `blocked` | needs a decision first; see [`../DECISIONS.md`](../DECISIONS.md) |

Working test-first, a new spec passes through `red` on its way to `done`:
add the row, write the failing test, then implement. The gate reports `red`
and `blocked` rows without failing on them.

`bash tests/coverage-gate.sh` enforces the triangle: every declared ID
appears here, every ID cited from `tests/` is declared, nothing here is
undeclared, every row marked `done` is really cited by a test, and every
status is one of the five above. Add a row when you add a spec, in the
same commit. Test paths are relative to `tests/`; a `TODO` or `blocked`
row names the planned file, a `blocked` row its decision.


## 1. Top-level workflow (`main.nf`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `WF-01` | `nextflow run main.nf --help` exits 0 and prints the usage block, without requiring `--inp`... | `config/help.bats` | done |
| `WF-02` | `main.nf` compiles on every Nextflow release `manifest.nextflowVersion` admits, including... | `config/compile.bats` | done |
| `WF-03` | Startup validation aborts before any process runs, with one aggregated `Parameter validati`... | `config/params.bats` | done |
| `WF-04` | The workflow exits 0 on the happy path and non-zero on any process failure. | `config/exit_status.bats`, `config/shell.bats` | done |
| `WF-05` | Each sample is processed independently: a failure in one sample does not alter another sam... | `config/sample_isolation.bats` | done |


## 2. Samplesheet (`--input`, `bin/parse_samplesheet.py`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `SS-01` | CSV and TSV are accepted (detected from the header); a header with missing required column... | `python/test_parse_samplesheet.py` | done |
| `SS-02` | `platform` is one of `ont`, `pacbio_clr`, `pacbio_hifi`, `illumina`; any other value is re... | `python/test_parse_samplesheet.py` | done |
| `SS-03` | `sample` matches `^[A-Za-z0-9][A-Za-z0-9_.-]*$` (it becomes a file name prefix); duplicate... | `python/test_parse_samplesheet.py` | done |
| `SS-04` | `reads_1` must exist; `reads_2` is optional for `illumina` (single-end allowed) and must e... | `python/test_parse_samplesheet.py` | done |
| `SS-05` | A sample has at most one long-read row and at most one short-read row. Two rows with the s... | `python/test_parse_samplesheet.py` | done |
| `SS-06` | **Biosample guard.** Two rows combined under one `sample` must carry the same non-empty `b`... | `python/test_parse_samplesheet.py` | done |
| `SS-07` | The parser's normalised output (one row per sample, platform-resolved) is byte-identical f... | `python/test_parse_samplesheet.py` | done |


## 3. Parameter surface

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PRM-01` | An undeclared parameter aborts at startup, with the nearest declared name suggested when c... | `config/params.bats` | done |
| `PRM-02` | The list of known parameters matches the parameters declared in `nextflow.config` and `con`... | `config/known_params.bats` | done |
| `PRM-03` | Every parameter `main.nf` reads has a default in `nextflow.config`; a default run emits no... | `config/declared_params.bats` | done |
| `PRM-04` | Booleans given on the command line as strings (`'true'`/`'false'`) are coerced; any other... | `config/params.bats` | done |
| `PRM-05` | `--outdir` is required. | `config/params.bats` | done |
| `PRM-06` | A path option given without a value (`--input`, `--outdir`, and every later path option) i... | `config/empty_options.bats` | done |
| `PRM-07` | `--plastome_size` (expected plastome length in bp, used for subsampling, SUB) is a positiv... | `config/params.bats` | done |


## 4. Platform dispatch (`conf/platforms.config`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PLT-01` | Every platform in SS-02 has a complete entry in `conf/platforms.config`: read-mapping pres... | `config/platforms.bats` | done |
| `PLT-02` | The per-platform values are overridable from the command line (`--assemblers`, `--plastid_`... | `config/platforms.bats` | done |
| `PLT-03` | Under `-stub-run`, each platform drives exactly the processes its entry names (checked per... | `config/platforms.bats` | done |
| `PLT-04` | An assembler name not implemented by a module is rejected at startup, listing the valid na... | `config/platforms.bats` | done |


## 5. Reproducibility

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `RPR-01` | `--seed` is a non-negative integer, default `1`; anything else is rejected at startup. | `config/params.bats` | done |
| `RPR-02` | **Seed propagation.** Under `-stub-run --seed 42`, the `.command.sh` of every process wrap... | `config/reproducibility.bats` | done |
| `RPR-03` | Flye runs with `--deterministic` by default; `--flye_deterministic false` removes it. | `config/reproducibility.bats` | done |
| `RPR-04` | Outputs whose record order depends on the thread count (minimap2 PAF/SAM, DIAMOND tabular)... | `config/reproducibility.bats` | done |
| `RPR-05` | Two runs of `-profile demo` with the same seed produce byte-identical final plastome FASTA... | `config/demo_run.bats` (D03, D05, D07) | blocked |
| `RPR-06` | Tools that remain non-deterministic at fixed seed and threads are listed in `OBS` with the... | `config/thread_pinning.bats` | TODO |
| `RPR-07` | The seed used is written to `pipeline_info/params.json` and to the run summary printed at... | `config/reproducibility.bats` | done |
| `RPR-08` | `-resume` reruns a task whose command line changed: each module builds its command in an ``... | `config/resume_cache.bats` | done |


## 6. Environments

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `ENV-01` | Every module that runs an external tool declares its own environment file with exact versi... | `config/environments.bats` | done |
| `ENV-02` | medaka and the annotator (D05) each live in an environment that contains no other assemble... | `config/environments.bats` (D05: the annotator; medaka is checked) | blocked |
| `ENV-03` | The tool versions installed by CI equal the module pins (drift guard). | `config/environments.bats` | done |


## 7. Provenance

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PRV-01` | `pipeline_info/software_versions.yml` lists every tool that ran, with its version, grouped... | `python/test_collect_versions.py`, `modules/collect_versions.nf.test`, `config/provenance.bats` | done |
| `PRV-02` | `pipeline_info/params.json` holds the resolved parameters, including per-platform values a... | `config/provenance.bats` | done |
| `PRV-03` | Execution report, timeline, trace and DAG are written under `pipeline_info/`, also under ``... | `config/provenance.bats` (D03) | blocked |


## 8. Output layout

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `OUT-01` | All results land under `--outdir`; nothing is written beside the input reads. | `config/outdir.bats` | done |
| `OUT-02` | Per-sample results sit in `<outdir>/<sample>/` with fixed sub-directories (listed when M1... | `config/outdir.bats` | done |
| `OUT-03` | `--publish_mode` accepts `copy`, `link`, `symlink`, `rellink`; default `copy`. | `config/params.bats`, `config/outdir.bats` | done |


## 9. Profiles

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `CLU-01` | `-profile docker`, `podman`, `apptainer`, `singularity` and `conda` each resolve (`nextflo`... | `config/profiles.bats` | done |
| `CLU-02` | The cluster profiles copied from nf-mitonumt resolve on the oldest supported and the lates... | `config/profiles.bats` | done |


## 10. Stub run and demo

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `STB-01` | Every process that invokes an external tool declares a `stub:`. Exempt: pure standard-libr... | `check-stub-run.sh` | done |
| `STB-02` | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shadowed... | `check-stub-run.sh` (D03) | blocked |
| `STB-03` | No process reaches a real tool, checked independently of the exit status. | `check-stub-run.sh` | done |
| `STB-04` | The declared outputs are published under the stub run (structure only). | `check-stub-run.sh` | done |
| `STB-05` | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-run`,... | `check-stub-run.sh` | done |
| `DEM-01` | `nextflow run main.nf -profile demo,<engine>` runs from a fresh clone with no other flag a... | `config/demo_run.bats` (D03) | blocked |
| `DEM-02` | The demo dataset is committed, synthetic and built by `assets/demo/make_demo.sh` with a fi... | `config/demo.bats` (D03) | blocked |
| `DEM-03` | Re-running `make_demo.sh` reproduces the committed files byte for byte. | `config/demo.bats` (D03) | blocked |
| `DEM-04` | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. | `config/demo_run.bats` (D03) | blocked |
| `DEM-05` | On the demo, the NUPT-like reads are excluded from polishing and listed in the NUPT report... | `config/demo_run.bats` (D03) | blocked |
