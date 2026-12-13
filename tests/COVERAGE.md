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
| `RPR-05` | Two runs of `-profile demo` with the same seed produce byte-identical final plastome FASTA... | `config/demo_run.bats` (RPR-05a; needs NFP_DEMO_ENGINE) | done |
| `RPR-06` | Tools that remain non-deterministic at fixed seed and threads are listed in `OBS` with the... | `config/thread_pinning.bats` (OBS-01; short-read tools: M3) | done |
| `RPR-07` | The seed used is written to `pipeline_info/params.json` and to the run summary printed at... | `config/reproducibility.bats` | done |
| `RPR-08` | `-resume` reruns a task whose command line changed: each module builds its command in an ``... | `config/resume_cache.bats` | done |


## 6. Environments

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `ENV-01` | Every module that runs an external tool declares its own environment file with exact versi... | `config/environments.bats` | done |
| `ENV-02` | medaka and the annotator (D05) each live in an environment that contains no other assemble... | `config/environments.bats` (ENV-02a medaka, ENV-02b Chloë) | done |
| `ENV-03` | The tool versions installed by CI equal the module pins (drift guard). | `config/environments.bats` | done |


## 7. Provenance

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PRV-01` | `pipeline_info/software_versions.yml` lists every tool that ran, with its version, grouped... | `python/test_collect_versions.py`, `modules/collect_versions.nf.test`, `config/provenance.bats` | done |
| `PRV-02` | `pipeline_info/params.json` holds the resolved parameters, including per-platform values a... | `config/provenance.bats` | done |
| `PRV-03` | Execution report, timeline, trace and DAG are written under `pipeline_info/`, also under ``... | `config/provenance.bats` | TODO |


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
| `STB-02` | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shadowed... | `check-stub-run.sh` | done |
| `STB-03` | No process reaches a real tool, checked independently of the exit status. | `check-stub-run.sh` | done |
| `STB-04` | The declared outputs are published under the stub run (structure only). | `check-stub-run.sh` | done |
| `STB-05` | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-run`,... | `check-stub-run.sh` | done |
| `DEM-01` | From a fresh clone, `bash assets/demo/make_demo.sh` then `nextflow run main.nf -profile de... | `config/demo_run.bats` (needs `NFP_DEMO_ENGINE`) | done |
| `DEM-02` | The demo dataset is synthetic and built by `assets/demo/make_demo.sh` with a fixed seed (b... | `config/demo.bats` | done |
| `DEM-03` | Re-running `make_demo.sh` reproduces the committed files byte for byte, and reads whose MD... | `config/demo.bats` | done |
| `DEM-04` | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. | `config/demo_run.bats` (needs `NFP_DEMO_ENGINE`) | done |
| `DEM-05` | On the demo, the NUPT-like reads are excluded from polishing and listed in the NUPT report... | `config/demo_run.bats` (needs `NFP_DEMO_ENGINE`) | done |


## 12. M1 — long-read path

The `(Dxx)` notes name the proposed decision each default or rule
comes from; the row stays `TODO` until the decision is accepted and the
test exists.

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PLT-05` | Each platform entry gains `path` (`long` or `short`) and `filter` (`chopper`, `length` or ... | `config/long_path.bats` (D18) | done |
| `QC-01` | Reads of a platform whose `filter` is `chopper` are filtered with `chopper -q <min_read_qu... | `config/long_path.bats` (D14) | done |
| `QC-02` | Reads of a platform whose `filter` is `length` are filtered with `seqkit seq -j 1 -m <min_... | `config/long_path.bats` (D18) | done |
| `QC-03` | `nanoq` statistics (reads, bases, N50, mean quality) of the reads before and after filteri... | `config/long_path.bats`, `config/coverage_warning.bats` | done |
| `QC-04` | `--min_read_quality` is a non-negative number and `--min_read_length` a positive integer; ... | `config/params_m1.bats` | done |
| `RCR-01` | The filtered reads are mapped with `minimap2 -c -x <mapping_preset> --secondary=no` to the... | `config/long_path.bats` | done |
| `RCR-02` | `bin/filter_bait_hits.py` keeps a read when one of its hits covers at least `--bait_min_al... | `python/test_filter_bait_hits.py` (D14) | done |
| `RCR-03` | The shipped bait is built by `assets/baits/build_baits.py` from the committed `assets/bait... | `python/test_baits.py` (D19) | done |
| `RCR-04` | `--bait_nucleotides` must exist when given; the two cut-offs are numbers in (0, 1]; anythi... | `config/params_m1.bats` | done |
| `RCR-05` | A sample with no recruited read fails (`ERROR: <sample>: no read recruited by the bait`); ... | `config/sample_failures.bats` | done |
| `SUB-01` | The recruited reads are subsampled with `rasusa reads --coverage <target_coverage> --genom... | `config/long_path.bats`, `config/coverage_warning.bats` | done |
| `SUB-02` | `--target_coverage` is a positive integer (default 100); anything else fails at startup. | `config/params_m1.bats` | done |
| `SUB-03` | The polishing reads (POL-01) are subsampled the same way, with the same seed. | `config/long_path.bats` | done |
| `ASM-01` | On the long-read path the platform's assemblers run on the subsampled reads. M1: Flye only... | `config/long_path.bats` (D15) | done |
| `ASM-02` | **Selection** (D06). Each assembler's graph is laid out (LAY-01..LAY-03); the candidate ci... | `python/test_select_plastome.py`, `config/long_path.bats`, `config/draft_name.bats` | done |
| `ASM-03` | **Partial result** (D08). With no candidate, the sample fails (WF-04, WF-05) and `<outdir>... | `python/test_partial_segments.py`, `config/sample_failures.bats` | done |
| `ASM-04` | When one of several assemblers fails, it is left out with a warning naming the sample; whe... | `config/sample_failures.bats` (D15: Flye alone on the long path, so only "all fail" can occur) | done |
| `LAY-01` | `bin/plastome_layout.py` reads an assembly graph (GFA: segments with a depth tag, links) o... | `python/test_plastome_layout.py` | done |
| `LAY-02` | A component made of one circular segment (a link from the segment to itself, or Flye's cir... | `python/test_plastome_layout.py` (D14) | done |
| `LAY-03` | **IR from the sequence.** The sequence is mapped to itself with `minimap2 -c --cs -x asm5 ... | `python/test_find_inverted_repeat.py`, `config/long_path.bats` (D14), `config/self_alignment.bats` | done |
| `LAY-04` | The candidate is written as the circle LSC–IRb–SSC–IRa (IRa the reverse complement of IRb)... | `python/test_plastome_layout.py` | done |
| `LAY-05` | A sequence with no IR of `--ir_min_length` is accepted as **IR-less** (D08): the whole cir... | `python/test_find_inverted_repeat.py` | done |
| `LAY-06` | `<outdir>/<sample>/layout/<sample>.layout.tsv` gives the final plastome's layout: length, ... | `python/test_orient_plastome.py` | done |
| `LAY-07` | `--plastome_min_length` ≤ `--plastome_max_length`, both positive integers; `--ir_min_lengt... | `config/params_m1.bats` | done |
| `CLS-01` | Every filtered read (QC, not only the recruited ones) is mapped with `minimap2 -c -x <mapp... | `python/test_double_sequence.py`, `config/long_path.bats`, `config/isomer_classification.bats` (D21) | done |
| `CLS-02` | `bin/classify_reads.py`: per read, identity = matches / block length of the primary hit wi... | `python/test_classify_reads.py` (D14), `python/test_isomer_classification.py` (D21) | done |
| `CLS-03` | The table `<sample>.read_classes.tsv` (read, length, covered_bp, covered_fraction, matches... | `python/test_classify_reads.py` | done |
| `CLS-04` | Classification runs twice: against the draft (it chooses the polishing reads, POL-01; tabl... | `python/test_classify_reads.py`, `config/long_path.bats` | done |
| `CLS-05` | `--plastid_min_aligned_fraction` is a number in (0, 1]; `--nupt_min_flank` and `--nupt_min... | `config/params_m1.bats` | done |
| `POL-01` | The polisher of the sample's platform entry (Medaka for ONT, none for HiFi, two Racon roun... | `config/long_path.bats` | done |
| `POL-02` | With polisher `none`, the draft goes on to POL-03 as is. | `config/long_path.bats` | done |
| `POL-03` | **IR copies made identical.** On the polished sequence the IR is found again (LAY-03); IRa... | `python/test_sync_ir.py` (D16), `python/test_orient_plastome_irless.py`, `subworkflows/long_orient.nf.test` | done |
| `POL-04` | A long+short sample (SS-05) is polished by its platform's long-read polisher, then with it... | `config/long_short.bats` | done |
| `ORI-01` | The plastome from POL-03 is searched with `diamond blastx` against the marker proteins (`a... | `config/long_path.bats` | done |
| `ORI-02` | `bin/orient_plastome.py` writes the circle LSC–IRb–SSC–IRa starting at JLA (the first LSC ... | `python/test_orient_plastome.py` (D17) | done |
| `ORI-03` | Without a *psbA* hit, the strand stays as assembled, with a warning. An IR-less plastome s... | `python/test_orient_plastome.py` (D17) | done |
| `ORI-04` | Orientation only rotates, reverse-complements and reverses the SSC: the output has the inp... | `python/test_orient_plastome.py` | done |
| `ORI-05` | The published header is `>SAMPLE length=N layout=LSC:a,IRb:b,SSC:c,IRa:d topology=circular... | `python/test_orient_plastome.py` | done |
| `NPT-01` | From the final classification (CLS-04), each uncovered end of a `NUPT_like` read gives a j... | `python/test_nupt_junctions.py`, `python/test_isomer_classification.py` (D21) | done |
| `NPT-02` | Junctions on the same strand and side whose breakpoints lie within `--nupt_cluster_distanc... | `python/test_nupt_junctions.py` (D14) | done |
| `NPT-03` | **Flank depth** (D10). The flanks are extracted (`bin/extract_flanks.py`), the filtered re... | `python/test_extract_flanks.py`, `python/test_flank_depth.py` | done |
| `NPT-04` | With no `NUPT_like` read, both tables are written with their header only. | `python/test_nupt_junctions.py` | done |
| `NPT-05` | `--nupt_cluster_distance` is a non-negative integer; anything else fails at startup. | `config/params_m1.bats` | done |
| `ISO-01` | `bin/make_isomers.py` writes the final plastome (isomer A) and the same circle with the SS... | `python/test_isomers.py` (D14) | done |
| `ISO-02` | `<outdir>/<sample>/isomers/<sample>.isomers.tsv` has one row per isomer (A, B) with the re... | `python/test_isomers.py` | done |
| `ISO-03` | `--iso_min_anchor` is a positive integer; anything else fails at startup. | `config/params_m1.bats` | done |
| `OUT-04` | A long-path sample publishes `qc/`, `assembly/`, `layout/`, `polish/`, `reads/`, `nupt/`, ... | `config/long_path.bats` | done |
| `DEM-06` | On the demo, the layout table's LSC, IR and SSC lengths are each within 1 % of NC_000932.1... | `config/demo_run.bats` (needs `NFP_DEMO_ENGINE`; D20) | done |

## 14. Observations (`OBS`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `OBS-01` | **No tool of the long-read path is non-deterministic at a fixed seed** (`RPR-06`; 2026-12-... | — | n/a |
| `OBS-02` | **No tool of the short-read path changes the plastome at a fixed seed** (`SRP-15`, `RPR-06`;... | — | n/a |

## 15. M2 — annotation and report

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `ANN-01` | Chloë (D05) annotates every final plastome (`<sample>.plastome.fa`, either path): `chloe a... | `config/annotation.bats` | done |
| `ANN-02` | tRNAscan-SE 2 runs in organellar mode (`-O`) on every final plastome, as the second opinio... | `config/annotation.bats` | done |
| `ANN-03` | `bin/gff_to_genbank.py` writes `<outdir>/<sample>/<sample>.plastome.gbk` from the final pl... | `python/test_gff_to_genbank.py`, `config/annotation.bats` | done |
| `ANN-04` | `--skip_annotation` (boolean, default false) runs none of ANN-01..03. Under a profile that... | `config/annotation.bats` (D22) | done |
| `RPT-01` | **Sample summary** (D24). Every sample that reaches a final plastome gets `<outdir>/<sampl... | `python/test_sample_summary.py`, `config/summary.bats` | done |
| `RPT-02` | **Run summary.** `bin/run_summary.py` gathers the sample rows, sorted by sample, into `<ou... | `python/test_run_summary.py`, `config/summary.bats` | done |
| `RPT-03` | **Depth** (long path, D24). `bin/plastome_depth.py` computes the per-base depth of the fin... | `python/test_plastome_depth.py`, `config/summary.bats` | done |

## 16. M3 — Illumina path

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `SRP-01` | **Path.** A sample whose platform entry has `path: 'short'` (Illumina, PLT-05) runs the step... | `config/short_path.bats` | done |
| `SRP-02` | **Read statistics** (D27). The reads are used as given (`filter: 'none'`). `nanoq` statis... | `config/short_path.bats` | done |
| `SRP-03` | **GetOrganelle** (D25). `get_organelle_from_reads.py -1 R1 -2 R2` (paired) or `-u R1` (si... | `config/short_path.bats` | done |
| `SRP-04` | **Database** (D25). `--getorganelle_db` is a GetOrganelle database directory (holding `Se... | `config/params_m3.bats` | done |
| `SRP-05` | `--getorganelle_coverage` is an integer of at least 10, default 500 (GetOrganelle's own);... | `config/params_m3.bats` | done |
| `SRP-06` | **Candidate.** GetOrganelle's first complete path (`getorganelle_out/*.complete.graph1.1.... | `config/short_path.bats`, `config/platforms.bats`, `python/test_getorganelle_candidate.py` | done |
| `SRP-07` | **No complete path** (GetOrganelle writes scaffolds only, or nothing), or a candidate out... | `config/short_path.bats`, `python/test_getorganelle_candidate.py` | done |
| `SRP-08` | **Polishing** (D26). The candidate is polished by `polypolish_pypolca` (bwa-mem2 `-a` → `... | `config/short_path.bats` | done |
| `SRP-09` | The polished sequence then goes through POL-03 (IR copies made identical, `polish/<sample>... | `config/short_path.bats` | done |
| `SRP-10` | **Classification** (D26). Every read is mapped with `minimap2 -c -x sr --secondary=no` to... | `config/short_path.bats` | done |
| `SRP-11` | **Depth.** RPT-03 runs on SRP-10's mapping and classes: an Illumina sample's summary has ... | `config/summary.bats` | done |
| `SRP-12` | **Summary** (RPT-01). An Illumina sample's row has the layout, read-class, depth and anno... | `config/summary.bats`, `python/test_sample_summary.py` | done |
| `SRP-13` | **Outputs.** An Illumina sample publishes `qc/`, `assembly/`, `layout/`, `polish/` (`ir_s... | `config/short_path.bats` | done |
| `SRP-14` | **Illumina demo sample** (D28). `assets/demo/make_demo.sh` also simulates paired Illumina... | `config/demo.bats`, `config/demo_run.bats` | done |
| `SRP-15` | **Determinism** (RPR-06). The short path's tools (GetOrganelle, bwa-mem2, Polypolish, pyp... | `config/thread_pinning.bats` | done |
