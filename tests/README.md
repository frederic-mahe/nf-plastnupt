# Tests

Every test cites the specification ID(s) it asserts (`SS-03`, `PLT-02b`,
…) in its name, docstring or a `COVERAGE: FAM-NN` comment.
[`COVERAGE.md`](COVERAGE.md) maps every ID declared in
[`../SPECIFICATIONS.md`](../SPECIFICATIONS.md) to its tests, and
`bash tests/coverage-gate.sh` fails when the two disagree.

> **M0 (2026-12-09).** The python, bats, nf-test, stub-run and coverage
> layers exist; `subworkflows/`, `workflow/`, `bin/` (bats) and
> `acceptance/` come with M1, the demo checks with D03.

## Layout

```
tests/
├── COVERAGE.md          spec ID -> test(s) -> status
├── coverage-gate.sh     keeps the mapping honest
├── check-shared.sh      files copied from nf-mitonumt vs their source
├── check-stub-run.sh    whole pipeline under -stub-run, no tool installed
├── run_all.sh           every layer in sequence (local check and CI)
├── nextflow.config      test-only Nextflow overrides (nf-test)
├── fixtures/            tiny synthetic inputs, built by generate.sh
├── lib/guards.bash      require_tools: skip unless a tool is present AND runs
├── python/              pytest, one test_<helper>.py per bin/<helper>.py
├── bin/                 bats, one file per bin/*.sh
├── config/              bats: config resolution, profiles, startup
│                        validation, whole runs under -stub-run
├── modules/             nf-test, one file per process
├── subworkflows/        nf-test, one file per subworkflow
├── workflow/            nf-test, the whole workflow
└── acceptance/          real-data checks on public data: data outside
                         the repository, never run in CI
```

## Dependencies

| Layer | Needs |
| ----- | ----- |
| python | `python3` >= 3.10, `pytest`, `flake8` |
| bats (bin, config) | `bats` >= 1.5, `nextflow`, `python3`; tests that need a tool skip when it is absent (`require_tools`) |
| nf-test | `nextflow`, `nf-test` 0.9.5 |
| stub run | `nextflow`, `python3` — nothing else, on purpose |
| shared-file check | `git` and a local nf-mitonumt clone (skipped without it) |

No layer of the M0 suite needs a bioinformatics tool: every process that
runs one has a `stub:`, and the tests drive the pipeline with `-stub-run`.

## Running

```bash
bash tests/run_all.sh                        # everything, then the gate

python3 -m pytest -q tests/python/           # python helpers
bats tests/config/                           # config + startup + stub runs
nf-test test tests/                          # nf-test suites
bash tests/check-stub-run.sh                 # tool-free topology check
bash tests/coverage-gate.sh                  # spec <-> coverage <-> tests
```

Run on the oldest supported Nextflow as well before pushing a change to
`main.nf` or to the config; CI no longer does (D30):

```bash
NXF_VER=25.10.2 bats tests/config/
NXF_VER=25.10.2 bash tests/check-stub-run.sh
```

On 25.10 (and 26.04) a run may stall with nothing running: tasks wait
in the local executor's queue and the run never ends. That is
Nextflow's race (nf-mitonumt D36, fixed in 26.10), not a pipeline bug:
stop the run and run the test again.

### Files shared with nf-mitonumt

`shared/manifest.tsv` lists the files copied from nf-mitonumt, with the
source commit and a mode: `copy` (must stay identical to the source at
that commit) or `adapted` (edited here on purpose). The check compares
them with a local nf-mitonumt clone:

```bash
bash tests/check-shared.sh                   # clone in ../nf-mitonumt
NFP_SHARED_SOURCE=/path/to/nf-mitonumt NFP_SHARED_REF=main \
    bash tests/check-shared.sh
```

It reports `MODIFIED HERE` (a `copy` file edited in this repository) and
`UPSTREAM CHANGED` (the source changed since the recorded commit). Either
sync the file and update its commit in the manifest, or make the
difference deliberate (`adapted`, or remove the row). It is not part of
`run_all.sh`: CI has no nf-mitonumt clone.

## Writing a test

1. Find or add the ID in `SPECIFICATIONS.md`; if the behaviour is unclear,
   open a `Dxx` entry in `DECISIONS.md` and stop.
2. Add or update the `COVERAGE.md` row, status `red`.
3. Write the test, cite the ID, watch it fail.
4. Implement until it passes; flip the row to `done`.
5. `bash tests/run_all.sh`.

Fixtures stay tiny (a handful of reads, a toy 6 kb "plastome" with two
inverted repeats) and are built by `fixtures/generate.sh`, seeded. Never
write into `tests/fixtures/` from a test: use `${BATS_TEST_TMPDIR}`
(bats) or the nf-test work directory. The demo dataset (`assets/demo/`)
is separate: it looks like a small healthy run, fixtures encode awkward
cases.
