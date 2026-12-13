#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# WF-02: main.nf compiles on every Nextflow release the manifest admits.
#
# CI runs this file on the latest stable; the oldest supported Nextflow
# (25.10.2, D01) is checked locally before a push (D30):
# `NXF_VER=25.10.2 bats tests/config/compile.bats`.
# Nextflow's strict (v2) syntax parser is the default from 26.04 on and
# opt-in before; WF-02c forces it, so the script is checked against it even
# on 25.10.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
}

@test "WF-02a main.nf compiles (checked through --help)" {
    require_tools nextflow
    nf_run --help
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"compilation failed"* ]]
}

@test "WF-02b the entry workflow holds no return statement" {
    # Nextflow 26.10's strict parser rejects `return` in a workflow body
    # (a defect nf-pore2taxa shipped once). Coarse on purpose: a false alarm
    # is cheap.
    run awk '
        /^workflow[[:space:]]*\{/ { inside = 1; next }
        inside && /^\}/            { inside = 0 }
        inside && /^[[:space:]]*return([[:space:]]|$)/ { print FILENAME ":" FNR ": " $0 }
    ' "${REPO_ROOT}/main.nf"
    [ "${status}" -eq 0 ]
    [ -z "${output}" ]
}

@test "WF-02c main.nf and the modules compile under the strict syntax parser" {
    require_tools nextflow
    cd "${BATS_TEST_TMPDIR}" || return 1
    NXF_SYNTAX_PARSER=v2 run nextflow run "${REPO_ROOT}/main.nf" --help
    [ "${status}" -eq 0 ]
    [[ "${output}" == *"Usage:"* ]]
}

@test "WF-02d a full stub run compiles every module under the strict parser" {
    # --help never loads the process bodies' closures; a stub run does.
    require_tools nextflow
    valid_args
    cd "${BATS_TEST_TMPDIR}" || return 1
    NXF_SYNTAX_PARSER=v2 run nextflow run "${REPO_ROOT}/main.nf" \
        -ansi-log false -stub-run -work-dir "${BATS_TEST_TMPDIR}/work" \
        --input "${SHEETS}/all_platforms.csv" "${DEFAULT_DB_ARGS[@]}" \
        --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -eq 0 ]
}

@test "WF-02e the manifest admits the oldest supported Nextflow (25.10)" {
    run grep -E "nextflowVersion *= *'>=25\.10\.0'" "${REPO_ROOT}/nextflow.config"
    [ "${status}" -eq 0 ]
}
