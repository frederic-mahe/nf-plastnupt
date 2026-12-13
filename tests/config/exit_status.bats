#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# WF-04: exit 0 on the happy path, non-zero on any process failure.
#
# A failure is injected with a test-only config: `beforeScript = 'exit 1'`
# on one process makes its task fail under -stub-run as a real tool
# failure would.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# fail_in PROCESS [STATUS]
fail_in() {
    printf "process { withName: '%s' { beforeScript = 'exit %s' } }\n" \
        "${1}" "${2:-1}" > "${BATS_TEST_TMPDIR}/fail.config"
}

@test "WF-04a the happy path exits 0" {
    nf_run -stub-run --input "${SHEETS}/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -eq 0 ]
}

@test "WF-04b a failing assembler task makes the run exit non-zero" {
    fail_in FLYE_ASSEMBLE
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/fail.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"FLYE_ASSEMBLE"* ]]
}

@test "WF-04c so does a failure in the last step" {
    fail_in FINALIZE_PLASTOME
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/fail.config"
    [ "${status}" -ne 0 ]
}

@test "WF-04d an exit status in the retry range is retried, then fails" {
    fail_in MEDAKA_CONSENSUS 137
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/fail.config"
    [ "${status}" -ne 0 ]
    # the first attempt and two retries (maxRetries = 2)
    [ "$(grep -c 'MEDAKA_CONSENSUS' "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt")" -eq 3 ]
}
