#!/usr/bin/env bats
#
# PRM-06 a path option given without a value (`--input` alone) is
#        reported as needing a value, on every supported Nextflow version
#        (26.x passes it as the string "true", 25.10 as true)
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf). M0 has two path
# options, --input and --outdir; later path options join PRM-06c.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "PRM-06a --input and --outdir without a value ask for them" {
    nf_run --input --outdir
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'input' is required"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"'outdir' is required"* ]]
    no_process_ran
}

@test "PRM-06b --input without a value, --outdir given" {
    nf_run --outdir "${BATS_TEST_TMPDIR}/out" --input
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'input' is required"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" != *"'outdir' is required"* ]]
    no_process_ran
}
