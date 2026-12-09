#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# PRM-03: every parameter main.nf reads has a default, so a run never
# prints Nextflow's "Access to undefined parameter" warning — on the
# default path or with the optional branches switched on.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "PRM-03a a default run reads no undefined parameter" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"Access to undefined parameter"* ]]
}

@test "PRM-03b nor does a run through every branch with overrides" {
    # No --mapping_preset: none suits all four platforms, and an override
    # that does not suit a platform present is refused (PLT-02h).
    nf_run -stub-run --input "${SHEETS}/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" \
           --plastid_min_identity 0.9 --plastome_size 150000
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"Access to undefined parameter"* ]]
}

@test "PRM-03c --help reads no undefined parameter" {
    nf_run --help
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"Access to undefined parameter"* ]]
}
