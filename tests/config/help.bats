#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# WF-01: `--help` prints the usage block and exits 0, on its own.
#
# --help schedules no process, so no tool, fixture or samplesheet is needed.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "WF-01a --help exits 0 and prints the usage block without --input" {
    nf_run --help
    [ "${status}" -eq 0 ]
    [[ "${output}" == *"Usage:"* ]]
    [[ "${output}" != *"Parameter validation failed"* ]]
    no_process_ran
}

@test "WF-01b the usage block names every user-facing parameter" {
    # Every declared parameter but the internal `platforms` table and the
    # slurm plumbing (documented in conf/slurm.config) must be explained.
    nf_run --help
    [ "${status}" -eq 0 ]
    local name
    for name in input outdir force_combine seed flye_deterministic \
                plastome_size assemblers plastid_min_identity \
                mapping_preset polisher publish_mode max_cpus max_memory \
                max_time help ; do
        [[ "${output}" == *"--${name}"* ]] || {
            echo "--help does not mention --${name}"; return 1
        }
    done
}

@test "WF-01c --help false runs the normal startup validation" {
    nf_run --help false
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"Parameter validation failed"* ]]
}
