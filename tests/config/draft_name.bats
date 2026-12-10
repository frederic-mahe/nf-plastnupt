#!/usr/bin/env bats
#
# ASM-02: the selected draft is named after the sample. Candidate names
# (ASSEMBLER:component_K) carry a colon, which medaka reads as a region
# (name:start-end) and fails on (found by the first real demo run).

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "ASM-02c the draft is named after the sample, without a colon" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script SELECT_PLASTOME ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no SELECT_PLASTOME task"; return 1; }
    run head -n 1 "$(dirname "${script}")/ont_s.draft.fasta"
    [ "${output}" = ">ont_s" ] || { echo "${output}"; return 1; }
}
