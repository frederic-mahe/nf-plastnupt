#!/usr/bin/env bats
#
# Startup validation: WF-03 (one aggregated report, before any process),
# PRM-01 (undeclared parameters), PRM-04 (booleans), PRM-05 (--outdir),
# PRM-07 (--plastome_size), RPR-01 (--seed), SS-06 (--force_combine as
# main.nf passes it), OUT-03 (--publish_mode).
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf): no annotation
# options, no --genetic_code (D04).
#
# Each failing case must stop before the first process: the assertion is
# made on the absence of "Submitted process" lines, not only on the exit
# status. The valid cases run under -stub-run, so no tool is needed.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# A samplesheet whose long and short rows carry different biosamples.
mixed_sheet() {
    cp -r "${FIXTURES}/reads" "${BATS_TEST_TMPDIR}/reads"
    mkdir "${BATS_TEST_TMPDIR}/sheets"
    printf '%s\n' "sample,biosample,platform,reads_1,reads_2" \
        "mixed,BS_A,ont,../reads/ont.fastq," \
        "mixed,BS_B,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq" \
        > "${BATS_TEST_TMPDIR}/sheets/mixed.csv"
}

# ------------------------------------------------------------------- WF-03

@test "WF-03a several problems are reported together, before any process" {
    nf_run --input "${SHEETS}/ont.csv" \
           --seed -1 --force_combine maybe --publish_mode move
    [ "${status}" -ne 0 ]
    [ "$(grep -c 'Parameter validation failed' <<< "${output}")" -eq 1 ]
    [[ "${output}" == *"'outdir' is required"* ]]
    [[ "${output}" == *"'seed' must be a non-negative integer"* ]]
    [[ "${output}" == *"'force_combine' must be true or false"* ]]
    [[ "${output}" == *"'publish_mode' must be one of"* ]]
    no_process_ran
}

@test "WF-03b samplesheet errors join the same report" {
    nf_run --input "${SHEETS}/invalid.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --seeed 3
    [ "${status}" -ne 0 ]
    [ "$(grep -c 'Parameter validation failed' <<< "${output}")" -eq 1 ]
    [[ "${output}" == *"unknown parameter 'seeed'"* ]]
    [[ "${output}" == *"line 2: sample 'bad name'"* ]]
    [[ "${output}" == *"line 3: platform 'nanopore'"* ]]
    [[ "${output}" == *"line 4: reads_1 file '../reads/missing.fastq'"* ]]
    no_process_ran
}

@test "WF-03c --input is required" {
    nf_run --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'input' is required"* ]]
    no_process_ran
}

@test "WF-03d a missing samplesheet is reported" {
    nf_run --input "${BATS_TEST_TMPDIR}/nope.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"nope.csv"* ]]
    [[ "${output}" == *"Parameter validation failed"* ]]
    no_process_ran
}

@test "WF-03e a valid invocation passes validation and runs" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"Parameter validation failed"* ]]
    some_process_ran
}

# ------------------------------------------------------------------ PRM-01

@test "PRM-01a an undeclared parameter aborts, with the nearest name" {
    nf_valid --seeed 3
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'seeed'. Did you mean 'seed'?"* ]]
    no_process_ran
}

@test "PRM-01b every undeclared parameter is listed" {
    nf_valid --assembler flye --outdirr x --zzzzzz 1
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'assembler'. Did you mean 'assemblers'?"* ]]
    [[ "${output}" == *"unknown parameter 'outdirr'. Did you mean 'outdir'?"* ]]
    [[ "${output}" == *"unknown parameter 'zzzzzz'."* ]]
    no_process_ran
}

@test "PRM-01c no suggestion when nothing is close" {
    nf_valid --zzzzzz 1
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'zzzzzz'."* ]]
    [[ "${output}" != *"Did you mean"* ]]
}

@test "PRM-01d a camelCase spelling of a declared parameter is not unknown" {
    # Nextflow mirrors every --snake_case parameter as camelCase (and back)
    # in `params`; the check must not report its own parameter as unknown.
    nf_valid -stub-run --force_combine false --plastome_size 150000
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"unknown parameter"* ]]
}

@test "PRM-01e --genetic_code is not a parameter (D04)" {
    nf_valid --genetic_code 11
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'genetic_code'"* ]]
    no_process_ran
}

# ------------------------------------------------------------------ PRM-04

@test "PRM-04a booleans given as strings on the command line are coerced" {
    nf_valid -stub-run --force_combine false --flye_deterministic true
    [ "${status}" -eq 0 ]
}

@test "PRM-04b 'false' given as a string really is false" {
    # The classic trap: the string 'false' is truthy in Groovy.
    mixed_sheet
    nf_run --input "${BATS_TEST_TMPDIR}/sheets/mixed.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --force_combine false
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"sample 'mixed' combines long and short reads"* ]]
    no_process_ran
}

@test "PRM-04c any other value of a boolean is rejected" {
    local name
    for name in force_combine flye_deterministic help ; do
        nf_valid "--${name}" yes
        [ "${status}" -ne 0 ] || { echo "--${name} yes accepted"; return 1; }
        [[ "${output}" == *"'${name}' must be true or false (got: 'yes')"* ]] || {
            echo "--${name} yes: no message"; echo "${output}"; return 1
        }
    done
}

# ------------------------------------------------------------------ PRM-05

@test "PRM-05 --outdir is required" {
    nf_run --input "${SHEETS}/ont.csv"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'outdir' is required"* ]]
    no_process_ran
}

# ------------------------------------------------------------------ PRM-07

@test "PRM-07a --plastome_size defaults to 160000 (D12)" {
    run nf_flat
    [[ "${output}" == *"params.plastome_size = 160000"* ]]
}

@test "PRM-07b --plastome_size accepts a positive integer" {
    nf_valid -stub-run --plastome_size 120000
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PRM-07c anything else is rejected at startup" {
    local value
    for value in 0 -1 1.5 abc 160k '' ; do
        nf_valid --plastome_size "${value}"
        [ "${status}" -ne 0 ] || { echo "--plastome_size '${value}' accepted"; return 1; }
        [[ "${output}" == *"'plastome_size' must be a positive integer"* ]] || {
            echo "--plastome_size '${value}': no message"; echo "${output}"; return 1
        }
        no_process_ran
    done
}

# ------------------------------------------------------------------ RPR-01

@test "RPR-01a --seed defaults to 1" {
    run nf_flat
    [[ "${output}" == *"params.seed = 1"* ]]
}

@test "RPR-01b --seed accepts any non-negative integer" {
    nf_valid -stub-run --seed 0
    [ "${status}" -eq 0 ]
    nf_valid -stub-run --seed 4294967295
    [ "${status}" -eq 0 ]
}

@test "RPR-01c anything else is rejected at startup" {
    local value
    for value in -1 1.5 abc '' ; do
        nf_valid --seed "${value}"
        [ "${status}" -ne 0 ] || { echo "--seed '${value}' accepted"; return 1; }
        [[ "${output}" == *"'seed' must be a non-negative integer"* ]] || {
            echo "--seed '${value}': no message"; return 1
        }
        no_process_ran
    done
}

# ------------------------------------------------------------------- SS-06

@test "SS-06f --force_combine reaches the parser and its warning is logged" {
    mixed_sheet
    nf_run --input "${BATS_TEST_TMPDIR}/sheets/mixed.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"sample 'mixed' combines long and short reads"* ]]
    nf_run -stub-run --input "${BATS_TEST_TMPDIR}/sheets/mixed.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --force_combine
    [ "${status}" -eq 0 ]
    [[ "${output}" == *"WARN"*"sample 'mixed' combines long and short reads"* ]]
}

# ------------------------------------------------------------------ OUT-03

@test "OUT-03a --publish_mode defaults to copy" {
    run nf_flat
    [[ "${output}" == *"params.publish_mode = 'copy'"* ]]
}

@test "OUT-03b copy, link, symlink and rellink are accepted; others are not" {
    local mode
    for mode in copy link symlink rellink ; do
        nf_valid -stub-run --publish_mode "${mode}"
        [ "${status}" -eq 0 ] || { echo "--publish_mode ${mode} refused"; return 1; }
    done
    for mode in move copyNoFollow COPY ; do
        nf_valid --publish_mode "${mode}"
        [ "${status}" -ne 0 ] || { echo "--publish_mode ${mode} accepted"; return 1; }
        [[ "${output}" == *"'publish_mode' must be one of"* ]]
        no_process_ran
    done
}
