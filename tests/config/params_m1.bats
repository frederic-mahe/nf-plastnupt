#!/usr/bin/env bats
#
# Startup validation of the M1 parameters, and their defaults (D14):
#   QC-04  --min_read_quality, --min_read_length
#   RCR-04 --bait_nucleotides, --bait_min_identity,
#          --bait_min_aligned_fraction
#   SUB-02 --target_coverage
#   LAY-07 --plastome_min_length, --plastome_max_length, --ir_min_length
#   CLS-05 --plastid_min_aligned_fraction, --nupt_min_flank,
#          --nupt_min_plastid
#   NPT-05 --nupt_cluster_distance
#   ISO-03 --iso_min_anchor
#
# Each rejected value must stop before the first process. One stub run
# takes every parameter at a valid non-default value.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# Every value after the first two arguments must be rejected with the
# message $2 for parameter $1.
rejects() {
    local -r name="${1}"
    local -r message="${2}"
    shift 2
    local value
    for value in "$@" ; do
        nf_valid --"${name}" "${value}"
        [ "${status}" -ne 0 ] || { echo "--${name} '${value}' accepted"; return 1; }
        [[ "${output}" == *"'${name}' ${message}"* ]] || {
            echo "--${name} '${value}': no message"; echo "${output}"; return 1
        }
        no_process_ran
    done
}

# ------------------------------------------------------------- defaults

@test "QC-04a RCR-04a SUB-02a LAY-07a CLS-05a NPT-05a ISO-03a defaults (D14, D12)" {
    run nf_flat
    local expected
    for expected in \
        "params.min_read_quality = 10" \
        "params.min_read_length = 1000" \
        "params.bait_nucleotides = null" \
        "params.bait_min_identity = 0.7" \
        "params.bait_min_aligned_fraction = 0.5" \
        "params.target_coverage = 100" \
        "params.plastome_min_length = 100000" \
        "params.plastome_max_length = 250000" \
        "params.ir_min_length = 1000" \
        "params.plastid_min_aligned_fraction = 0.9" \
        "params.nupt_min_flank = 500" \
        "params.nupt_min_plastid = 500" \
        "params.nupt_cluster_distance = 100" \
        "params.iso_min_anchor = 1000" ; do
        [[ "${output}" == *"${expected}"* ]] || { echo "missing: ${expected}"; return 1; }
    done
}

@test "QC-04b RCR-04b SUB-02b LAY-07b CLS-05b NPT-05b ISO-03b valid values run" {
    printf '>bait\nACGT\n' > "${BATS_TEST_TMPDIR}/bait.fasta"
    nf_valid -stub-run --min_read_quality 0 --min_read_length 1 \
        --bait_nucleotides "${BATS_TEST_TMPDIR}/bait.fasta" \
        --bait_min_identity 1 --bait_min_aligned_fraction 0.01 \
        --target_coverage 1 --plastome_min_length 5000 \
        --plastome_max_length 5000 --ir_min_length 1 \
        --plastid_min_aligned_fraction 1 --nupt_min_flank 1 \
        --nupt_min_plastid 1 --nupt_cluster_distance 0 --iso_min_anchor 1
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "QC-04c RCR-04c the M1 parameters are recorded in params.json" {
    nf_valid -stub-run --target_coverage 50 --nupt_min_flank 700
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" <<'EOF'
import json, sys
p = json.load(open(sys.argv[1]))["params"]
assert p["target_coverage"] == 50, p
assert p["nupt_min_flank"] == 700, p
assert p["min_read_length"] == 1000, p
assert p["bait_min_identity"] == 0.7, p
assert p["bait_nucleotides"] is None, p
EOF
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

# ---------------------------------------------------------------- QC-04

@test "QC-04d --min_read_quality must be a non-negative number" {
    rejects min_read_quality "must be a non-negative number" -1 abc ''
}

@test "QC-04e --min_read_length must be a positive integer" {
    rejects min_read_length "must be a positive integer" 0 1.5 abc
}

# --------------------------------------------------------------- RCR-04

@test "RCR-04d --bait_nucleotides must exist" {
    rejects bait_nucleotides "file not found" "${BATS_TEST_TMPDIR}/none.fasta"
}

@test "RCR-04e the bait cut-offs are numbers in (0, 1]" {
    rejects bait_min_identity "must be a number in (0, 1]" 0 1.1 abc
    rejects bait_min_aligned_fraction "must be a number in (0, 1]" 0 2 abc
}

# --------------------------------------------------------------- SUB-02

@test "SUB-02c --target_coverage must be a positive integer" {
    rejects target_coverage "must be a positive integer" 0 -5 2.5 abc
}

# --------------------------------------------------------------- LAY-07

@test "LAY-07c the length bounds are positive integers" {
    rejects plastome_min_length "must be a positive integer" 0 abc 1.5
    rejects plastome_max_length "must be a positive integer" 0 abc 1.5
    rejects ir_min_length "must be a positive integer" 0 abc 1.5
}

@test "LAY-07d --plastome_min_length must not exceed --plastome_max_length" {
    nf_valid --plastome_min_length 200000 --plastome_max_length 150000
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'plastome_min_length' (200000) must not exceed 'plastome_max_length' (150000)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

# --------------------------------------------------------------- CLS-05

@test "CLS-05c the classification parameters are checked" {
    rejects plastid_min_aligned_fraction "must be a number in (0, 1]" 0 1.5 x
    rejects nupt_min_flank "must be a positive integer" 0 abc
    rejects nupt_min_plastid "must be a positive integer" 0 abc
}

# --------------------------------------------------------------- NPT-05

@test "NPT-05c --nupt_cluster_distance must be a non-negative integer" {
    rejects nupt_cluster_distance "must be a non-negative integer" -1 1.5 abc
}

# --------------------------------------------------------------- ISO-03

@test "ISO-03c --iso_min_anchor must be a positive integer" {
    rejects iso_min_anchor "must be a positive integer" 0 -1 abc
}
