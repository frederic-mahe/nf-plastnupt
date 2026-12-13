#!/usr/bin/env bats
#
# The coverage of the recruited reads, under -stub-run:
#   QC-03 nanoq statistics of the recruited reads (NANOQ_RECRUITED)
#   SUB-01 a warning when they hold less than the target coverage
#
# The NANOQ_STATS stub records 4 bases: 4 / 160,000 bp is far below the
# default 100x target, and exactly 1x of a 4 bp plastome.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/ont"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${SHEETS}/ont.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

@test "QC-03b nanoq statistics of the recruited reads are published" {
    local -a files
    mapfile -t files < <(task_script NANOQ_RECRUITED ont_s:recruited "${SHARED}")
    [ "${#files[@]}" -eq 1 ] || { echo "NANOQ_RECRUITED: ${#files[@]} task(s)"; return 1; }
    grep -q "nanoq -i ont_s.recruited.fastq.gz -s -vv > ont_s.recruited.nanoq.txt" "${files[0]}" \
        || { cat "${files[0]}"; return 1; }
    [ -f "${SHARED}/out/ont_s/qc/ont_s.recruited.nanoq.txt" ]
}

@test "SUB-01b below the target coverage, a warning names the sample and the coverage reached" {
    grep -q "WARN: ont_s: the recruited reads give 0.0x of the 100x target coverage; all of them go on to assembly" \
        "${SHARED}/log" || { cat "${SHARED}/log"; return 1; }
}

@test "SUB-01c at the target coverage, no warning" {
    nf_valid -stub-run --target_coverage 1 --plastome_size 4
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"the recruited reads give"* ]] || { echo "${output}"; return 1; }
}
