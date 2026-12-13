#!/usr/bin/env bats
#
# A long+short sample (SS-05) on the long-read path, under -stub-run:
#   POL-04 the long-read polisher first, then the short reads, then the
#          IR step (POL-03)
#
# pair_s has an ONT row (polisher medaka) and an Illumina row.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/pair"
    mkdir -p "${SHARED}"
    {
        echo "sample,biosample,platform,reads_1,reads_2"
        echo "pair_s,BS_PAIR,ont,${FIXTURES}/reads/ont.fastq,"
        echo "pair_s,BS_PAIR,illumina,${FIXTURES}/reads/ill_R1.fastq,${FIXTURES}/reads/ill_R2.fastq"
    } > "${BATS_FILE_TMPDIR}/pair.csv"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${BATS_FILE_TMPDIR}/pair.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

# The one .command.sh of process $1 for pair_s.
script_of() {
    local -a files
    mapfile -t files < <(task_script "${1}" pair_s "${SHARED}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1}: ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

@test "POL-04a the short reads polish the long-read polisher's output" {
    run script_of MEDAKA_CONSENSUS
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run script_of BWAMEM2_ALIGN
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"pair_s.medaka.fasta"* ]] || { echo "${output}"; return 1; }
}

@test "POL-04b the IR step gets the short-read-polished sequence" {
    run script_of PYPOLCA_POLISH
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"pair_s.polypolish.fasta"* ]] || { echo "${output}"; return 1; }
    run script_of MINIMAP2_SELF_POLISHED
    [[ "${output}" == *"pair_s.pypolca.fasta"* ]] || { echo "${output}"; return 1; }
    run script_of SYNC_IR
    [[ "${output}" == *"pair_s.pypolca.fasta"* ]] || { echo "${output}"; return 1; }
}
