#!/usr/bin/env bats
#
# D21: the reads are classified against both isomers, each doubled, under
# -stub-run:
#   CLS-01 the draft classification maps to the draft's isomers
#          (DRAFT_ISOMERS, from the selected candidate's IR coordinates),
#          the final classification to MAKE_ISOMERS's; an IR-less
#          plastome (no isomer) falls back to the doubled plastome
#
# A reads from isomer B, aligned to isomer A alone, left an end uncovered
# at an IR/SSC junction and looked like a NUPT junction (found on the
# demo).

bats_require_minimum_version 1.5.0

setup_file() {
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

# The one .command.sh of process $1, task tag $2, in run $3.
script_in() {
    local -a files
    mapfile -t files < <(task_script "${1}" "${2}" "${3}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1} (${2}): ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

@test "CLS-01b the final classification maps the reads to both isomers" {
    run script_in MINIMAP2_CLASSIFY_FINAL ont_s:classify_final "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"ont_s.isomers.fasta"* ]] || { echo "${output}"; return 1; }
}

@test "CLS-01c the draft classification maps the reads to the draft's isomers" {
    # under -stub-run the script is the stub: the staged input tells
    local -a files
    mapfile -t files < <(task_script DRAFT_ISOMERS ont_s "${SHARED}")
    [ "${#files[@]}" -eq 1 ] || { echo "DRAFT_ISOMERS: ${#files[@]} task(s)"; return 1; }
    [ -e "$(dirname "${files[0]}")/ont_s.draft.coords.tsv" ] || { ls "$(dirname "${files[0]}")"; return 1; }
    run script_in MINIMAP2_CLASSIFY_DRAFT ont_s:classify_draft "${SHARED}"
    [[ "${output}" == *"ont_s.isomers.fasta"* ]] || { echo "${output}"; return 1; }
}

@test "CLS-01d an IR-less plastome is classified against itself, doubled" {
    printf "process { withName: 'MAKE_ISOMERS' { afterScript = ': > ont_s.isomers.fasta' } }\n" \
        > "${BATS_TEST_TMPDIR}/irless.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/irless.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run script_in MINIMAP2_CLASSIFY_FINAL ont_s:classify_final "${BATS_TEST_TMPDIR}"
    [[ "${output}" == *"ont_s.x2.fasta"* ]] || { echo "${output}"; return 1; }
}
