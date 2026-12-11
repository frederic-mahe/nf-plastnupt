#!/usr/bin/env bats
#
# Summaries (M2), under -stub-run:
#   RPT-01 every sample with a final plastome gets its summary row, from
#          the tables of its path (SAMPLE_SUMMARY)
#   RPT-02 the run summary has a row per samplesheet sample, failed ones
#          included (RUN_SUMMARY)
#
# Both scripts are standard-library Python and run for real under
# -stub-run (STB-01 exempt), on the stubs' tables.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/all"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${SHEETS}/all_platforms.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

shared_ok() {
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

script_in() {
    local -a files
    mapfile -t files < <(task_script "${1}" "${2}" "${3}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1} (${2}): ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

# Column $2 of the run summary row of sample $1 in output directory $3.
cell() {
    awk -F'\t' -v s="${1}" -v c="${2}" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i; next }
        $1 == s { print $k }
    ' "${3}/pipeline_info/summary.tsv"
}

# ------------------------------------------------------------------ RPT-01

@test "RPT-01e a long-path sample's summary reads every table of its path" {
    shared_ok
    run script_in SAMPLE_SUMMARY ont_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local option
    for option in layout nanoq classes junctions candidates isomers gff trnascan ; do
        [[ "${output}" == *"--${option} "* ]] || { echo "no --${option}: ${output}"; return 1; }
    done
    [ -s "${SHARED}/out/ont_s/ont_s.summary.tsv" ]
}

@test "RPT-01f a short-path sample's summary reads its path's tables, no NUPT nor isomers (SRP-12)" {
    shared_ok
    run script_in SAMPLE_SUMMARY ill_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local option
    for option in layout nanoq classes depth gff trnascan ; do
        [[ "${output}" == *"--${option} "* ]] || { echo "no --${option}: ${output}"; return 1; }
    done
    for option in junctions candidates isomers ; do
        [[ "${output}" != *"--${option} "* ]] || { echo "--${option}: ${output}"; return 1; }
    done
    [[ "${output}" == *"ill_s.raw_1.nanoq.txt"*"ill_s.raw_2.nanoq.txt"* ]] || { echo "${output}"; return 1; }
    [ -s "${SHARED}/out/ill_s/ill_s.summary.tsv" ]
}

@test "RPT-01g without annotation the summary has no annotation input" {
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/ont.csv" --skip_annotation true
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -eq 0 ] || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    run script_in SAMPLE_SUMMARY ont_s "${BATS_TEST_TMPDIR}"
    [[ "${output}" != *"--gff "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" != *"--trnascan "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"--layout "* ]] || { echo "${output}"; return 1; }
}

# ------------------------------------------------------------------ RPT-02

@test "RPT-02e the run summary has one row per sample, sorted" {
    shared_ok
    run cut -f 1,2,3 "${SHARED}/out/pipeline_info/summary.tsv"
    [ "${output}" = "$(printf 'sample\tplatform\tstatus\nclr_s\tpacbio_clr\tok\nhifi_s\tpacbio_hifi\tok\nill_s\tillumina\tok\nont_s\tont\tok\npair_s\tont\tok')" ] || { echo "${output}"; return 1; }
    [ "$(cell ont_s layout "${SHARED}/out")" = tripartite ]
    [ "$(cell ont_s filtered_reads "${SHARED}/out")" = 1 ]
    [ "$(cell ill_s layout "${SHARED}/out")" = tripartite ]
    [ "$(cell ill_s nupt_junctions "${SHARED}/out")" = "" ]
    [ "$(cell ill_s isomer_a_spanning "${SHARED}/out")" = "" ]
}

@test "RPT-02f a failed sample gets a failed row in the run summary" {
    # ont_s's assembly fails (ASM-04, injected as in sample_failures.bats)
    printf "process { withName: 'FLYE_ASSEMBLE' { beforeScript = { task.tag.tokenize(':')[0] == 'ont_s' ? 'exit 1' : 'true' } } }\n" \
        > "${BATS_TEST_TMPDIR}/inject.config"
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/long_reads.csv" \
        -c "${BATS_TEST_TMPDIR}/inject.config"
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -ne 0 ] || { echo "the run did not fail"; return 1; }
    [ "$(cell ont_s status "${BATS_TEST_TMPDIR}/out")" = failed ] || { cat "${BATS_TEST_TMPDIR}/out/pipeline_info/summary.tsv"; return 1; }
    [ "$(cell ont_s platform "${BATS_TEST_TMPDIR}/out")" = ont ]
    [ "$(cell clr_s status "${BATS_TEST_TMPDIR}/out")" = ok ]
    [ "$(cell hifi_s status "${BATS_TEST_TMPDIR}/out")" = ok ]
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.summary.tsv" ]
}

@test "RPT-02g with every sample failed the run summary still lists them" {
    printf "process { withName: 'FLYE_ASSEMBLE' { beforeScript = 'exit 1' } }\n" \
        > "${BATS_TEST_TMPDIR}/inject.config"
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/ont.csv" \
        -c "${BATS_TEST_TMPDIR}/inject.config"
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -ne 0 ] || { echo "the run did not fail"; return 1; }
    run cut -f 1,2,3 "${BATS_TEST_TMPDIR}/out/pipeline_info/summary.tsv"
    [ "${output}" = "$(printf 'sample\tplatform\tstatus\nont_s\tont\tfailed')" ] || { echo "${output}"; return 1; }
}

# ------------------------------------------------------------------ RPT-03

@test "RPT-03a a long-path sample's depth comes from its final mapping" {
    shared_ok
    run script_in PLASTOME_DEPTH ont_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" =~ plastome_depth\.py\ --paf\ ont_s\.classify_final\.paf\ --classes\ ont_s\.read_classes\.tsv\ --layout\ [^\ ]+\ --out\ ont_s\.depth\.tsv ]] \
        || { echo "${output}"; return 1; }
    run script_in SAMPLE_SUMMARY ont_s "${SHARED}"
    [[ "${output}" == *"--depth "* ]] || { echo "${output}"; return 1; }
    [ -n "$(cell ont_s mean_depth "${SHARED}/out")" ]
    [ -n "$(cell ont_s min_depth "${SHARED}/out")" ]
}

@test "RPT-03b a short-path sample's depth comes from its final mapping too (SRP-11)" {
    shared_ok
    run script_in PLASTOME_DEPTH ill_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" =~ plastome_depth\.py\ --paf\ ill_s\.classify_final\.paf\ --classes\ ill_s\.read_classes\.tsv\ --layout\ [^\ ]+\ --out\ ill_s\.depth\.tsv ]] \
        || { echo "${output}"; return 1; }
    run script_in SAMPLE_SUMMARY ill_s "${SHARED}"
    [[ "${output}" == *"--depth "* ]] || { echo "${output}"; return 1; }
    [ -n "$(cell ill_s mean_depth "${SHARED}/out")" ]
}
