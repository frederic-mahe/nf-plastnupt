#!/usr/bin/env bats
#
# Annotation (M2), under -stub-run:
#   ANN-01 Chloë on every final plastome, pinned image, GFF3 published
#   ANN-02 tRNAscan-SE -O on every final plastome, published
#   ANN-03 the GenBank file built from the plastome and Chloë's GFF3
#   ANN-04 --skip_annotation; the conda profile without a container
#          engine skips Chloë and the GenBank file, with a warning (D22)

bats_require_minimum_version 1.5.0

readonly CHLOE_IMAGE='ghcr.io/frederic-mahe/nf-plastnupt/chloe:0.1.18-1@sha256:5a294b22fdd54a58e8448a030b842260db818bddbf549558acd2c21097373b01'
readonly ANN_PROCESSES=(CHLOE_ANNOTATE TRNASCAN_SE GFF_TO_GENBANK)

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

# The one .command.sh of process $1 with tag $2 in run $3.
script_in() {
    local -a files
    mapfile -t files < <(task_script "${1}" "${2}" "${3}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1} (${2}): ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

# Names of the processes that ran in run $1 (last component, no tag).
processes_in() {
    awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") n = i; next }
        { split($n, a, " "); k = split(a[1], p, ":"); print p[k] }
    ' "${1}/out/pipeline_info/execution_trace.txt" | sort -u
}

# ------------------------------------------------------------------ ANN-01

@test "ANN-01a Chloë annotates the final plastome of both paths" {
    shared_ok
    local sample
    for sample in ont_s ill_s ; do
        run script_in CHLOE_ANNOTATE "${sample}" "${SHARED}"
        [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
        [[ "${output}" == *"chloe annotate --no-transform -o . ${sample}.plastome.fa"* ]] || { echo "${output}"; return 1; }
    done
}

@test "ANN-01b the Chloë image is pinned by digest" {
    grep -qF "container '${CHLOE_IMAGE}'" "${REPO_ROOT}/modules/chloe_annotate.nf"
}

@test "ANN-01c the GFF3 is published in annotation/chloe/" {
    shared_ok
    [ -s "${SHARED}/out/ont_s/annotation/chloe/ont_s.chloe.gff" ]
    [ -s "${SHARED}/out/ill_s/annotation/chloe/ill_s.chloe.gff" ]
}

# ------------------------------------------------------------------ ANN-02

@test "ANN-02a tRNAscan-SE runs in organellar mode, published in annotation/trnascan/" {
    shared_ok
    run script_in TRNASCAN_SE ont_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"tRNAscan-SE -O "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *" ont_s.plastome.fa"* ]] || { echo "${output}"; return 1; }
    [ -e "${SHARED}/out/ont_s/annotation/trnascan/ont_s.trnascan.txt" ]
    [ -e "${SHARED}/out/ont_s/annotation/trnascan/ont_s.trnascan.ss" ]
}

# ------------------------------------------------------------------ ANN-03

@test "ANN-03b the GenBank file is built from the plastome and the GFF3, dated" {
    shared_ok
    run script_in GFF_TO_GENBANK ont_s "${SHARED}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" =~ gff_to_genbank.py\ --fasta\ ont_s.plastome.fa\ --gff\ ont_s.chloe.gff\ --date\ [0-9]{2}-[A-Z]{3}-[0-9]{4}\ --out\ ont_s.plastome.gbk ]] || { echo "${output}"; return 1; }
    [ -s "${SHARED}/out/ont_s/ont_s.plastome.gbk" ]
}

# ------------------------------------------------------------------ ANN-04

@test "ANN-04a --skip_annotation runs no annotation step" {
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/ont.csv" --skip_annotation true
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -eq 0 ] || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    run processes_in "${BATS_TEST_TMPDIR}"
    local name
    for name in "${ANN_PROCESSES[@]}" ; do
        [[ $'\n'"${output}"$'\n' != *$'\n'"${name}"$'\n'* ]] || { echo "${name} ran"; return 1; }
    done
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/annotation" ]
}

@test "ANN-04b --skip_annotation must be a boolean" {
    nf_valid -stub-run --skip_annotation maybe
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'skip_annotation' must be true or false"* ]] || { echo "${output}"; return 1; }
}

@test "ANN-04c the conda profile skips Chloë and the GenBank file, with a warning" {
    # conda enabled, but no environment built: every process runs on the
    # host, as under the conda profile with the environments in place
    printf "process { withName: '.*' { conda = null } }\n" > "${BATS_TEST_TMPDIR}/noenv.config"
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/ont.csv" \
        -profile conda -c "${BATS_TEST_TMPDIR}/noenv.config"
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -eq 0 ] || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    grep -q "WARN.*Chlo.*${CHLOE_IMAGE%%@*}" "${BATS_TEST_TMPDIR}/log" || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    run processes_in "${BATS_TEST_TMPDIR}"
    [[ $'\n'"${output}"$'\n' == *$'\n'TRNASCAN_SE$'\n'* ]] || { echo "${output}"; return 1; }
    [[ $'\n'"${output}"$'\n' != *$'\n'CHLOE_ANNOTATE$'\n'* ]] || { echo "${output}"; return 1; }
    [[ $'\n'"${output}"$'\n' != *$'\n'GFF_TO_GENBANK$'\n'* ]] || { echo "${output}"; return 1; }
}
