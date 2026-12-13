#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# Reproducibility:
#   RPR-02 --seed reaches every seeded tool (checked in each task's
#          .command.sh under -stub-run, where the stub records the same
#          command line as the script)
#   RPR-03 Flye --deterministic by default, removable
#   RPR-04 thread-order-dependent outputs are sorted before our scripts
#          read them
#   RPR-07 the seed is recorded in params.json and in the run summary
#
# One stub run of the all-platforms samplesheet (every module, the seeded
# one included) is shared by the RPR-02 and RPR-04 tests.

bats_require_minimum_version 1.5.0

# Seeded processes and the option that carries the seed. Grows with every
# seeded module (rasusa comes with SUB, M1).
# RPR-02c fails when a module reads params.seed without a line here.
readonly -a SEEDED=(
    "GETORGANELLE_ASSEMBLE --random-seed"
    "RASUSA_ASSEMBLY --seed"
    "RASUSA_POLISH --seed"
)

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/seed42"
    mkdir -p "${SHARED}"
    if command -v nextflow > /dev/null 2>&1 ; then
        (cd "${SHARED}" && nextflow run "${REPO_ROOT}/main.nf" -ansi-log false \
            -stub-run -work-dir "${SHARED}/work" \
            --input "${SHEETS}/all_platforms.csv" --outdir "${SHARED}/out" \
            "${DEFAULT_DB_ARGS[@]}" --seed 42 \
            > "${SHARED}/log" 2>&1 ; echo $? > "${SHARED}/status")
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# The .command.sh of every task of process $1 in the run whose trace and
# work directory are under $2: the trace's hash column (ab/cdef12) is the
# start of the task directory.
command_files() {
    local -r process="${1}"
    local -r run="${2}"
    awk -F'\t' -v want="${process}" '
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "hash") h = i }; next }
        { name = $n; sub(/ \(.*$/, "", name); k = split(name, p, ":"); if (p[k] == want) print $h }
    ' "${run}/out/pipeline_info/execution_trace.txt" \
    | while read -r hash ; do
        printf '%s\n' "${run}"/work/"${hash}"*/.command.sh
    done
}

# ------------------------------------------------------------------ RPR-02

@test "RPR-02a the shared --seed 42 stub run succeeded" {
    [ "$(cat "${SHARED}/status")" = "0" ] || { cat "${SHARED}/log"; return 1; }
}

@test "RPR-02b every task of every seeded process carries the seed" {
    local entry process option file
    for entry in "${SEEDED[@]}" ; do
        process="${entry%% *}"
        option="${entry#* }"
        run command_files "${process}" "${SHARED}"
        [ -n "${output}" ] || { echo "${process} did not run"; return 1; }
        while read -r file ; do
            grep -qe "${option} 42\b" "${file}" || {
                echo "${process}: ${file} lacks '${option} 42'"; return 1
            }
        done <<< "${output}"
    done
}

@test "RPR-02c every module that reads params.seed is in the seeded list" {
    local file process
    while read -r file ; do
        process="$(sed -nE 's/^process ([A-Z0-9_]+).*/\1/p' "${file}")"
        # The names it runs under: its aliases (include { X as Y }), or
        # its own name when it has none.
        local names
        names="$(sed -nE "s/^include \{ *${process} +as +([A-Z0-9_]+) *\}.*/\1/p" \
                     "${REPO_ROOT}"/subworkflows/*.nf "${REPO_ROOT}"/workflows/*.nf)"
        [ -n "${names}" ] || names="${process}"
        local name
        local missing=""
        while read -r name ; do
            printf '%s\n' "${SEEDED[@]}" | grep -q "^${name} " || missing="${missing} ${name}"
        done <<< "${names}"
        [ -z "${missing}" ] || {
            echo "${process} (${file}) reads params.seed; not in SEEDED:${missing}"
            return 1
        }
    done < <(grep -l 'params\.seed' "${REPO_ROOT}"/modules/*.nf)
}

@test "RPR-02d the default seed (1) reaches the tools too" {
    nf_run -stub-run --input "${SHEETS}/illumina.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -eq 0 ]
    run command_files GETORGANELLE_ASSEMBLE "${BATS_TEST_TMPDIR}"
    [ -n "${output}" ]
    grep -q -e "--random-seed 1\b" "${output}"
}

# ------------------------------------------------------------------ RPR-03

@test "RPR-03a Flye runs with --deterministic by default" {
    run command_files FLYE_ASSEMBLE "${SHARED}"
    [ -n "${output}" ]
    local file
    while read -r file ; do
        grep -q -e "--deterministic" "${file}" || { echo "${file}"; return 1; }
    done <<< "${output}"
}

@test "RPR-03b --flye_deterministic false removes it" {
    nf_valid -stub-run --flye_deterministic false
    [ "${status}" -eq 0 ]
    run command_files FLYE_ASSEMBLE "${BATS_TEST_TMPDIR}"
    [ -n "${output}" ]
    local file
    while read -r file ; do
        grep -q "flye " "${file}"
        ! grep -q -e "--deterministic" "${file}" || { echo "${file}"; return 1; }
    done <<< "${output}"
}

# ------------------------------------------------------------------ RPR-04

@test "RPR-04 every minimap2 PAF is sorted" {
    # minimap2's record order depends on the thread count. In M0 only
    # Racon reads a PAF (MINIMAP2_RACON1, MINIMAP2_RACON2); the module
    # pipes it through a C-locale sort on read, target and positions, so
    # the scripts of M1 (CLS) get it sorted too.
    run command_files MINIMAP2_RACON1 "${SHARED}"
    [ -n "${output}" ]
    local file
    while read -r file ; do
        grep -qE "minimap2 .*\| LC_ALL=C sort -k1,1 -k6,6 -k8,8n" "${file}" || {
            echo "${file} does not sort the PAF"; return 1
        }
    done <<< "${output}"
}

# ------------------------------------------------------------------ RPR-07

@test "RPR-07a the seed is written to pipeline_info/params.json" {
    run python3 -c "
import json, sys
print(json.load(open('${SHARED}/out/pipeline_info/params.json'))['params']['seed'])"
    [ "${output}" = "42" ]
}

@test "RPR-07b the seed is printed in the run summary" {
    grep -qE '^ *seed +: 42$' "${SHARED}/log"
}
