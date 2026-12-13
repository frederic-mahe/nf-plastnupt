#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# RPR-08 -resume reruns a task whose command line changed: each module
#        builds its command in an `ext` closure that the task hash covers,
#        not in a function called from script: (Nextflow hashes the script
#        block's source, not what a function returns)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
}

@test "RPR-08a no module builds its command outside an ext closure" {
    local f
    for f in "${REPO_ROOT}"/modules/*.nf ; do
        if grep -qE '^ *def [a-z_]+ = [a-z0-9_]+_(command|check|circular)\(' "${f}" ; then
            echo "${f}: command built in script:/stub:"; return 1
        fi
        if grep -qE '[$][{][a-z0-9_]+[(]' "${f}" ; then
            echo "${f}: function called inside script:/stub:"; return 1
        fi
        # A second `ext` directive replaces the first one's map.
        if [ "$(grep -cE '^ *ext [a-z]+:' "${f}")" -gt 1 ] ; then
            echo "${f}: more than one ext directive"; return 1
        fi
        if grep -qE '^def [a-z0-9_]+_command\(' "${f}" ; then
            grep -q 'ext command: {' "${f}" || { echo "${f}: no ext command"; return 1; }
            grep -q '[$]{task.ext.command}' "${f}" || { echo "${f}: ext command unused"; return 1; }
        fi
    done
}

# The status of process $1 in the last run's trace under $2.
trace_status() {
    awk -F'\t' -v want="${1}" '
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "status") s = i }; next }
        { split($n, a, " "); k = split(a[1], p, ":"); if (p[k] == want) print $s }
    ' "${2}/out/pipeline_info/execution_trace.txt" | sort -u
}

@test "RPR-08b a changed command function reruns its task on -resume, and only it" {
    require_tools nextflow
    local -r copy="${BATS_TEST_TMPDIR}/pipeline"
    mkdir -p "${copy}"
    (cd "${REPO_ROOT}" && cp -r main.nf nextflow.config assets bin conf modules \
        subworkflows workflows "${copy}/")
    local -a args=(-stub-run -ansi-log false -work-dir "${BATS_TEST_TMPDIR}/work"
                   --input "${SHEETS}/ont.csv" --outdir "${BATS_TEST_TMPDIR}/out")
    cd "${BATS_TEST_TMPDIR}" || return 1
    run nextflow run "${copy}/main.nf" "${args[@]}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "$(trace_status MEDAKA_CONSENSUS "${BATS_TEST_TMPDIR}")" = "COMPLETED" ]
    # A new option in Medaka's command function only.
    sed -i 's/"medaka_consensus -i /"medaka_consensus -f -i /' "${copy}/modules/medaka_consensus.nf"
    grep -q 'medaka_consensus -f -i' "${copy}/modules/medaka_consensus.nf"
    run nextflow run "${copy}/main.nf" -resume "${args[@]}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "$(trace_status MEDAKA_CONSENSUS "${BATS_TEST_TMPDIR}")" = "COMPLETED" ] \
        || { echo "MEDAKA_CONSENSUS: $(trace_status MEDAKA_CONSENSUS "${BATS_TEST_TMPDIR}")"; return 1; }
    [ "$(trace_status FLYE_ASSEMBLE "${BATS_TEST_TMPDIR}")" = "CACHED" ] \
        || { echo "FLYE_ASSEMBLE: $(trace_status FLYE_ASSEMBLE "${BATS_TEST_TMPDIR}")"; return 1; }
}

@test "RPR-08c no task script renders an ext value as null" {
    require_tools nextflow
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run grep -lw null "${BATS_TEST_TMPDIR}"/work/*/*/.command.sh
    [ -z "${output}" ] || { echo "${output}"; return 1; }
}
