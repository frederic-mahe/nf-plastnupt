#!/usr/bin/env bats
#
# WF-05: each sample is processed independently. A failure in one sample
# does not alter another sample's published outputs, and the run still
# exits non-zero (WF-04): per-sample steps are ignored on failure,
# `workflow.failOnIgnore` turns any ignored failure into a non-zero exit
# (nf-mitonumt's D08, taken over by D01).
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf), for the M0 graph
# (D13).
#
# Failures are injected with test-only configs: `beforeScript = 'exit 1'`
# fails a task under -stub-run as a real tool failure would; a closure on
# task.tag fails one sample only.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    # The reference: every sample's published files on the happy path.
    export HAPPY="${BATS_FILE_TMPDIR}/happy"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${HAPPY}" --input "${SHEETS}/all_platforms.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${HAPPY}/status")" = "0" ] || {
        echo "happy-path reference run failed"; cat "${HAPPY}/log"; return 1
    }
}

# fail_when PROCESS GROOVY_CONDITION_ON_task.tag
fail_when() {
    printf "process { withName: '%s' { beforeScript = { %s ? 'exit 1' : 'true' } } }\n" \
        "${1}" "${2}" > "${BATS_TEST_TMPDIR}/fail.config"
}

run_all_platforms() {
    nf_run -stub-run -c "${BATS_TEST_TMPDIR}/fail.config" \
        --input "${SHEETS}/all_platforms.csv" \
        --outdir "${BATS_TEST_TMPDIR}/out"
}

# Every published file of SAMPLE, with its checksum, relative to the outdir.
published() {
    (cd "${1}" && find "${2}" -type f -exec md5sum {} + | LC_ALL=C sort -k2)
}

# Samples other than ${1}: identical published files in both runs.
others_unaltered() {
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        [ "${sample}" = "${1}" ] && continue
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.plastome.fa" ] || {
            echo "${sample}: no plastome"; return 1
        }
        [ "$(published "${BATS_TEST_TMPDIR}/out" "${sample}")" \
          = "$(published "${HAPPY}/out" "${sample}")" ] || {
            echo "${sample}: published files differ from the happy path"; return 1
        }
    done
}

@test "WF-05a a failed assembly leaves the other samples' outputs unaltered" {
    fail_when FLYE_ASSEMBLE "task.tag == 'clr_s'"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    others_unaltered clr_s
    [ ! -e "${BATS_TEST_TMPDIR}/out/clr_s/clr_s.plastome.fa" ]
}

@test "WF-05b the failed sample is named in the log" {
    fail_when FLYE_ASSEMBLE "task.tag == 'clr_s'"
    run_all_platforms
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"FLYE_ASSEMBLE"*"clr_s"* ]] || { echo "${output}"; return 1; }
}

@test "WF-05d a failure in one sample's last step spares the others" {
    fail_when FINALIZE_PLASTOME "task.tag == 'hifi_s'"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    others_unaltered hifi_s
}

@test "WF-05e software_versions.yml is still written after an ignored failure" {
    fail_when FLYE_ASSEMBLE "task.tag == 'clr_s'"
    run_all_platforms
    [ "${status}" -ne 0 ]
    [ -s "${BATS_TEST_TMPDIR}/out/pipeline_info/software_versions.yml" ]
}

@test "WF-05f a failure in the retry range spares the others once retries run out" {
    # Found on a real nf-mitonumt run (2026-11-29): after the last retry
    # Nextflow stopped the whole run and killed the other samples' tasks.
    printf "process { withName: 'RACON_POLISH1' { beforeScript = 'exit 137' } }\n" \
        > "${BATS_TEST_TMPDIR}/fail.config"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    # the first attempt and two retries
    [ "$(grep -c 'RACON_POLISH1' "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt")" -eq 3 ]
    others_unaltered clr_s
}
