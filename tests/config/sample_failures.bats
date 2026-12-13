#!/usr/bin/env bats
#
# Samples that fail on the long-read path, under -stub-run:
#   RCR-05 no read recruited by the bait
#   ASM-03 no candidate plastome: partial result, then the sample fails
#   ASM-04 the assembler fails (D15: Flye is the long path's only one)
# In each case the other samples go on and the run exits non-zero
# (WF-04, WF-05).
#
# Failures are injected with test-only configs: an `afterScript` empties
# a stub's output for ont_s (it runs before the outputs are collected), a
# `beforeScript = 'exit 1'` fails a task as a real tool failure would.
# The ERROR line is read from the failing task's .command.err: Nextflow
# 26.04 prints an ignored task's stderr, 25.10 does not.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# after_script PROCESS SHELL: run SHELL after PROCESS's script, for ont_s
# (its tasks' tags start with the sample: ont_s, ont_s:flye).
after_script() {
    printf "process { withName: '%s' { afterScript = { task.tag.tokenize(':')[0] == 'ont_s' ? '%s' : 'true' } } }\n" \
        "${1}" "${2}" > "${BATS_TEST_TMPDIR}/inject.config"
}

# fail_when PROCESS: PROCESS fails for ont_s.
fail_when() {
    printf "process { withName: '%s' { beforeScript = { task.tag == 'ont_s' ? 'exit 1' : 'true' } } }\n" \
        "${1}" > "${BATS_TEST_TMPDIR}/inject.config"
}

run_long_reads() {
    nf_run -stub-run -c "${BATS_TEST_TMPDIR}/inject.config" \
        --input "${SHEETS}/long_reads.csv" \
        --outdir "${BATS_TEST_TMPDIR}/out"
}

# The .command.err of process $1's task for ont_s.
stderr_of() {
    local -a files
    mapfile -t files < <(task_script "${1}" ont_s "${BATS_TEST_TMPDIR}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1}: ${#files[@]} task(s)"; return 1; }
    cat "$(dirname "${files[0]}")/.command.err"
}

# ont_s has no plastome; clr_s and hifi_s have theirs.
only_ont_failed() {
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.plastome.fa" ] || { echo "ont_s has a plastome"; return 1; }
    local sample
    for sample in clr_s hifi_s ; do
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.plastome.fa" ] || { echo "${sample}: no plastome"; return 1; }
    done
}

@test "RCR-05a a sample with no recruited read fails, the others go on" {
    after_script FILTER_BAIT_HITS ': > ont_s.recruited.txt'
    run_long_reads
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    only_ont_failed
    run stderr_of SAMPLE_FAILED
    [[ "${output}" == *"ERROR: ont_s: no read recruited by the bait"* ]] || { echo "${output}"; return 1; }
    [ -z "$(task_script RASUSA_ASSEMBLY ont_s:assembly "${BATS_TEST_TMPDIR}")" ]
}

@test "ASM-03a with no candidate, the graph segments are published in partial/ and the sample fails" {
    after_script PLASTOME_LAYOUT ': > ont_s.flye.candidates.fasta'
    run_long_reads
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    only_ont_failed
    local -r partial="${BATS_TEST_TMPDIR}/out/ont_s/partial"
    grep -q '^>flye:' "${partial}/ont_s.partial.fasta" || { ls -R "${BATS_TEST_TMPDIR}/out/ont_s"; return 1; }
    [ "$(head -n 1 "${partial}/ont_s.partial.tsv")" = "$(printf 'segment\tlength\tdepth\tlinks')" ]
    run stderr_of SAMPLE_FAILED
    [[ "${output}" == *"ERROR: ont_s: no candidate plastome in the assembly graph; partial result in partial/"* ]] \
        || { echo "${output}"; return 1; }
    [ ! -e "${BATS_TEST_TMPDIR}/out/clr_s/partial" ]
}

@test "ASM-03b a failed sample keeps what it reached (OUT-04)" {
    after_script PLASTOME_LAYOUT ': > ont_s.flye.candidates.fasta'
    run_long_reads
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/qc/ont_s.recruitment.tsv" ]
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/assembly/ont_s.flye.gfa" ]
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/polish" ]
}

@test "ASM-04a when the assembler fails, the sample fails and the others go on" {
    fail_when FLYE_ASSEMBLE
    run_long_reads
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    only_ont_failed
    [ -z "$(task_script PLASTOME_LAYOUT ont_s "${BATS_TEST_TMPDIR}")" ]
}
