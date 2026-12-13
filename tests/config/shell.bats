#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# Task shell:
#   WF-04 a failure inside a pipe fails the task: every task script runs
#         under bash -euo pipefail, so `tool | sort > out` cannot succeed
#         with an empty output when the tool fails (found on the first
#         real Illumina run: minimap2 failed, sort wrote an empty PAF)

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export RUN="${BATS_FILE_TMPDIR}/all"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${RUN}" --input "${SHEETS}/all_platforms.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${RUN}/status")" = "0" ] || { cat "${RUN}/log"; return 1; }
}

@test "WF-04e every task script runs under bash -euo pipefail" {
    local scripts
    scripts="$(find "${RUN}/work" -name .command.sh | wc -l)"
    [ "${scripts}" -gt 15 ]
    local first_lines
    first_lines="$(find "${RUN}/work" -name .command.sh -exec head -n 1 {} \; | LC_ALL=C sort -u)"
    [ "${first_lines}" = "#!/bin/bash -euo pipefail" ] || { echo "${first_lines}"; return 1; }
}

@test "WF-04f a tool failing inside a pipe fails the run" {
    # A process whose script pipes a failing command into a succeeding one.
    cat > "${BATS_TEST_TMPDIR}/pipe.nf" <<'NF'
process PIPE {
    output:
    path 'out.txt'
    script:
    """
    false | sort > out.txt
    """
}
workflow { PIPE() }
NF
    run nextflow run "${BATS_TEST_TMPDIR}/pipe.nf" -c "${REPO_ROOT}/nextflow.config" \
        -ansi-log false -work-dir "${BATS_TEST_TMPDIR}/work" \
        --input "${SHEETS}/all_platforms.csv" --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
}
