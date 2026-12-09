#!/usr/bin/env bash
#
# CI only: a `nextflow` stand-in, first on PATH, that runs the real
# Nextflow under a time limit.
#
# On GitHub, Nextflow 25.10.2 sometimes never exits (2026-11-30 and
# 2026-12-01: a different test each time, inside a test body or a
# setup_file, where BATS_TEST_TIMEOUT does not apply). Past the limit the
# JVM gets SIGQUIT, which makes it print a thread dump of every thread to
# its stdout (the test's captured output), then SIGKILL 10 s later. A copy
# of the run's .nextflow.log is kept in ${NFM_HANG_DIR}, which the
# workflow uploads as an artifact when the job fails.
#
#   NFM_REAL_NEXTFLOW     path of the real launcher (required)
#   NFM_NEXTFLOW_TIMEOUT  limit in seconds (default 900; the slowest
#                         test takes ~2 min)
#   NFM_HANG_DIR          where the logs of killed runs go (default:
#                         ${RUNNER_TEMP:-/tmp}/nextflow-hangs)

readonly REAL_NEXTFLOW="${NFM_REAL_NEXTFLOW:?NFM_REAL_NEXTFLOW is not set}"
readonly LIMIT="${NFM_NEXTFLOW_TIMEOUT:-900}"
readonly HANG_DIR="${NFM_HANG_DIR:-${RUNNER_TEMP:-/tmp}/nextflow-hangs}"

# The launcher exec's java, so ${pid} is the JVM. (GNU timeout is not
# used: under it the JVM died at the SIGQUIT without printing the dump.)
"${REAL_NEXTFLOW}" "$@" &
readonly pid=$!
sleep "${LIMIT}" &
readonly watchdog=$!

# Whichever ends first (bash >= 5.1 for -p).
finished=""
wait -n -p finished "${pid}" "${watchdog}"
status=$?
timed_out=false
if [[ "${finished}" == "${pid}" ]] ; then
    kill "${watchdog}" 2> /dev/null
else
    timed_out=true
    kill -QUIT "${pid}" 2> /dev/null
    sleep 10
    kill -KILL "${pid}" 2> /dev/null
    wait "${pid}"
    status=$?
fi

if "${timed_out}" ; then
    mkdir -p "${HANG_DIR}"
    stamp="$(date +%Y%m%dT%H%M%S)-$$"
    {
        echo "cwd: ${PWD}"
        echo "command: nextflow $*"
        echo "BATS_TEST_NAME: ${BATS_TEST_NAME:-} (file: ${BATS_TEST_FILENAME:-})"
    } > "${HANG_DIR}/${stamp}.txt"
    if [[ -f .nextflow.log ]] ; then
        cp .nextflow.log "${HANG_DIR}/${stamp}.nextflow.log"
    fi
    echo "nextflow-timeout: killed after ${LIMIT} s (thread dump above): nextflow $*" >&2
fi
exit "${status}"
