# Shared helpers for the bats suites that start the pipeline.
# Adapted from nf-mitonumt's (its commit 689fcbf): no MITOS2 stand-in.
#
#   load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
#
# Every run starts from ${BATS_TEST_TMPDIR}, with its own work directory and
# output directory there, so nothing lands in the checkout or in
# tests/fixtures/ (the hermeticity check in run_all.sh enforces that).

REPO_ROOT="$(cd "${BATS_TEST_DIRNAME}/../.." && pwd)"
FIXTURES="${REPO_ROOT}/tests/fixtures"
SHEETS="${FIXTURES}/samplesheets"

# GetOrganelle's database is required as soon as a sample takes the short
# path (SRP-04, D25): every run gets the placeholder of tests/fixtures/
# (test patch 12). A test about its absence sets DEFAULT_DB_ARGS=().
DEFAULT_DB_ARGS=(--getorganelle_db "${FIXTURES}/getorganelle_db")

# No "is there a newer Nextflow?" request on every run: it slows the suite
# down and fails outright on a machine without network access.
export NXF_DISABLE_CHECK_LATEST=true

# The smallest valid invocation: one ONT sample and an output directory.
# Tests append to it, or build their own list when they need to leave one
# of these out.
valid_args() {
    VALID_ARGS=(
        --input "${SHEETS}/ont.csv"
        --outdir "${BATS_TEST_TMPDIR}/out"
    )
}

# nextflow run main.nf <args>, from the test's scratch directory.
# Sets bats' ${status} and ${output} (stdout and stderr together).
nf_run() {
    cd "${BATS_TEST_TMPDIR}" || return 1
    run nextflow run "${REPO_ROOT}/main.nf" \
        -ansi-log false \
        -work-dir "${BATS_TEST_TMPDIR}/work" \
        "${DEFAULT_DB_ARGS[@]}" \
        "$@"
}

# A valid run plus extra arguments.
nf_valid() {
    valid_args
    nf_run "${VALID_ARGS[@]}" "$@"
}

# True when no process was launched. With -ansi-log false, Nextflow prints
# one line per task: "[xx/xxxxxx] Submitted process > NAME" up to 25.10,
# "[PROCESS xx/xxxxxx] NAME" from 26.04 on.
# ${output} is set by bats' `run`, which shellcheck cannot see.
# shellcheck disable=SC2154
no_process_ran() {
    [[ "${output}" != *"Submitted process"* ]] \
        && [[ "${output}" != *"Cached process"* ]] \
        && [[ "${output}" != *"[PROCESS "* ]]
}

# True when at least one process was launched (either log format).
some_process_ran() {
    ! no_process_ran
}

# nextflow config -flat from the repository root, for config-resolution
# tests. Extra arguments (-profile x, a -c file) are passed through.
nf_flat() {
    (cd "${REPO_ROOT}" && nextflow config -flat "$@" 2> /dev/null)
}

# nextflow config -properties: one "a.b.c=value" line per leaf, nested maps
# included, in the same format on 25.10 and 26.x (-flat prints a nested map
# whole, on one line, up to 25.10).
nf_props() {
    (cd "${REPO_ROOT}" && nextflow config -properties "$@" 2> /dev/null)
}

# The .command.sh of every task of process $1 (short name, alias included)
# in the run whose trace and work directory are under $2 (out/ and work/):
# the trace's hash column (ab/cdef12) is the start of the task directory.
task_scripts() {
    local -r process="${1}"
    local -r run="${2}"
    awk -F'\t' -v want="${process}" '
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "hash") h = i }; next }
        { name = $n; tag = ""
          if (match(name, / \(.*\)$/)) { tag = substr(name, RSTART + 2, RLENGTH - 3); name = substr(name, 1, RSTART - 1) }
          k = split(name, p, ":"); if (p[k] == want) print $h }
    ' "${run}/out/pipeline_info/execution_trace.txt" \
    | while read -r hash ; do
        printf '%s\n' "${run}"/work/"${hash}"*/.command.sh
    done
}

# The .command.sh of process $1 for the task tagged $2 (e.g. ont_s, or
# ont_s:select) in the run under $3.
task_script() {
    local -r process="${1}"
    local -r tag="${2}"
    local -r run="${3}"
    awk -F'\t' -v want="${process}" -v tag="${tag}" '
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "hash") h = i }; next }
        { name = $n; t = ""
          if (match(name, / \(.*\)$/)) { t = substr(name, RSTART + 2, RLENGTH - 3); name = substr(name, 1, RSTART - 1) }
          k = split(name, p, ":"); if (p[k] == want && t == tag) print $h }
    ' "${run}/out/pipeline_info/execution_trace.txt" \
    | while read -r hash ; do
        printf '%s\n' "${run}"/work/"${hash}"*/.command.sh
    done
}

# A stub run of a samplesheet into directory $1 (out/, work/, log, status
# under it), for setup_file: extra arguments are passed through.
shared_stub_run() {
    local -r run="${1}"
    shift
    mkdir -p "${run}"
    (cd "${run}" && nextflow run "${REPO_ROOT}/main.nf" -ansi-log false \
        -stub-run -work-dir "${run}/work" --outdir "${run}/out" \
        "${DEFAULT_DB_ARGS[@]}" "$@" \
        > "${run}/log" 2>&1
     echo "$?" > "${run}/status") || true
}
