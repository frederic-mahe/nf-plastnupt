#!/usr/bin/env bash
#
# Runs every test layer in sequence and reports overall pass/fail. Each
# layer can also be run on its own (see tests/README.md); this script only
# sequences them, for a local check before a commit and for CI.
#
# Layers:
#   1. python lint       flake8 on tracked *.py (stock settings)
#   2. python unit tests pytest tests/python/
#   3. bats              tests/bin/ (bin/*.sh) and tests/config/ (config
#                        resolution, whole-run behaviour)
#   4. nf-test           tests/ (modules, subworkflows, workflow)
#   5. hermeticity       the run must not modify tests/fixtures/
#   6. stub run          whole pipeline, no tools: topology only
#   7. coverage gate     SPECIFICATIONS <-> COVERAGE <-> tests mapping
#
# A layer whose runner is not installed is reported as SKIP, not as a
# failure, so a partial toolchain still gives a useful answer. CI installs
# every runner, so nothing is skipped there.

set -uo pipefail

cd "$(dirname "$0")/.." || exit 1   # repo root

declare -i fail=0

# Content snapshot of the committed fixtures, for the hermeticity check.
# Checksums rather than mtimes, so a test that rewrites a fixture with
# identical content is (correctly) not flagged.
fixtures_manifest() {
    find tests/fixtures -type f -exec sha1sum {} + 2> /dev/null | sort
}
fixtures_before="$(fixtures_manifest)"

echo "===== 1/7  python lint (flake8) ====="
if command -v flake8 > /dev/null 2>&1 ; then
    mapfile -t py_files < <(git ls-files '*.py')
    if (( ${#py_files[@]} > 0 )) ; then
        # --jobs 1: the parallel checker needs a Unix socket, which some
        # sandboxes forbid; with a handful of files it costs nothing.
        flake8 --jobs 1 "${py_files[@]}" && echo "OK: flake8 clean" || fail=1
    else
        echo "OK: no tracked python file"
    fi
else
    echo "SKIP: flake8 not in PATH"
fi
echo

echo "===== 2/7  python unit tests (pytest) ====="
if python3 -m pytest --version > /dev/null 2>&1 ; then
    python3 -m pytest -q tests/python/ || fail=1
else
    echo "SKIP: pytest not installed"
fi
echo

echo "===== 3/7  bats (bin + config) ====="
if command -v bats > /dev/null 2>&1 ; then
    bats tests/bin/ tests/config/ || fail=1
else
    echo "SKIP: bats not in PATH"
fi
echo

echo "===== 4/7  nf-test (modules, subworkflows, workflow) ====="
if command -v nf-test > /dev/null 2>&1 ; then
    nf-test test tests/ || fail=1
else
    echo "SKIP: nf-test not in PATH"
fi
echo

# The run must not write into tests/fixtures/. Compared against a snapshot
# taken before the run rather than against git, so a fixture the author is
# editing (and has not committed yet) is not a false alarm.
echo "===== 5/7  hermeticity: tests/fixtures/ unchanged ====="
fixtures_after="$(fixtures_manifest)"
if [[ "${fixtures_before}" == "${fixtures_after}" ]] ; then
    echo "OK: tests/fixtures/ untouched"
else
    echo "FAIL: the test run modified tests/fixtures/:"
    diff <(printf '%s\n' "${fixtures_before}") \
         <(printf '%s\n' "${fixtures_after}") | sed 's/^/  /'
    echo "      A test is writing into the committed fixtures; point its"
    echo "      outputs at \${BATS_TEST_TMPDIR} or a scratch copy."
    fail=1
fi
echo

echo "===== 6/7  stub run (tool-free topology) ====="
if command -v nextflow > /dev/null 2>&1 ; then
    # Quiet when it passes (it is verbose), full output when it does not.
    # The OK line names the layers the check reported running (its
    # "===== layer ..." headings), not a fixed list.
    if stub_out="$(bash tests/check-stub-run.sh 2>&1)" ; then
        echo "OK: tests/check-stub-run.sh passed, with no tool installed:"
        sed -nE 's/^===== (.*) =====$/  \1/p' <<< "${stub_out}"
    else
        echo "${stub_out}"
        fail=1
    fi
else
    echo "SKIP: nextflow not in PATH"
fi
echo

echo "===== 7/7  coverage gate ====="
bash tests/coverage-gate.sh || fail=1
echo

if (( fail == 0 )) ; then
    echo "ALL GOOD"
    exit 0
else
    echo "FAILURES — see output above"
    exit 1
fi
