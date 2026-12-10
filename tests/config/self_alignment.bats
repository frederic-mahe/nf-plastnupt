#!/usr/bin/env bats
#
# LAY-03: the self-alignments that find the IR keep every chain (-P).
# Without it, minimap2 reports a secondary hit only when it scores at
# least 0.8 of the primary: on a plastome mapped to itself the primary is
# the full-length self hit, and the 26 kb inverted pair is dropped (found
# by the first real demo run, where every plastome came out IR-less).

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/ont"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${SHEETS}/ont.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

@test "LAY-03b the candidates' self-alignment keeps every chain" {
    local script
    script="$(task_scripts MINIMAP2_SELF "${SHARED}" | head -n 1)"
    [ -f "${script}" ] || { echo "no MINIMAP2_SELF task"; return 1; }
    grep -q "minimap2 -c --cs -x asm5 -P " "${script}" || { cat "${script}"; return 1; }
}

@test "LAY-03c the polished plastome's self-alignment keeps every chain (POL-03)" {
    local script
    script="$(task_script MINIMAP2_SELF_POLISHED ont_s "${SHARED}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_SELF_POLISHED task"; return 1; }
    grep -q "minimap2 -c --cs -x asm5 -P " "${script}" || { cat "${script}"; return 1; }
}
