#!/usr/bin/env bats
#
# Startup validation of the M3 parameters (Illumina path):
#   SRP-04 --getorganelle_db: required when a sample takes the short path,
#          and must then be a directory holding SeedDatabase and
#          LabelDatabase (D25)
#   SRP-05 --getorganelle_coverage: an integer of at least 10, default 500
#
# The harness passes the placeholder database of tests/fixtures/ to every
# run (DEFAULT_DB_ARGS, tests/lib/pipeline.bash); the tests about its
# absence empty that list.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

illumina_args() {
    ILLUMINA_ARGS=(
        --input "${SHEETS}/illumina.csv"
        --outdir "${BATS_TEST_TMPDIR}/out"
    )
}

# ------------------------------------------------------------------ SRP-04

@test "SRP-04a an Illumina sample needs --getorganelle_db" {
    # shellcheck disable=SC2034  # read by nf_run (tests/lib/pipeline.bash)
    DEFAULT_DB_ARGS=()
    illumina_args
    nf_run "${ILLUMINA_ARGS[@]}"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'getorganelle_db' is required"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"ill_s"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}

@test "SRP-04b a long-read or long+short run needs no database" {
    # shellcheck disable=SC2034  # read by nf_run (tests/lib/pipeline.bash)
    DEFAULT_DB_ARGS=()
    local sheet
    for sheet in long_reads.csv pair.csv ; do
        nf_run -stub-run --input "${SHEETS}/${sheet}" --outdir "${BATS_TEST_TMPDIR}/out"
        [ "${status}" -eq 0 ] || { echo "${sheet}"; echo "${output}"; return 1; }
        rm -rf "${BATS_TEST_TMPDIR}/out"
    done
}

@test "SRP-04c the database must exist and hold the plastid and mitochondrial files (D29)" {
    # shellcheck disable=SC2034  # read by nf_run (tests/lib/pipeline.bash)
    DEFAULT_DB_ARGS=()
    illumina_args
    nf_run "${ILLUMINA_ARGS[@]}" --getorganelle_db "${BATS_TEST_TMPDIR}/nowhere"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'getorganelle_db'"*"nowhere"* ]] || { echo "${output}"; return 1; }
    no_process_ran
    mkdir -p "${BATS_TEST_TMPDIR}/half/SeedDatabase"
    nf_run "${ILLUMINA_ARGS[@]}" --getorganelle_db "${BATS_TEST_TMPDIR}/half"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"LabelDatabase"* ]] || { echo "${output}"; return 1; }
    no_process_ran
    # D29: a plastid-only database lacks the mitochondrial files
    local sub
    for sub in SeedDatabase LabelDatabase ; do
        mkdir -p "${BATS_TEST_TMPDIR}/pt_only/${sub}"
        printf '>x\nN\n' > "${BATS_TEST_TMPDIR}/pt_only/${sub}/embplant_pt.fasta"
    done
    nf_run "${ILLUMINA_ARGS[@]}" --getorganelle_db "${BATS_TEST_TMPDIR}/pt_only"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"lacks SeedDatabase/embplant_mt.fasta, LabelDatabase/embplant_mt.fasta (build it with get_organelle_config.py -a embplant_pt,embplant_mt)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "SRP-04d the database is staged and exported as GETORG_PATH" {
    illumina_args
    nf_run -stub-run "${ILLUMINA_ARGS[@]}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run task_script GETORGANELLE_ASSEMBLE ill_s "${BATS_TEST_TMPDIR}"
    local -r script="${output}"
    [ -n "${script}" ] || { echo "no GETORGANELLE_ASSEMBLE task"; return 1; }
    run cat "${script}"
    # A literal $PWD: the task expands it, not the test.
    # shellcheck disable=SC2016
    [[ "${output}" == *'GETORG_PATH="$PWD/getorganelle_db" get_organelle_from_reads.py '* ]] \
        || { echo "${output}"; return 1; }
    [ -d "$(dirname "${script}")/getorganelle_db/SeedDatabase" ]
}

@test "SRP-04e the database is recorded in params.json" {
    illumina_args
    nf_run -stub-run "${ILLUMINA_ARGS[@]}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" "${FIXTURES}/getorganelle_db" <<'EOF'
import json, sys
p = json.load(open(sys.argv[1]))["params"]
assert p["getorganelle_db"] == sys.argv[2], p
assert p["getorganelle_coverage"] == 500, p
EOF
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

# ------------------------------------------------------------------ SRP-05

@test "SRP-05a --getorganelle_coverage defaults to 500" {
    run nf_flat
    [[ "${output}" == *"params.getorganelle_coverage = 500"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"params.getorganelle_db = null"* ]] || { echo "${output}"; return 1; }
}

@test "SRP-05b --getorganelle_coverage reaches GetOrganelle" {
    illumina_args
    nf_run -stub-run "${ILLUMINA_ARGS[@]}" --getorganelle_coverage 10
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run task_script GETORGANELLE_ASSEMBLE ill_s "${BATS_TEST_TMPDIR}"
    run cat "${output}"
    [[ "${output}" == *" --reduce-reads-for-coverage 10 "* ]] || { echo "${output}"; return 1; }
}

@test "SRP-05c --getorganelle_coverage must be an integer of at least 10" {
    local value
    for value in 9 0 -5 12.5 lots ; do
        nf_valid --getorganelle_coverage "${value}"
        [ "${status}" -ne 0 ] || { echo "--getorganelle_coverage '${value}' accepted"; return 1; }
        [[ "${output}" == *"'getorganelle_coverage' must be an integer of at least 10"* ]] \
            || { echo "${value}"; echo "${output}"; return 1; }
        no_process_ran
    done
}

@test "SRP-04f a database written by a newer BLAST (version 5 files) is rejected at startup" {
    # shellcheck disable=SC2034  # read by nf_run (tests/lib/pipeline.bash)
    DEFAULT_DB_ARGS=()
    illumina_args
    cp -r "${FIXTURES}/getorganelle_db" "${BATS_TEST_TMPDIR}/v5"
    touch "${BATS_TEST_TMPDIR}/v5/LabelDatabase/embplant_pt.ndb" \
          "${BATS_TEST_TMPDIR}/v5/LabelDatabase/embplant_pt.njs"
    nf_run "${ILLUMINA_ARGS[@]}" --getorganelle_db "${BATS_TEST_TMPDIR}/v5"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'getorganelle_db' ('${BATS_TEST_TMPDIR}/v5') holds BLAST version 5 files (LabelDatabase/embplant_pt.ndb, LabelDatabase/embplant_pt.njs), which GetOrganelle's BLAST 2.5.0 cannot read: rebuild it with GetOrganelle 1.7.7.1's own get_organelle_config.py"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}
