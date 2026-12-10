#!/usr/bin/env bash
#
# Smoke test of an annotator image (D05), run by
# .github/workflows/containers.yml before the image is pushed:
#
#   containers/smoke_test.sh pga|chloe IMAGE
#
# On the demo plastome (assets/demo/NC_000932.1.fasta), without network
# and as the calling user: two runs, under a different Perl hash seed
# (PGA) or thread count (Chloë), give byte-identical output with at least
# MIN_GENES genes; PGA fails on a sequence with no gene. ENGINE (default
# docker) names the container engine.

set -euo pipefail

readonly MIN_GENES=120
readonly ENGINE="${ENGINE:-docker}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
readonly REPO

die() {
    echo "smoke_test.sh: $*" >&2
    exit 1
}

# Run a shell command in the image, in host directory $2 (mounted at the
# same path), with the environment assignments that follow.
in_image() {
    local -r image="${1}"
    local -r dir="${2}"
    local -r command="${3}"
    shift 3
    local -a env_args=()
    local assignment
    for assignment in "$@" ; do
        env_args+=(-e "${assignment}")
    done
    "${ENGINE}" run --rm --network none \
        -u "$(id -u):$(id -g)" \
        -v "${dir}:${dir}" -w "${dir}" \
        "${env_args[@]}" \
        "${image}" sh -c "${command}"
}

# PGA writes its temporary files into the reference directory: a copy.
run_pga() {
    local -r image="${1}"
    local -r dir="${2}"
    local -r seed="${3}"
    in_image "${image}" "${dir}" \
        'cp -r /opt/pga/plastomes ref && perl /opt/pga/PGA.pl -r ref -t target -o out' \
        "SOURCE_DATE_EPOCH=0" "PERL_HASH_SEED=${seed}"
}

run_chloe() {
    local -r image="${1}"
    local -r dir="${2}"
    local -r threads="${3}"
    in_image "${image}" "${dir}" \
        'chloe annotate --no-transform -o out target/thaliana.fasta' \
        "SOURCE_DATE_EPOCH=0" "JULIA_NUM_THREADS=${threads}"
}

# Number of genes in the output of run directory $2.
genes() {
    local -r tool="${1}"
    local -r dir="${2}"
    case "${tool}" in
        pga)   grep -c '^     gene  ' "${dir}/out/thaliana.gb" ;;
        chloe) awk -F'\t' '$3 == "gene"' "${dir}/out/thaliana.chloe.gff" | wc -l ;;
    esac
}

main() {
    [ "$#" -eq 2 ] || die "usage: smoke_test.sh pga|chloe IMAGE"
    local -r tool="${1}"
    local -r image="${2}"
    case "${tool}" in
        pga|chloe) ;;
        *) die "unknown tool '${tool}' (pga, chloe)" ;;
    esac

    local work
    work="$(mktemp -d)"
    readonly work
    # shellcheck disable=SC2064  # expand now: work is read-only
    trap "rm -rf '${work}'" EXIT

    local run
    for run in 1 2 ; do
        mkdir -p "${work}/${run}/target"
        cp "${REPO}/assets/demo/NC_000932.1.fasta" "${work}/${run}/target/thaliana.fasta"
        chmod -R a+rwX "${work}/${run}"
        # seed / threads: 1 then 2
        "run_${tool}" "${image}" "${work}/${run}" "${run}" \
            || die "${tool}: run ${run} failed"
    done

    # PGA's screen.log is makeblastdb's log (time, paths): not a result.
    local -a results
    case "${tool}" in
        pga)   results=(thaliana.gb warning.log) ;;
        chloe) results=(thaliana.chloe.gff) ;;
    esac
    local result
    for result in "${results[@]}" ; do
        cmp "${work}/1/out/${result}" "${work}/2/out/${result}" \
            || die "${tool}: the two runs differ (${result})"
    done
    local n
    n="$(genes "${tool}" "${work}/1")"
    [ "${n}" -ge "${MIN_GENES}" ] \
        || die "${tool}: ${n} genes, fewer than ${MIN_GENES}"
    echo "smoke_test.sh: ${tool}: identical runs, ${n} genes"

    if [ "${tool}" = pga ] ; then
        mkdir -p "${work}/none/target"
        printf '>none\n%s\n' "$(printf 'N%.0s' $(seq 2000))" \
            > "${work}/none/target/none.fasta"
        chmod -R a+rwX "${work}/none"
        if run_pga "${image}" "${work}/none" 1 ; then
            die "pga: a sequence with no gene did not fail"
        fi
        echo "smoke_test.sh: pga: a sequence with no gene fails"
    fi
}

main "$@"
