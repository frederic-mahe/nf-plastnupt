#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# Environments (one pinned environment per module, D01):
#   ENV-01 every module that runs an external tool declares its own conda
#          file with exact pins, and a prebuilt image whose tag carries
#          the same version; a tool with no conda package (Chloë, D22)
#          has no conda file and an image pinned by digest
#   ENV-02 medaka and the annotator (Chloë, D05) share their environment
#          with no other assembler or aligner
#   ENV-03 the tool versions CI installs equal the module pins
#
# Static checks on the repository: no Nextflow, no engine.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    MODULES="${REPO_ROOT}/modules"
}

# Modules whose tool has no conda package (D05, D22): no environment
# file, an image pinned by digest instead (patch 9).
readonly -a NO_CONDA=(chloe_annotate)

no_conda() {
    local -r name="${1}"
    local n
    for n in "${NO_CONDA[@]}" ; do
        [ "${n}" = "${name}" ] && return 0
    done
    return 1
}

# Module files that define a process.
module_files() {
    grep -l '^process ' "${MODULES}"/*.nf
}

# "package=version" pins of an environment file, one per line.
pins() {
    sed -nE 's/^[[:space:]]*-[[:space:]]+([^[:space:]#]+).*/\1/p' "${1}" \
        | grep -v -e '^conda-forge$' -e '^bioconda$' -e '^defaults$'
}

# ------------------------------------------------------------------ ENV-01

@test "ENV-01a every module declares its own conda file, which exists" {
    local file name env
    for file in $(module_files) ; do
        name="$(basename "${file}" .nf)"
        if no_conda "${name}" ; then
            ! grep -q '^[[:space:]]*conda ' "${file}" || { echo "${name}: conda directive"; return 1; }
            continue
        fi
        grep -q "conda \"\${moduleDir}/envs/${name}.yml\"" "${file}" || {
            echo "${name}: no conda \"\${moduleDir}/envs/${name}.yml\""; return 1
        }
        env="${MODULES}/envs/${name}.yml"
        [ -s "${env}" ] || { echo "missing ${env}"; return 1; }
    done
}

@test "ENV-01b every dependency is pinned to an exact version" {
    local env pin
    for env in "${MODULES}"/envs/*.yml ; do
        [ -n "$(pins "${env}")" ] || { echo "${env}: no dependency"; return 1; }
        while read -r pin ; do
            [[ "${pin}" =~ ^[A-Za-z0-9_.-]+=[0-9][A-Za-z0-9_.]*$ ]] || {
                echo "${env}: '${pin}' is not name=X.Y.Z"; return 1
            }
        done < <(pins "${env}")
    done
}

@test "ENV-01c no environment file is orphaned" {
    local env name
    for env in "${MODULES}"/envs/*.yml ; do
        name="$(basename "${env}" .yml)"
        [ -f "${MODULES}/${name}.nf" ] || { echo "${env} has no module"; return 1; }
    done
}

@test "ENV-01d each module's image is pinned and carries its conda pin's version" {
    local file name image tag pin version
    for file in $(module_files) ; do
        name="$(basename "${file}" .nf)"
        image="$(sed -nE "s/^[[:space:]]*container '([^']+)'.*/\1/p" "${file}")"
        [ -n "${image}" ] || { echo "${name}: no container"; return 1; }
        tag="${image##*:}"
        [ "${tag}" != "${image}" ] && [ "${tag}" != "latest" ] || {
            echo "${name}: image '${image}' is not pinned"; return 1
        }
        if no_conda "${name}" ; then
            [[ "${image}" =~ @sha256:[0-9a-f]{64}$ ]] || { echo "${name}: '${image}' not pinned by digest"; return 1; }
            continue
        fi
        # The first pin is the module's tool; the image tag starts with
        # its version (biocontainers: <version>--<build>).
        pin="$(pins "${MODULES}/envs/${name}.yml" | head -n 1)"
        version="${pin#*=}"
        [[ "${tag}" == "${version}" || "${tag}" == "${version}--"* ]] || {
            echo "${name}: image tag ${tag} vs conda pin ${pin}"; return 1
        }
    done
}

@test "ENV-01e the env's environment name is the module's name" {
    local env name
    for env in "${MODULES}"/envs/*.yml ; do
        name="$(basename "${env}" .yml)"
        grep -qx "name: ${name}" "${env}" || { echo "${env}"; return 1; }
    done
}

# ------------------------------------------------------------------ ENV-02

@test "ENV-02a medaka shares its environment with no other tool" {
    # Assemblers and aligners that must never sit beside the clashing tools.
    local -r others='^(flye|raven-assembler|canu|hifiasm|metamdbg|myloasm|getorganelle|megahit|autocycler|minimap2|bwa|bwa-mem2|racon|polypolish|pypolca|samtools|devider)='
    # The annotator (Chloë) has no conda environment: ENV-02b checks its image.
    local -r env=medaka_consensus
    run pins "${MODULES}/envs/${env}.yml"
    [ "${#lines[@]}" -eq 1 ] || { echo "${env}: ${output}"; return 1; }
    ! grep -qE "${others}" <<< "${output}" || { echo "${env}: ${output}"; return 1; }
}

@test "ENV-02b the annotator (Chloë, D05) has an image of its own, with no other tool" {
    local -r dockerfile="${REPO_ROOT}/containers/chloe/Dockerfile"
    # Its module runs only that image.
    grep -qF 'ghcr.io/frederic-mahe/nf-plastnupt/chloe:' "${MODULES}/chloe_annotate.nf"
    # The image is Julia plus Chloë: one base, and apt brings only the
    # build helpers, removed in the same layer.
    [ "$(grep -c '^FROM ' "${dockerfile}")" -eq 1 ]
    grep -q '^FROM julia:' "${dockerfile}"
    run grep -oE 'apt-get install -y --no-install-recommends [a-z0-9 .+-]+' "${dockerfile}"
    [ "${output}" = "apt-get install -y --no-install-recommends unzip patch " ] || { echo "${output}"; return 1; }
    grep -q 'apt-get purge -y unzip patch' "${dockerfile}"
    run ! grep -qE '(conda|mamba|pip) install' "${dockerfile}"
}

# ------------------------------------------------------------------ ENV-03

@test "ENV-03 every package CI installs at a pinned version matches the module pin" {
    local module_pins
    module_pins="$(for env in "${MODULES}"/envs/*.yml ; do pins "${env}" ; done | sort -u)"
    local ci_pin package expected
    # pins in micromamba create-args / pip lines of the CI workflows
    while read -r ci_pin ; do
        package="${ci_pin%%=*}"
        expected="$(grep -E "^${package}=" <<< "${module_pins}" || true)"
        [ -z "${expected}" ] && continue   # not a module tool (e.g. badread)
        grep -qx "${ci_pin}" <<< "${expected}" || {
            echo "CI installs ${ci_pin}, modules pin ${expected}"; return 1
        }
    done < <(grep -hoE '\b[a-z0-9_.-]+=[0-9][A-Za-z0-9_.]*\b' "${REPO_ROOT}"/.github/workflows/*.yml \
             | grep -v -e '^version=' | sort -u)
}
