#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# Profiles, config resolution only (no scheduler, no engine, no image):
#   CLU-01 each engine profile enables exactly one engine
#   CLU-02 the vendored cluster profiles resolve, and keep the engine
#          profile's settings when combined (-profile <site>,apptainer)
#
# CI runs this file on the latest stable (26.10, the oldest supported line,
# D30). A block-form engine scope in a site file silently drops the engine
# profile's `enabled = true` on 25.10 (seen in nf-pore2taxa), which is no
# longer supported; the check stays.

bats_require_minimum_version 1.5.0

readonly ENGINES="docker podman apptainer singularity conda"
readonly SITES="abims genotoul ifb_core meso saga"

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# The engines a resolved profile enables, sorted, space-separated.
enabled_engines() {
    nf_flat -profile "${1}" \
        | sed -nE 's/^(docker|podman|apptainer|singularity|conda)\.enabled = true$/\1/p' \
        | LC_ALL=C sort | tr '\n' ' '
}

# ------------------------------------------------------------------ CLU-01

@test "CLU-01a each engine profile enables exactly that engine" {
    local engine
    for engine in ${ENGINES} ; do
        [ "$(enabled_engines "${engine}")" = "${engine} " ] || {
            echo "-profile ${engine}: enabled = '$(enabled_engines "${engine}")'"
            return 1
        }
    done
}

@test "CLU-01b without an engine profile no engine is enabled" {
    [ -z "$(enabled_engines standard)" ]
}

@test "CLU-01c the last engine profile wins when two are given" {
    # -profile docker,apptainer: the later one switches the earlier off,
    # so a run never has two engines at once.
    [ "$(enabled_engines docker,apptainer)" = "apptainer " ]
    [ "$(enabled_engines apptainer,conda)" = "conda " ]
}

@test "CLU-01d the container engines use the modules' prebuilt images (no Wave)" {
    local engine
    for engine in docker podman apptainer singularity ; do
        ! nf_flat -profile "${engine}" | grep -q '^wave\.enabled = true' || {
            echo "${engine} enables Wave"; return 1
        }
    done
}

# ------------------------------------------------------------------ CLU-02

@test "CLU-02a every site profile resolves and implies slurm" {
    local site
    for site in ${SITES} slurm ; do
        run nf_flat -profile "${site}"
        [ -n "${output}" ] || { echo "-profile ${site} did not resolve"; return 1; }
        [[ "${output}" == *"process.executor = 'slurm'"* ]] || {
            echo "-profile ${site}: not slurm"; return 1
        }
    done
}

@test "CLU-02b a site combined with an engine keeps the engine enabled" {
    local site engine
    for site in ${SITES} ; do
        for engine in apptainer singularity docker conda ; do
            [ "$(enabled_engines "${site},${engine}")" = "${engine} " ] || {
                echo "-profile ${site},${engine}: '$(enabled_engines "${site},${engine}")'"
                return 1
            }
        done
    done
}

@test "CLU-02c a site's own engine options survive the combination" {
    run nf_flat -profile abims,apptainer
    [[ "${output}" == *"apptainer.runOptions = '-B /shared'"* ]]
    [[ "${output}" == *"apptainer.autoMounts = true"* ]]
}

@test "CLU-02d each site replaces the host-derived resource ceiling" {
    local site cpus
    for site in ${SITES} ; do
        cpus="$(nf_flat -profile "${site}" | sed -nE 's/^params\.max_cpus = ([0-9]+)$/\1/p')"
        [ -n "${cpus}" ] && [ "${cpus}" -ge 64 ] || {
            echo "${site}: max_cpus '${cpus}'"; return 1
        }
    done
}

@test "CLU-02e a site that requires an account refuses to start without one" {
    nf_valid -stub-run -profile abims
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'slurm_account' is required on this cluster"* ]]
    no_process_ran
}

@test "CLU-02f site files use dotted engine settings, never a block scope" {
    run grep -nE '^(apptainer|singularity|docker|podman)[[:space:]]*\{' \
        "${REPO_ROOT}"/conf/clusters/*.config "${REPO_ROOT}/conf/slurm.config"
    [ "${status}" -ne 0 ]
}
