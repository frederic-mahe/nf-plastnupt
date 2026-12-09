#!/usr/bin/env bats
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf).
#
# PRM-02: known_params() (modules/local/functions.nf), which PRM-01 checks
# the command line against, lists exactly the parameters the configuration
# declares — in both directions.
#
# A name declared but not listed is rejected the moment anyone uses it; a
# name listed but no longer declared keeps a typo matching it acceptable.
#
# The declared side comes from Nextflow itself (`nextflow config -flat`,
# under every profile that injects parameters), not from parsing the config
# text, so whatever syntax the config uses, the comparison sees what a run
# sees.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# Top-level parameter names known to functions.nf.
known() {
    python3 - "${REPO_ROOT}/modules/local/functions.nf" <<'PYTHON'
import re
import sys
body = open(sys.argv[1], encoding="utf-8").read()
match = re.search(r"def\s+known_params\(\)\s*\{(.*?)\n\}", body, re.S)
names = re.findall(r"'([A-Za-z_0-9]+)'", match.group(1)) if match else []
print("\n".join(sorted(set(names))))
PYTHON
}

# Top-level parameter names declared under the base config and the slurm
# profile (which injects the slurm_* parameters). The demo profile joins
# the list when it exists (D03).
declared() {
    local profile
    for profile in standard slurm ; do
        nf_flat -profile "${profile}"
    done | sed -nE 's/^params\.([A-Za-z_0-9]+)[ .].*/\1/p' | LC_ALL=C sort -u
}

# comm needs both inputs in the same collation: C, as python's sorted().
@test "PRM-02a every declared parameter is in known_params()" {
    LC_ALL=C run comm -23 <(declared) <(known)
    [ "${status}" -eq 0 ]
    [ -z "${output}" ] || { echo "declared but not known: ${output}"; return 1; }
}

@test "PRM-02b every name in known_params() is declared" {
    LC_ALL=C run comm -13 <(declared) <(known)
    [ "${status}" -eq 0 ]
    [ -z "${output}" ] || { echo "known but not declared: ${output}"; return 1; }
}

@test "PRM-02c neither list is trivially empty" {
    [ "$(known | wc -l)" -gt 10 ]
    [ "$(declared | wc -l)" -gt 10 ]
}
