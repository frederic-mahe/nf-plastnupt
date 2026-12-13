#!/usr/bin/env bats
#
# RPR-06 tools still non-deterministic at a fixed seed and thread count
#        are listed in OBS (SPECIFICATIONS.md) with the evidence, and the
#        README says how their thread count is pinned. OBS-01 records the
#        check of the long-read path (the demo, 2026-12-10): none found;
#        OBS-02 records the check of the short-read path (2026-12-11,
#        SRP-15).

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    SPEC="${REPO_ROOT}/SPECIFICATIONS.md"
    README="${REPO_ROOT}/README.md"
}

@test "RPR-06a OBS records the determinism check of the long-read path" {
    grep -qE '^\| OBS-01 \| .*non-deterministic.*' "${SPEC}"
}

@test "RPR-06b each tool OBS finds non-deterministic is in the README with its thread pin" {
    # An OBS row reporting one says "**TOOL** ... is non-deterministic".
    local tool
    while IFS= read -r tool ; do
        grep -qiE "${tool}.*thread" "${README}" || { echo "${tool}: no thread pin in the README"; return 1; }
    done < <(sed -nE 's/^\| OBS-[0-9]+ \| \*\*([A-Za-z0-9_-]+)\*\* .*is non-deterministic.*/\1/p' "${SPEC}")
}

@test "SRP-15a OBS records the determinism check of the short-read path" {
    grep -qE '^\| OBS-02 \| .*short-read path.*SRP-15' "${SPEC}"
}
