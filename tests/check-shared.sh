#!/usr/bin/env bash
#
# check-shared.sh
#
# Compares the files copied from nf-mitonumt (shared/manifest.tsv) with
# their source, in a local nf-mitonumt clone:
#
#   - a `copy` file must equal its source at the recorded commit;
#     otherwise it was edited here (MODIFIED HERE)
#   - for every file, `copy` or `adapted`, the source at the recorded
#     commit is compared with the source at the reference branch; a
#     difference means it changed upstream since the copy (UPSTREAM
#     CHANGED): sync the copy and update its commit, or turn the row into
#     a deliberate fork
#
# Settings (environment):
#   NFP_SHARED_SOURCE   nf-mitonumt clone (default: ../nf-mitonumt beside
#                       this repository)
#   NFP_SHARED_REF      reference branch or commit there (default: dev)
#
# Without the clone the check is skipped (exit 0): CI has no nf-mitonumt
# checkout, so this is a local check, run before merging a change that
# touches a shared file.
#
# Exit status: 0 when every row is in step (or skipped), 1 otherwise.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
readonly REPO_ROOT
readonly MANIFEST="${REPO_ROOT}/shared/manifest.tsv"
SOURCE="${NFP_SHARED_SOURCE:-$(dirname "${REPO_ROOT}")/nf-mitonumt}"
readonly SOURCE
readonly REF="${NFP_SHARED_REF:-dev}"

if [[ ! -r "${MANIFEST}" ]] ; then
    echo "check-shared: cannot read ${MANIFEST}" 1>&2
    exit 1
fi

if ! git -C "${SOURCE}" rev-parse --git-dir > /dev/null 2>&1 ; then
    echo "check-shared: SKIP: no nf-mitonumt clone at ${SOURCE}" \
         "(set NFP_SHARED_SOURCE)"
    exit 0
fi

if ! git -C "${SOURCE}" rev-parse --verify --quiet "${REF}^{commit}" \
        > /dev/null ; then
    echo "check-shared: unknown reference '${REF}' in ${SOURCE}" 1>&2
    exit 1
fi

# Content of a file at a commit of the source clone; fails when the file
# or the commit does not exist there.
source_blob() {
    git -C "${SOURCE}" show "${1}:${2}"
}

status=0

while IFS=$'\t' read -r path source_path commit mode ; do
    [[ "${path}" == "path" ]] && continue    # header
    [[ -z "${path}" ]] && continue

    if [[ "${mode}" != "copy" && "${mode}" != "adapted" ]] ; then
        echo "BAD MODE        ${path}: '${mode}' (copy or adapted)"
        status=1
        continue
    fi

    if [[ ! -f "${REPO_ROOT}/${path}" ]] ; then
        echo "MISSING HERE    ${path}"
        status=1
        continue
    fi

    if ! base="$(source_blob "${commit}" "${source_path}")" ; then
        echo "NO SOURCE       ${path}: ${source_path} at ${commit:0:7}"
        status=1
        continue
    fi

    if [[ "${mode}" == "copy" ]] \
           && ! diff -q <(printf '%s\n' "${base}") \
                        <(printf '%s\n' "$(cat "${REPO_ROOT}/${path}")") \
                        > /dev/null ; then
        echo "MODIFIED HERE   ${path} (copy of ${source_path}" \
             "at ${commit:0:7})"
        status=1
    fi

    if ! head="$(source_blob "${REF}" "${source_path}")" ; then
        echo "GONE UPSTREAM   ${path}: ${source_path} not in ${REF}"
        status=1
    elif [[ "${head}" != "${base}" ]] ; then
        echo "UPSTREAM CHANGED ${path}: ${source_path}" \
             "${commit:0:7}..${REF}"
        status=1
    fi
done < "${MANIFEST}"

if (( status == 0 )) ; then
    echo "check-shared: OK (every shared file in step with ${REF})"
fi

exit "${status}"
