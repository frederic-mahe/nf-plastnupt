#!/usr/bin/env bats
#
# The demo, run for real (needs an engine):
#   DEM-01 from a fresh clone, `bash assets/demo/make_demo.sh` then
#          `-profile demo,<engine>` (no other flag) runs and publishes into
#          demo_results/
#   DEM-04 the demo completes in under 10 minutes on 4 CPUs / 8 GB RAM
#   DEM-05 the NUPT-like reads are kept out of polishing and listed in the
#          NUPT report (structural check on the read tables)
#   DEM-06 the layout matches NC_000932.1 within 1 %, both isomers have
#          spanning reads, and each simulated insertion has a candidate
#          within 100 bp of its two breakpoints (D20)
#
# Skipped unless the developer sets NFP_DEMO_ENGINE (apptainer, docker,
# singularity or conda) and has the badread make_demo.sh pins (the reads
# are built in the clone, D20 amended), and optionally NFP_DEMO_CONFIG, one extra `-c`
# file (only for a machine that cannot build the environments itself,
# e.g. prebuilt conda environments; DEM-01 proper is without it).
#
# The clone is of the committed HEAD: uncommitted changes are not tested.
# DEM-04 times the second run, so the downloads are done by then.
# Adapted from nf-mitonumt's tests (its commit 7135892).

bats_require_minimum_version 1.5.0

readonly LIMIT_SECONDS=600

# One demo run in directory $1, extra arguments passed through; leaves
# status, seconds and log there.
demo_run() {
    local -r dir="${1}"
    shift
    local -a extra=()
    if [ -n "${NFP_DEMO_CONFIG:-}" ] ; then
        extra=(-c "${NFP_DEMO_CONFIG}")
    fi
    mkdir -p "${dir}"
    local start
    start="$(date +%s)"
    (cd "${dir}" && nextflow run "${CLONE}/main.nf" -ansi-log false \
        -profile "demo,${NFP_DEMO_ENGINE}" "${extra[@]}" "$@" \
        > log 2>&1
     echo "$?" > status) || true
    echo "$(( $(date +%s) - start ))" > "${dir}/seconds"
}

setup_file() {
    [ -n "${NFP_DEMO_ENGINE:-}" ] || return 0
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    # One image / environment cache for both runs (unless the developer
    # has one): run2, the timed one, then downloads nothing.
    local -r cache="${BATS_FILE_TMPDIR}/cache"
    export NXF_APPTAINER_CACHEDIR="${NXF_APPTAINER_CACHEDIR:-${cache}/apptainer}"
    export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-${cache}/singularity}"
    export NXF_CONDA_CACHEDIR="${NXF_CONDA_CACHEDIR:-${cache}/conda}"
    export CLONE="${BATS_FILE_TMPDIR}/clone"
    git clone --quiet "${REPO_ROOT}" "${CLONE}" 2> /dev/null
    bash "${CLONE}/assets/demo/make_demo.sh" > "${BATS_FILE_TMPDIR}/build.log" 2>&1 || return 0
    demo_run "${BATS_FILE_TMPDIR}/run1"
    demo_run "${BATS_FILE_TMPDIR}/run2" --max_cpus 4 --max_memory 8.GB
}

setup() {
    [ -n "${NFP_DEMO_ENGINE:-}" ] || skip "set NFP_DEMO_ENGINE to run the real demo"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    RUN1="${BATS_FILE_TMPDIR}/run1"
    RUN2="${BATS_FILE_TMPDIR}/run2"
    OUT="${RUN1}/demo_results/thaliana_demo"
    [ -s "${BATS_FILE_TMPDIR}/clone/assets/demo/ont_reads.fastq.gz" ] \
        || { cat "${BATS_FILE_TMPDIR}/build.log"; return 1; }
    [ "$(cat "${RUN1}/status")" = "0" ] || { tail -n 40 "${RUN1}/log"; return 1; }
}

# "read origin" for every demo read, origin being badread's contig name
# (isomer_A, isomer_B, nuclear, junk_seq, random_seq).
origins() {
    gzip -dc "${BATS_FILE_TMPDIR}/clone/assets/demo/ont_reads.fastq.gz" \
        | awk 'NR % 4 == 1 { split($2, f, ","); print substr($1, 2), f[1] }'
}

# Read IDs of table $1 (first column, header skipped) whose column $2
# equals $3 (all rows when $2 is empty).
ids_of() {
    awk -F'\t' -v col="${2}" -v want="${3}" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == col) c = i; next }
        col == "" || $c == want { print $1 }' "${1}" | LC_ALL=C sort -u
}

# ------------------------------------------------------------------ DEM-01

@test "DEM-01a the demo runs from a fresh clone and publishes into demo_results/" {
    local f
    for f in thaliana_demo/thaliana_demo.plastome.fa \
             thaliana_demo/layout/thaliana_demo.layout.tsv \
             thaliana_demo/nupt/thaliana_demo.nupt_candidates.tsv \
             thaliana_demo/isomers/thaliana_demo.isomers.tsv \
             pipeline_info/software_versions.yml ; do
        [ -s "${RUN1}/demo_results/${f}" ] || { echo "missing: ${f}"; return 1; }
    done
}

# ------------------------------------------------------------------ DEM-04

@test "DEM-04 the demo completes in under 10 minutes on 4 CPUs / 8 GB" {
    [ "$(cat "${RUN2}/status")" = "0" ] || { tail -n 40 "${RUN2}/log"; return 1; }
    local seconds
    seconds="$(cat "${RUN2}/seconds")"
    (( seconds < LIMIT_SECONDS )) || { echo "${seconds} s"; return 1; }
}

# ------------------------------------------------------------------ DEM-05

@test "DEM-05a no read from the nuclear-like background is a polishing read" {
    local nuclear
    nuclear="$(origins | awk '$2 == "nuclear" { print $1 }' | LC_ALL=C sort -u)"
    local polishing
    polishing="$(ids_of "${OUT}/polish/thaliana_demo.draft_read_classes.tsv" class plastid)"
    [ -n "${polishing}" ]
    [ -z "$(LC_ALL=C comm -12 <(echo "${nuclear}") <(echo "${polishing}"))" ]
}

@test "DEM-05b the NUPT-like reads are in the NUPT report, background reads among them" {
    local nupt
    nupt="$(ids_of "${OUT}/reads/thaliana_demo.read_classes.tsv" class NUPT_like)"
    local junctions
    junctions="$(ids_of "${OUT}/nupt/thaliana_demo.nupt_junctions.tsv" '' '')"
    [ -n "${nupt}" ]
    [ "${nupt}" = "${junctions}" ] || { echo "NUPT_like reads and junction reads differ"; return 1; }
    local from_nuclear
    from_nuclear="$(origins | awk '$2 == "nuclear" { print $1 }' | LC_ALL=C sort -u \
        | LC_ALL=C comm -12 - <(echo "${junctions}") | wc -l)"
    (( from_nuclear >= 3 )) || { echo "junction reads from the background: ${from_nuclear}"; return 1; }
}

# ------------------------------------------------------------------ DEM-06

@test "DEM-06a the layout's LSC, IR and SSC are within 1 % of NC_000932.1's" {
    run awk -F'\t' 'NR == 2 {
        ok = ($3 >= 84170 * 0.99 && $3 <= 84170 * 1.01) \
          && ($4 >= 26264 * 0.99 && $4 <= 26264 * 1.01) \
          && ($5 >= 17780 * 0.99 && $5 <= 17780 * 1.01)
        print $3, $4, $5; exit !ok }' "${OUT}/layout/thaliana_demo.layout.tsv"
    [ "${status}" -eq 0 ] || { echo "LSC IR SSC: ${output}"; return 1; }
}

@test "DEM-06b both isomers have spanning reads" {
    run awk -F'\t' 'NR > 1 { n++; if ($2 + $3 == 0) bad = bad " " $1 }
        END { if (n != 2 || bad != "") { print "no spanning read:" bad; exit 1 } }' \
        "${OUT}/isomers/thaliana_demo.isomers.tsv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "DEM-06c each insertion has a candidate within 100 bp of both breakpoints" {
    # nupts.tsv: 0-based, half-open; breakpoints: 1-based, the first and
    # the last plastid base of the insertion.
    run awk -F'\t' -v candidates="${OUT}/nupt/thaliana_demo.nupt_candidates.tsv" '
        BEGIN { while ((getline line < candidates) > 0) { split(line, f, "\t")
                if (f[1] != "id") bp[++n] = f[2] } }
        function near(x,   i, d) { for (i = 1; i <= n; i++) { d = bp[i] - x; if (d < 0) d = -d; if (d <= 100) return 1 }
                                   return 0 }
        NR > 1 { if (!near($4 + 1) || !near($5)) { print "no candidate near " $1; bad = 1 } }
        END { exit bad }' "${REPO_ROOT}/assets/demo/nupts.tsv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

# ------------------------------------------------------------------ RPR-05

@test "RPR-05a two demo runs give byte-identical plastome and annotation files" {
    # run2 has other resources (4 CPUs / 8 GB) and the same seed. Under
    # the conda profile Chloë and the GenBank file are skipped (D22): the
    # files compared are those the first run published, and the second
    # run must publish the same ones.
    [ "$(cat "${RUN2}/status")" = "0" ] || { tail -n 40 "${RUN2}/log"; return 1; }
    local -r sample=thaliana_demo
    local -r out2="${RUN2}/demo_results/${sample}"
    [ -s "${OUT}/${sample}.plastome.fa" ]
    [ -s "${OUT}/annotation/trnascan/${sample}.trnascan.txt" ]
    if [ "${NFP_DEMO_ENGINE}" != conda ] ; then
        [ -s "${OUT}/annotation/chloe/${sample}.chloe.gff" ]
        [ -s "${OUT}/${sample}.plastome.gbk" ]
    fi
    local -a files
    mapfile -t files < <(cd "${OUT}" && find . -maxdepth 1 -name "${sample}.plastome.*" -type f
                                        find annotation -type f | LC_ALL=C sort)
    local file
    for file in "${files[@]}" ; do
        cmp "${OUT}/${file}" "${out2}/${file}" || { echo "${file} differs"; return 1; }
    done
    diff <(cd "${OUT}" && find annotation -type f | LC_ALL=C sort) \
         <(cd "${out2}" && find annotation -type f | LC_ALL=C sort)
}

# ------------------------------------------------------------------ SRP-14

@test "SRP-14e the Illumina sample's layout is within 1 % of NC_000932.1's" {
    local -r ill="${RUN1}/demo_results/thaliana_demo_illumina"
    [ -s "${ill}/thaliana_demo_illumina.plastome.fa" ]
    run awk -F'\t' 'NR == 2 {
        ok = ($3 > 84170 * 0.99 && $3 < 84170 * 1.01) && ($4 > 26264 * 0.99 && $4 < 26264 * 1.01) \
             && ($5 > 17780 * 0.99 && $5 < 17780 * 1.01)
        print $3, $4, $5; exit !ok }' "${ill}/layout/thaliana_demo_illumina.layout.tsv"
    [ "${status}" -eq 0 ] || { echo "LSC IR SSC: ${output}"; return 1; }
    run awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                    $1 == "thaliana_demo_illumina" { print $c["status"], $c["mean_depth"] }' \
        "${RUN1}/demo_results/pipeline_info/summary.tsv"
    [[ "${output}" == "ok "[0-9]* ]] || { echo "${output}"; return 1; }
}
