#!/usr/bin/env bats
#
# The M3 Illumina path under -stub-run, where each stub records the
# command line its script would run (task .command.sh):
#   SRP-01 the short path's steps, and none of the long path's own
#   SRP-02 read statistics, no filtering
#   SRP-03 the GetOrganelle command
#   SRP-06 the candidate goes on; GetOrganelle's files in assembly/
#   SRP-07 no candidate: partial result, the sample fails
#   SRP-08 polishing with GetOrganelle's recruited reads
#   SRP-09 IR step and orientation
#   SRP-10 every read classified against the final plastome
#   SRP-13 the sample's directories
#
# Process names fixed here: GETORGANELLE_ASSEMBLE, MINIMAP2_SELF,
# FIND_INVERTED_REPEAT, MINIMAP2_CANDIDATES, SELECT_PLASTOME, BWAMEM2_ALIGN,
# POLYPOLISH_POLISH, PYPOLCA_POLISH, SYNC_IR, ORIENT_PLASTOME,
# MINIMAP2_CLASSIFY_FINAL, CLASSIFY_FINAL, PLASTOME_DEPTH.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/ill"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${SHEETS}/illumina.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

shared_ok() {
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

# The script of process $1 for tag $2 in run directory $3 (default: the
# shared run); fails unless exactly one task matches.
script_of() {
    local -r run="${3:-${SHARED}}"
    local -a files
    mapfile -t files < <(task_script "${1}" "${2}" "${run}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1} (${2}): ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

# The process names (last component) the run in directory $1 launched.
launched_in() {
    awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") n = i; next }
        { name = $n; sub(/ \(.*\)$/, "", name); k = split(name, p, ":"); print p[k] }
    ' "${1}/out/pipeline_info/execution_trace.txt" | LC_ALL=C sort -u
}

# ------------------------------------------------------------------ SRP-01

@test "SRP-01a an Illumina sample runs the short path's steps" {
    shared_ok
    run launched_in "${SHARED}"
    local step
    for step in NANOQ_STATS GETORGANELLE_ASSEMBLE MINIMAP2_SELF FIND_INVERTED_REPEAT \
                MINIMAP2_CANDIDATES SELECT_PLASTOME BWAMEM2_ALIGN POLYPOLISH_POLISH \
                PYPOLCA_POLISH SYNC_IR DIAMOND_MARKERS ORIENT_PLASTOME FINALIZE_PLASTOME \
                DOUBLE_FINAL MAKE_ISOMERS MINIMAP2_CLASSIFY_FINAL CLASSIFY_FINAL \
                PLASTOME_DEPTH SAMPLE_SUMMARY ; do
        grep -qx "${step}" <<< "${output}" || { echo "${step} did not run"; echo "${output}"; return 1; }
    done
}

@test "SRP-01b and none of the long path's own steps" {
    shared_ok
    run launched_in "${SHARED}"
    local step
    for step in MINIMAP2_BAIT FILTER_BAIT_HITS RASUSA_ASSEMBLY FLYE_ASSEMBLE \
                PLASTOME_LAYOUT CLASSIFY_DRAFT RASUSA_POLISH EXTRACT_FLANKS \
                NUPT_JUNCTIONS SEQKIT_ISOMER_READS COUNT_ISOMERS ; do
        ! grep -qx "${step}" <<< "${output}" || { echo "${step} ran"; return 1; }
    done
}

# ------------------------------------------------------------------ SRP-02

@test "SRP-02a each read file's statistics, no filtering" {
    shared_ok
    [ -s "${SHARED}/out/ill_s/qc/ill_s.raw_1.nanoq.txt" ]
    [ -s "${SHARED}/out/ill_s/qc/ill_s.raw_2.nanoq.txt" ]
    run launched_in "${SHARED}"
    run ! grep -qxE 'CHOPPER_FILTER|SEQKIT_LENGTH_FILTER' <<< "${output}"
}

# ------------------------------------------------------------------ SRP-03

@test "SRP-03a GetOrganelle runs with the plastome settings, paired reads" {
    shared_ok
    run script_of GETORGANELLE_ASSEMBLE ill_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" =~ get_organelle_from_reads\.py\ -1\ ill_R1\.fastq\ -2\ ill_R2\.fastq\ -o\ getorganelle_out\ -F\ embplant_pt\ -R\ 15\ -k\ 21,45,65,85,105\ -t\ [0-9]+\ --reduce-reads-for-coverage\ 500\ --random-seed\ 1 ]] \
        || { echo "${output}"; return 1; }
}

@test "SRP-03b single-end reads are given with -u" {
    printf 'sample,biosample,platform,reads_1,reads_2\nse_s,BS_SE,illumina,%s,\n' \
        "${FIXTURES}/reads/ill_R1.fastq" > "${BATS_TEST_TMPDIR}/se.csv"
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${BATS_TEST_TMPDIR}/se.csv"
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -eq 0 ] || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    run script_of GETORGANELLE_ASSEMBLE se_s "${BATS_TEST_TMPDIR}"
    [[ "${output}" == *"get_organelle_from_reads.py -u ill_R1.fastq -o getorganelle_out "* ]] \
        || { echo "${output}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/se_s/qc/se_s.raw_1.nanoq.txt" ]
    [ ! -e "${BATS_TEST_TMPDIR}/out/se_s/qc/se_s.raw_2.nanoq.txt" ]
}

# ------------------------------------------------------------------ SRP-06

@test "SRP-06d the candidate is laid out and GetOrganelle's files are published" {
    shared_ok
    run script_of GETORGANELLE_ASSEMBLE ill_s
    [[ "${output}" == *"getorganelle_candidate.py --dir getorganelle_out --min-length 100000 --max-length 250000 "* ]] \
        || { echo "${output}"; return 1; }
    run script_of MINIMAP2_SELF ill_s:getorganelle:graph1.1
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local file
    for file in getorganelle.gfa getorganelle.fasta getorganelle.log.txt ; do
        [ -s "${SHARED}/out/ill_s/assembly/ill_s.${file}" ] || { echo "no assembly/ill_s.${file}"; return 1; }
    done
}

# ------------------------------------------------------------------ SRP-07

@test "SRP-07e no candidate: partial result, the sample fails" {
    # The stub's candidate is replaced by a partial result, as
    # getorganelle_candidate.py writes it when no path qualifies.
    printf '%s\n' "process { withName: 'GETORGANELLE_ASSEMBLE' { afterScript = 'rm -f ill_s.getorganelle.candidate.fasta && printf \">getorganelle:scaffolds.graph1.1:s1\\\\nACGT\\\\n\" > ill_s.partial.fasta' } }" \
        > "${BATS_TEST_TMPDIR}/inject.config"
    shared_stub_run "${BATS_TEST_TMPDIR}" --input "${SHEETS}/illumina.csv" \
        -c "${BATS_TEST_TMPDIR}/inject.config"
    [ "$(cat "${BATS_TEST_TMPDIR}/status")" -ne 0 ] || { echo "the run did not fail"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ill_s/partial/ill_s.partial.fasta" ] || { cat "${BATS_TEST_TMPDIR}/log"; return 1; }
    [ ! -e "${BATS_TEST_TMPDIR}/out/ill_s/ill_s.plastome.fa" ]
    grep -q "ill_s" "${BATS_TEST_TMPDIR}/log"
    run launched_in "${BATS_TEST_TMPDIR}"
    run ! grep -qx MINIMAP2_SELF <<< "${output}"
}

# ------------------------------------------------------------------ SRP-08

@test "SRP-08a GetOrganelle's recruited reads polish the candidate" {
    shared_ok
    run script_of BWAMEM2_ALIGN ill_s
    [[ "${output}" == *"ill_s.getorganelle_reads_1.fastq.gz"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"ill_s.getorganelle_reads_2.fastq.gz"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" != *"ill_R1.fastq"* ]] || { echo "${output}"; return 1; }
    run script_of POLYPOLISH_POLISH ill_s
    [[ "${output}" == *"polypolish filter "* ]] || { echo "${output}"; return 1; }
    run script_of PYPOLCA_POLISH ill_s
    [ "${status}" -eq 0 ]
}

# ------------------------------------------------------------------ SRP-09

@test "SRP-09a the IR step and orientation run, the plastome is published" {
    shared_ok
    run script_of SYNC_IR ill_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run script_of ORIENT_PLASTOME ill_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ -s "${SHARED}/out/ill_s/ill_s.plastome.fa" ]
    [ -s "${SHARED}/out/ill_s/layout/ill_s.layout.tsv" ]
    [ -s "${SHARED}/out/ill_s/polish/ill_s.ir_sync.tsv" ]
}

# ------------------------------------------------------------------ SRP-10

@test "SRP-10a every read is mapped with -x sr to the final plastome's isomers" {
    shared_ok
    run script_of MINIMAP2_CLASSIFY_FINAL ill_s:classify_final
    [[ "${output}" == *"minimap2 -x sr -c --secondary=no "*" ill_s.isomers.fasta ill_R1.fastq ill_R2.fastq | LC_ALL=C sort "* ]] \
        || { echo "${output}"; return 1; }
}

@test "SRP-10b the reads of both files are counted, the classes published" {
    shared_ok
    # Both statistics tables are staged; the script sums their read counts.
    local -a files
    mapfile -t files < <(task_script CLASSIFY_FINAL ill_s:final "${SHARED}")
    [ "${#files[@]}" -eq 1 ] || { echo "CLASSIFY_FINAL: ${#files[@]} task(s)"; return 1; }
    local -r dir="$(dirname "${files[0]}")"
    [ -e "${dir}/ill_s.raw_1.nanoq.txt" ] && [ -e "${dir}/ill_s.raw_2.nanoq.txt" ] || { ls "${dir}"; return 1; }
    # shellcheck disable=SC2016  # the module's own text, \$1 included
    grep -qF '| awk '"'"'{ n += \$1 } END { print n + 0 }'"'"')' "${REPO_ROOT}/modules/classify_reads.nf"
    [ -f "${SHARED}/out/ill_s/reads/ill_s.read_classes.tsv" ]
    [ -f "${SHARED}/out/ill_s/reads/ill_s.read_class_counts.tsv" ]
}

# ------------------------------------------------------------------ SRP-13

@test "SRP-13a an Illumina sample publishes its directories, no NUPT nor isomers" {
    shared_ok
    local dir
    for dir in qc assembly layout polish reads annotation ; do
        [ -d "${SHARED}/out/ill_s/${dir}" ] || { echo "no ill_s/${dir}"; return 1; }
    done
    [ ! -e "${SHARED}/out/ill_s/nupt" ]
    [ ! -e "${SHARED}/out/ill_s/isomers" ]
    [ ! -e "${SHARED}/out/ill_s/partial" ]
    run ls "${SHARED}/out/ill_s/polish"
    [ "${output}" = "ill_s.ir_sync.tsv" ] || { echo "${output}"; return 1; }
    [ -s "${SHARED}/out/ill_s/ill_s.plastome.gbk" ]
    [ -s "${SHARED}/out/ill_s/ill_s.summary.tsv" ]
}
