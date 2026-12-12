#!/usr/bin/env bats
#
# The M1 long-read path under -stub-run, where each stub records the
# command line its script would run (task .command.sh):
#   PLT-05 platform paths and filters
#   QC-01..QC-03 read filters and statistics
#   RCR-01 bait mapping
#   SUB-01, SUB-03 subsampling for assembly and for polishing
#   ASM-01, ASM-02 Flye's graph; candidates mapped to the bait
#   LAY-03 the self-alignment
#   CLS-01, CLS-04 classification against draft and final plastome
#   POL-01, POL-02 polishing reads, no polisher on HiFi
#   ORI-01 marker search
#   OUT-04 per-sample directories
#
# Process names (aliases of the shared modules) are part of what these
# tests fix: CHOPPER_FILTER, SEQKIT_LENGTH_FILTER, NANOQ_STATS,
# MINIMAP2_BAIT, RASUSA_ASSEMBLY, RASUSA_POLISH, SEQKIT_GREP_PLASTID,
# MINIMAP2_SELF, MINIMAP2_CANDIDATES, MINIMAP2_CLASSIFY_DRAFT,
# MINIMAP2_CLASSIFY_FINAL, SYNC_IR, DIAMOND_MARKERS.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/all"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${SHARED}" --input "${SHEETS}/all_platforms.csv"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${SHARED}/status")" -eq 0 ] || { cat "${SHARED}/log"; return 1; }
}

# The script of process $1 for tag $2 in the shared run; fails unless
# exactly one task matches.
script_of() {
    local -a files
    mapfile -t files < <(task_script "${1}" "${2}" "${SHARED}")
    [ "${#files[@]}" -eq 1 ] || { echo "${1} (${2}): ${#files[@]} task(s)"; return 1; }
    cat "${files[0]}"
}

# Number of tasks of process $1 whose tag starts with sample $2.
tasks_for() {
    awk -F'\t' -v want="${1}" -v sample="${2}" '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") n = i; next }
        { name = $n; t = ""
          if (match(name, / \(.*\)$/)) { t = substr(name, RSTART + 2, RLENGTH - 3); name = substr(name, 1, RSTART - 1) }
          k = split(name, p, ":"); split(t, q, ":")
          if (p[k] == want && q[1] == sample) c++ }
        END { print c + 0 }
    ' "${SHARED}/out/pipeline_info/execution_trace.txt"
}

# ---------------------------------------------------------------- PLT-05

@test "PLT-05a each platform entry names its path and filter" {
    # nf_props: one line per key on every supported Nextflow (-flat prints
    # params.platforms whole, on one line, up to 25.10; patch 19)
    run nf_props
    local expected
    for expected in \
        "params.platforms.ont.path=long" \
        "params.platforms.ont.filter=chopper" \
        "params.platforms.pacbio_hifi.path=long" \
        "params.platforms.pacbio_hifi.filter=none" \
        "params.platforms.pacbio_clr.path=long" \
        "params.platforms.pacbio_clr.filter=length" \
        "params.platforms.illumina.path=short" \
        "params.platforms.illumina.filter=none" ; do
        grep -qxF "${expected}" <<< "${output}" || { echo "missing: ${expected}"; return 1; }
    done
}

@test "PLT-05b an unknown path or filter fails at startup" {
    printf '%s\n' "params.platforms.ont.filter = 'trim'" \
        "params.platforms.pacbio_hifi.path = 'medium'" \
        > "${BATS_TEST_TMPDIR}/bad.config"
    nf_valid -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config names unknown filter 'trim' (valid: chopper, length, none)"* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"platform 'pacbio_hifi' in conf/platforms.config names unknown path 'medium' (valid: long, short)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-05c a short-path sample takes the Illumina path's steps (SRP-01)" {
    [ "$(tasks_for GETORGANELLE_ASSEMBLE ill_s)" -eq 1 ]
    [ "$(tasks_for NANOQ_STATS ill_s)" -eq 2 ]
    local process
    for process in SYNC_IR DIAMOND_MARKERS MINIMAP2_CLASSIFY_FINAL ; do
        [ "$(tasks_for "${process}" ill_s)" -eq 1 ] || { echo "${process}: $(tasks_for "${process}" ill_s) task(s) for ill_s"; return 1; }
    done
    for process in MINIMAP2_BAIT RASUSA_ASSEMBLY ; do
        [ "$(tasks_for "${process}" ill_s)" -eq 0 ] || { echo "${process} ran for ill_s"; return 1; }
    done
}

# ------------------------------------------------------------ QC-01..03

@test "QC-01a ONT reads go through chopper with the D14 defaults" {
    run script_of CHOPPER_FILTER ont_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"chopper -q 10 -l 1000 "* ]] || { echo "${output}"; return 1; }
    [ "$(tasks_for CHOPPER_FILTER hifi_s)" -eq 0 ]
    [ "$(tasks_for CHOPPER_FILTER clr_s)" -eq 0 ]
}

@test "QC-01b the chopper cut-offs follow the parameters" {
    nf_valid -stub-run --min_read_quality 12 --min_read_length 2000
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local file
    file="$(task_script CHOPPER_FILTER ont_s "${BATS_TEST_TMPDIR}")"
    grep -q "chopper -q 12 -l 2000 " "${file}"
}

@test "QC-02a CLR reads are filtered on length only, HiFi reads not at all" {
    run script_of SEQKIT_LENGTH_FILTER clr_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"seqkit seq -j 1 -m 1000 "* ]] || { echo "${output}"; return 1; }
    [ "$(tasks_for SEQKIT_LENGTH_FILTER hifi_s)" -eq 0 ]
    [ "$(tasks_for SEQKIT_LENGTH_FILTER ont_s)" -eq 0 ]
}

@test "QC-03a nanoq statistics before and after filtering are published" {
    local out="${SHARED}/out"
    [ -f "${out}/ont_s/qc/ont_s.raw.nanoq.txt" ]
    [ -f "${out}/ont_s/qc/ont_s.filtered.nanoq.txt" ]
    [ -f "${out}/clr_s/qc/clr_s.filtered.nanoq.txt" ]
    [ -f "${out}/hifi_s/qc/hifi_s.raw.nanoq.txt" ]
    [ ! -e "${out}/hifi_s/qc/hifi_s.filtered.nanoq.txt" ]
}

# --------------------------------------------------------------- RCR-01

@test "RCR-01a filtered reads are mapped to the shipped bait, PAF sorted" {
    run script_of MINIMAP2_BAIT ont_s:bait
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"minimap2 -x map-ont -c --secondary=no "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"plastomes.fasta.gz"* ]]
    [[ "${output}" == *"| LC_ALL=C sort "* ]]
}

@test "RCR-01b --bait_nucleotides replaces the shipped bait" {
    printf '>mine\nACGT\n' > "${BATS_TEST_TMPDIR}/my_bait.fasta"
    nf_valid -stub-run --bait_nucleotides "${BATS_TEST_TMPDIR}/my_bait.fasta"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local file
    file="$(task_script MINIMAP2_BAIT ont_s:bait "${BATS_TEST_TMPDIR}")"
    grep -q "my_bait.fasta" "${file}"
    run ! grep -q "plastomes.fasta.gz" "${file}"
}

# ------------------------------------------------------- SUB-01, SUB-03

@test "SUB-01a the recruited reads are subsampled with the seed before Flye" {
    run script_of RASUSA_ASSEMBLY ont_s:assembly
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"rasusa reads --coverage 100 --genome-size 160000 --seed 1 "* ]] \
        || { echo "${output}"; return 1; }
    run script_of FLYE_ASSEMBLE ont_s
    [[ "${output}" == *"ont_s.assembly.fastq.gz"* ]] || { echo "${output}"; return 1; }
}

@test "SUB-03a POL-01a the polisher gets the subsampled plastid reads" {
    run script_of SEQKIT_GREP_PLASTID ont_s:plastid
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"seqkit grep "* ]]
    run script_of RASUSA_POLISH ont_s:polish
    [[ "${output}" == *"rasusa reads --coverage 100 --genome-size 160000 --seed 1 "* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"ont_s.plastid.fastq.gz"* ]]
    run script_of MEDAKA_CONSENSUS ont_s
    [[ "${output}" == *"ont_s.polish.fastq.gz"* ]] || { echo "${output}"; return 1; }
}

@test "POL-02a HiFi has no polisher: the draft goes to the IR step" {
    local process
    for process in MEDAKA_CONSENSUS RACON_POLISH1 RACON_POLISH2 ; do
        [ "$(tasks_for "${process}" hifi_s)" -eq 0 ] || { echo "${process} ran"; return 1; }
    done
    [ "$(tasks_for SYNC_IR hifi_s)" -eq 1 ]
    [ "$(tasks_for RACON_POLISH2 clr_s)" -eq 1 ]
}

# ------------------------------------------------------- ASM-01, ASM-02

@test "ASM-01a Flye's graph is published beside its assembly" {
    [ -f "${SHARED}/out/ont_s/assembly/ont_s.flye.gfa" ]
    [ -f "${SHARED}/out/ont_s/assembly/ont_s.candidates.tsv" ]
}

@test "ASM-02a candidates are mapped to the bait with asm20" {
    run script_of MINIMAP2_CANDIDATES ont_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"minimap2 -c -x asm20 "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"| LC_ALL=C sort "* ]]
}

# --------------------------------------------------------------- LAY-03

@test "LAY-03a the self-alignment keeps self hits and the cs tag" {
    local -a files
    mapfile -t files < <(task_scripts MINIMAP2_SELF "${SHARED}")
    [ "${#files[@]}" -ge 1 ]
    local file
    for file in "${files[@]}" ; do
        grep -q "minimap2 -c --cs -x asm5 " "${file}" || { cat "${file}"; return 1; }
        if grep -q -- " -X " "${file}" ; then cat "${file}"; return 1; fi
    done
}

# ------------------------------------------------------- CLS-01, CLS-04

@test "CLS-01a every filtered read is mapped to the isomers of the draft and final" {
    local step
    for step in classify_draft classify_final ; do
        local process="MINIMAP2_${step^^}"
        run script_of "${process}" "ont_s:${step}"
        [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
        [[ "${output}" == *"minimap2 -x map-ont -c --secondary=no "* ]] || { echo "${output}"; return 1; }
        [[ "${output}" == *".isomers.fasta"* ]] || { echo "${output}"; return 1; }
        [[ "${output}" == *"ont_s.filtered.fastq.gz"* ]] || { echo "${output}"; return 1; }
    done
}

@test "CLS-04a both classifications are published" {
    local out="${SHARED}/out/ont_s"
    [ -f "${out}/polish/ont_s.draft_read_classes.tsv" ]
    [ -f "${out}/reads/ont_s.read_classes.tsv" ]
    [ -f "${out}/reads/ont_s.read_class_counts.tsv" ]
}

# --------------------------------------------------------------- ORI-01

@test "ORI-01a the plastome is searched for the marker proteins, sorted" {
    run script_of DIAMOND_MARKERS ont_s
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"diamond blastx "* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"markers.faa"* ]]
    [[ "${output}" == *"| LC_ALL=C sort "* ]]
}

# --------------------------------------------------------------- OUT-04

@test "OUT-04a a long-path sample publishes its directories" {
    local sample
    local dir
    for sample in ont_s clr_s hifi_s ; do
        for dir in qc assembly layout polish reads nupt isomers ; do
            [ -d "${SHARED}/out/${sample}/${dir}" ] || { echo "no ${sample}/${dir}"; return 1; }
        done
        [ -f "${SHARED}/out/${sample}/${sample}.plastome.fa" ]
        [ ! -e "${SHARED}/out/${sample}/partial" ]
    done
    [ -f "${SHARED}/out/ont_s/layout/ont_s.layout.tsv" ]
    [ -f "${SHARED}/out/ont_s/nupt/ont_s.nupt_junctions.tsv" ]
    [ -f "${SHARED}/out/ont_s/nupt/ont_s.nupt_candidates.tsv" ]
    [ -f "${SHARED}/out/ont_s/isomers/ont_s.isomers.tsv" ]
    [ -f "${SHARED}/out/ont_s/polish/ont_s.ir_sync.tsv" ]
}

@test "OUT-04b no versions.tsv fragment is published in a sample directory" {
    run find "${SHARED}/out" -path "${SHARED}/out/pipeline_info" -prune -o -name versions.tsv -print
    [ "${status}" -eq 0 ]
    [ -z "${output}" ] || { echo "${output}"; return 1; }
}
