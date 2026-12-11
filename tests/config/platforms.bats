#!/usr/bin/env bats
#
# Platform dispatch (conf/platforms.config):
#   PLT-01 every platform has a complete entry
#   PLT-02 command-line overrides apply to every sample and are recorded;
#          an override must suit every platform present
#   PLT-03 under -stub-run, each platform drives exactly the processes its
#          entry names
#   PLT-04 an assembler with no module is rejected at startup
#
# Adapted from nf-mitonumt's tests (its commit 689fcbf), for the M0 graph
# (D13).
#
# The expected process set of PLT-03 is derived from the resolved config
# (`nextflow config -properties`), not hard-coded: the test asserts that
# the graph follows the entry, whatever the entry says. Only the polisher
# -> processes table below is written out, because that mapping is the
# workflow's (subworkflows/polish.nf), not the config's.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# The platforms SS-02 accepts, from the parser itself.
ss02_platforms() {
    python3 -c "
import sys
sys.path.insert(0, '${REPO_ROOT}/bin')
import parse_samplesheet
print('\n'.join(parse_samplesheet.PLATFORMS))"
}

# The keys PLT-01 requires, from functions.nf.
required_keys() {
    sed -n "/^def platform_keys()/,/^}/p" "${REPO_ROOT}/modules/local/functions.nf" \
        | grep -o "'[a-z_]*'" | tr -d "'"
}

# A value of the resolved per-platform table: config_value ont polisher
config_value() {
    nf_props | sed -nE "s/^params\.platforms\.${1}\.${2}=(.*)$/\1/p"
}

# Items of a list-valued config entry, one per line: config_list ont suitable.assemblers
config_list() {
    config_value "${1}" "${2}" | tr -d "[]' " | tr ',' '\n'
}

# The processes a stub run launched, one "NAME COUNT" line each, sorted:
# the short process name (alias included) and how many tasks it ran.
# Reads the trace of the last run in ${BATS_TEST_TMPDIR}/out.
launched() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") col = i; next }
                { sub(/ \(.*$/, "", $col); n = split($col, parts, ":"); print parts[n] }' \
        "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt" \
        | LC_ALL=C sort | uniq -c | awk '{ print $2, $1 }'
}

# The processes the polisher of an entry implies (subworkflows/polish.nf).
polisher_processes() {
    case "${1}" in
        medaka)             echo "MEDAKA_CONSENSUS" ;;
        racon)              echo "MINIMAP2_RACON1 RACON_POLISH1 MINIMAP2_RACON2 RACON_POLISH2" ;;
        polypolish_pypolca) echo "BWAMEM2_ALIGN POLYPOLISH_POLISH PYPOLCA_POLISH" ;;
        none)               echo "" ;;
    esac
}

# The processes the filter of an entry implies (QC-01, QC-02), with the
# nanoq runs: raw reads, plus filtered reads when there is a filter.
filter_processes() {
    case "${1}" in
        chopper) echo "CHOPPER_FILTER 1" ; echo "NANOQ_STATS 2" ;;
        length)  echo "SEQKIT_LENGTH_FILTER 1" ; echo "NANOQ_STATS 2" ;;
        none)    echo "NANOQ_STATS 1" ;;
    esac
}

# The long-read path's own steps (subworkflows/long_*.nf), one task each
# for a sample with one assembler: the stubs give one candidate, NUPT
# flanks and isomers. Per assembler: layout; per candidate: self
# alignment and IR.
readonly -a LONG_STEPS=(
    MINIMAP2_BAIT FILTER_BAIT_HITS SEQKIT_GREP_RECRUITED NANOQ_RECRUITED
    RASUSA_ASSEMBLY
    PLASTOME_LAYOUT MINIMAP2_SELF FIND_INVERTED_REPEAT MINIMAP2_CANDIDATES
    SELECT_PLASTOME DOUBLE_DRAFT DRAFT_ISOMERS MINIMAP2_CLASSIFY_DRAFT
    CLASSIFY_DRAFT
    SEQKIT_GREP_PLASTID RASUSA_POLISH MINIMAP2_SELF_POLISHED SYNC_IR
    DIAMOND_MARKERS ORIENT_PLASTOME DOUBLE_FINAL MINIMAP2_CLASSIFY_FINAL
    CLASSIFY_FINAL EXTRACT_FLANKS SEQKIT_EXCLUDE MINIMAP2_FLANKS
    FLANK_DEPTH NUPT_JUNCTIONS MAKE_ISOMERS SEQKIT_ISOMER_READS
    MINIMAP2_ISOMERS COUNT_ISOMERS PLASTOME_DEPTH
)

# The Illumina path's own steps (M3, SRP-01; patch 14), one task each for
# a paired sample: statistics per read file, then the candidate's IR,
# selection, orientation, classification and depth shared with the long
# path. No NUPT report, no isomer counts.
readonly -a SHORT_STEPS=(
    MINIMAP2_SELF FIND_INVERTED_REPEAT MINIMAP2_CANDIDATES SELECT_PLASTOME
    MINIMAP2_SELF_POLISHED SYNC_IR DIAMOND_MARKERS ORIENT_PLASTOME
    DOUBLE_FINAL MAKE_ISOMERS MINIMAP2_CLASSIFY_FINAL CLASSIFY_FINAL
    PLASTOME_DEPTH
)

# Steps every final plastome goes through, both paths (M2, patch 10):
# annotation (ANN) and the sample summary (RPT-01); RUN_SUMMARY runs once
# per run (RPT-02).
readonly -a FINAL_STEPS=(
    CHLOE_ANNOTATE TRNASCAN_SE GFF_TO_GENBANK SAMPLE_SUMMARY RUN_SUMMARY
)

# Expected "NAME COUNT" lines for a one-row samplesheet of platform $1.
expected_for() {
    local -r platform="${1}"
    local assemblers
    assemblers="$(config_list "${platform}" assemblers)"
    local polisher
    polisher="$(config_value "${platform}" polisher | tr -d "'")"
    local path
    path="$(config_value "${platform}" path | tr -d "'")"
    local filter
    filter="$(config_value "${platform}" filter | tr -d "'")"
    {
        local a
        for a in ${assemblers} ; do
            echo "${a^^}_ASSEMBLE 1"
        done
        local p
        for p in $(polisher_processes "${polisher}") ; do
            echo "${p} 1"
        done
        if [ "${path}" = long ] ; then
            filter_processes "${filter}"
            printf '%s 1\n' "${LONG_STEPS[@]}"
        else
            echo "NANOQ_STATS 2"
            printf '%s 1\n' "${SHORT_STEPS[@]}"
        fi
        echo "FINALIZE_PLASTOME 1"
        printf '%s 1\n' "${FINAL_STEPS[@]}"
        echo "COLLECT_VERSIONS 1"
    } | LC_ALL=C sort
}

# ------------------------------------------------------------------ PLT-01

@test "PLT-01a every platform of SS-02 has every key in conf/platforms.config" {
    local props
    props="$(nf_props)"
    local platform key
    for platform in $(ss02_platforms) ; do
        for key in $(required_keys) ; do
            grep -qE "^params\.platforms\.${platform}\.${key}(=|\.)" <<< "${props}" || {
                echo "platform ${platform} lacks ${key}"; return 1
            }
        done
    done
}

@test "PLT-01b conf/platforms.config holds no platform SS-02 rejects" {
    local configured
    configured="$(nf_props | sed -nE 's/^params\.platforms\.([a-z_]+)\..*/\1/p' | sort -u)"
    [ "${configured}" = "$(ss02_platforms | sort)" ]
}

@test "PLT-01c the four keys named by PLT-01 are among the required keys" {
    local key
    for key in mapping_preset plastid_min_identity assemblers polisher ; do
        required_keys | grep -qx "${key}" || { echo "${key} not required"; return 1; }
    done
}

@test "PLT-01d a platform entry with a missing key fails startup validation" {
    # A -c file merges into params.platforms rather than replacing it, so
    # a key cannot be removed from a shipped entry this way; an incomplete
    # extra entry exercises the same check.
    cat > "${BATS_TEST_TMPDIR}/broken.config" <<'EOF'
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', assemblers: ['flye']]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config lacks plastid_min_identity, polisher, read_type_args"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-01e each entry's own values are among its suitable lists" {
    local platform value
    for platform in $(ss02_platforms) ; do
        for value in $(config_list "${platform}" assemblers) ; do
            config_list "${platform}" suitable.assemblers | grep -qx "${value}" \
                || { echo "${platform}: ${value} not suitable"; return 1; }
        done
        value="$(config_value "${platform}" polisher | tr -d "'")"
        config_list "${platform}" suitable.polishers | grep -qx "${value}" \
            || { echo "${platform}: ${value} not suitable"; return 1; }
        value="$(config_value "${platform}" mapping_preset | tr -d "'")"
        config_list "${platform}" suitable.mapping_presets | grep -qx "${value}" \
            || { echo "${platform}: ${value} not suitable"; return 1; }
    done
}

@test "PLT-01f a platform entry with incomplete suitable lists fails startup validation" {
    cat > "${BATS_TEST_TMPDIR}/broken.config" <<'EOF'
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', plastid_min_identity: 0.9, assemblers: ['flye'], polisher: 'medaka', read_type_args: [flye: '--nano-raw'], suitable: [assemblers: ['flye']]]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config: suitable lacks polishers, mapping_presets"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-01g a suitable list naming an unknown tool or preset fails validation" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.ont.suitable = [assemblers: ['flye', 'spades'], polishers: ['medaka'], mapping_presets: ['map-ont']]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config: suitable.assemblers names spades"* ]] \
        || { echo "${output}"; return 1; }
}

@test "PLT-01h a suitable assembler that takes a read-type option has one there" {
    # Flye must be told the read type; an entry that lists it as suitable
    # must give its option, or an override would run it with the wrong
    # read model.
    local props
    props="$(nf_props)"
    local platform assembler
    for platform in $(ss02_platforms) ; do
        for assembler in $(config_list "${platform}" suitable.assemblers) ; do
            case "${assembler}" in
                flye)
                    grep -qE "^params\.platforms\.${platform}\.read_type_args\.${assembler}=.*[^' ]" <<< "${props}" || {
                        echo "${platform}: ${assembler} suitable but no read-type option"; return 1
                    } ;;
            esac
        done
    done
}

# ------------------------------------------------------------------ PLT-02

@test "PLT-02a overrides apply to every platform entry in params.json" {
    nf_valid -stub-run --assemblers flye --plastid_min_identity 0.9 \
             --mapping_preset lr:hq --polisher none
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" <<'PYTHON'
import json
import sys
record = json.load(open(sys.argv[1]))
assert record["params"]["assemblers"] == ["flye"], record["params"]
assert record["params"]["plastid_min_identity"] == 0.9
assert record["params"]["mapping_preset"] == "lr:hq"
assert record["params"]["polisher"] == "none"
assert set(record["platforms"]) == {"ont", "pacbio_clr", "pacbio_hifi",
                                    "illumina"}
for name, entry in record["platforms"].items():
    assert entry["assemblers"] == ["flye"], name
    assert entry["plastid_min_identity"] == 0.9, name
    assert entry["mapping_preset"] == "lr:hq", name
    assert entry["polisher"] == "none", name
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02b without overrides params.json holds the config values" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" <<'PYTHON'
import json
import sys
record = json.load(open(sys.argv[1]))
assert record["params"]["assemblers"] is None
assert record["platforms"]["ont"]["plastid_min_identity"] == 0.95
assert record["platforms"]["pacbio_hifi"]["polisher"] == "none"
assert record["platforms"]["illumina"]["mapping_preset"] == "sr"
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02c an override reaches every sample of a mixed run" {
    nf_run -stub-run --input "${SHEETS}/long_reads.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --polisher none
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run launched
    [[ "${output}" == *"FLYE_ASSEMBLE 3"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" != *"MEDAKA_CONSENSUS"* ]]
    [[ "${output}" != *"RACON_POLISH"* ]]
}

@test "PLT-02d the command-line values reach the tools' command lines" {
    nf_run -stub-run --input "${SHEETS}/pacbio_clr.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --mapping_preset map-pb
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run find "${BATS_TEST_TMPDIR}/work" -name .command.sh \
        -exec grep -l -e "minimap2 -x map-pb " {} +
    [ -n "${output}" ]
}

@test "PLT-02e invalid override values are rejected at startup" {
    local args
    for args in "--plastid_min_identity 1.5" "--plastid_min_identity 0" \
                "--plastid_min_identity abc" "--mapping_preset map-foo" \
                "--polisher pilon" ; do
        # shellcheck disable=SC2086 # word splitting is the point
        nf_valid ${args}
        [ "${status}" -ne 0 ] || { echo "accepted: ${args}"; return 1; }
        [[ "${output}" == *"Parameter validation failed"* ]]
        no_process_ran
    done
}

@test "PLT-02f an assembler unsuitable for a platform present is rejected" {
    nf_run --input "${SHEETS}/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --assemblers flye --polisher none
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"Parameter validation failed"* ]]
    [[ "${output}" == *"--assemblers: flye does not suit platform illumina (sample ill_s); suitable there: getorganelle"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-02g a polisher unsuitable for a platform present is rejected" {
    nf_run --input "${SHEETS}/illumina.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --polisher medaka
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--polisher: medaka does not suit platform illumina (sample ill_s)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-02h a mapping preset unsuitable for a platform present is rejected" {
    nf_valid --mapping_preset sr
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--mapping_preset: sr does not suit platform ont (sample ont_s); suitable there: map-ont, lr:hq"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-02i only the platforms present are checked" {
    # Racon suits ONT, not Illumina; no Illumina sample here.
    nf_valid -stub-run --polisher racon
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02j unsuitable overrides join the aggregated report" {
    nf_run --input "${SHEETS}/illumina.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --assemblers flye --polisher racon \
           --mapping_preset map-ont --publish_mode bogus
    [ "${status}" -ne 0 ]
    local fragment
    for fragment in "--assemblers: flye does not suit" \
                    "--polisher: racon does not suit" \
                    "--mapping_preset: map-ont does not suit" \
                    "publish_mode" ; do
        [[ "${output}" == *"${fragment}"* ]] || { echo "missing: ${fragment}"; echo "${output}"; return 1; }
    done
}

@test "PLT-02k every assembler in a list must suit, not just one" {
    nf_run --input "${SHEETS}/pacbio_hifi.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --assemblers flye,getorganelle
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--assemblers: getorganelle does not suit platform pacbio_hifi (sample hifi_s); suitable there: flye"* ]] \
        || { echo "${output}"; return 1; }
}

# ------------------------------------------------------------------ PLT-03

@test "PLT-03a each platform drives exactly the processes its entry names" {
    local platform
    for platform in $(ss02_platforms) ; do
        nf_run -stub-run --input "${SHEETS}/${platform}.csv" \
               --outdir "${BATS_TEST_TMPDIR}/out"
        [ "${status}" -eq 0 ] || { echo "${platform}: run failed"; echo "${output}"; return 1; }
        diff <(expected_for "${platform}") <(launched) || {
            echo "${platform}: launched processes differ from its entry (< expected, > launched)"
            return 1
        }
        rm -rf "${BATS_TEST_TMPDIR}/out"
    done
}

@test "PLT-03b a long+short sample adds the short-read polishing steps" {
    nf_run -stub-run --input "${SHEETS}/pair.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    diff <( { expected_for pacbio_hifi
              printf '%s\n' "BWAMEM2_ALIGN 1" "POLYPOLISH_POLISH 1" "PYPOLCA_POLISH 1"
            } | LC_ALL=C sort) <(launched)
}

@test "PLT-03c GetOrganelle's candidate is the draft (SRP-06)" {
    # With polisher none, the draft goes from SELECT_PLASTOME, whose only
    # candidate is GetOrganelle's, to orientation unpolished.
    nf_run -stub-run --input "${SHEETS}/illumina.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --polisher none
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local -a staged
    mapfile -t staged < <(find "${BATS_TEST_TMPDIR}/work" -path '*/candidates/*' -name '*.fasta' -printf '%f\n')
    [ "${staged[*]}" = "ill_s.getorganelle_graph1.1.fasta" ] || { echo "${staged[*]}"; return 1; }
    run launched
    run ! grep -E '^(BWAMEM2_ALIGN|POLYPOLISH_POLISH|PYPOLCA_POLISH|MEDAKA_CONSENSUS|RACON_POLISH[12]) ' <<< "${output}"
    [ -s "${BATS_TEST_TMPDIR}/out/ill_s/ill_s.plastome.fa" ]
}

# ------------------------------------------------------------------ PLT-04

@test "PLT-04a an assembler with no module is rejected, listing the valid names" {
    nf_valid --assemblers flye,spades
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'assemblers' must list one or more of flye, getorganelle (got: 'flye,spades')"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-04b an empty assembler list is rejected" {
    nf_valid --assemblers ','
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'assemblers' must list one or more of"* ]]
}

@test "PLT-04c an unknown assembler in conf/platforms.config is rejected too" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.ont.assemblers = ['flye', 'spades']
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config names unknown assembler(s) spades"* ]]
    no_process_ran
}

@test "PLT-04d the implemented names and the assembler modules agree" {
    local listed
    listed="$(sed -n "/^def implemented_assemblers()/,/^}/p" \
                  "${REPO_ROOT}/modules/local/functions.nf" \
              | grep -o "'[a-z0-9]*'" | tr -d "'" | sort)"
    local modules
    modules="$(find "${REPO_ROOT}/modules" -maxdepth 1 -name '*_assemble.nf' \
               | sed -E 's#^.*/(.*)_assemble\.nf$#\1#' | sort)"
    [ "${listed}" = "${modules}" ] || {
        echo "functions.nf: ${listed}"; echo "modules/: ${modules}"; return 1
    }
    # and each module is called from a subworkflow (LONG_DRAFT, SHORT_DRAFT;
    # patch 18: the M0 assemble subworkflow is gone)
    local name
    for name in ${listed} ; do
        find "${REPO_ROOT}/subworkflows" -name '*.nf' -exec grep -q "${name^^}_ASSEMBLE(" {} + || {
            echo "${name} is not called in subworkflows/"; return 1
        }
    done
}
