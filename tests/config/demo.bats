#!/usr/bin/env bats
#
# The demo dataset (assets/demo/, D03, D20):
#   DEM-02 committed, synthetic, built by make_demo.sh with a fixed seed:
#          ONT reads at ~60x from the A. thaliana plastome NC_000932.1,
#          half from each isomer, and a 1 Mb nuclear-like background at
#          ~5x carrying three insertions of plastid DNA (3, 5 and 8 kb)
#   DEM-03 re-running make_demo.sh reproduces the committed files byte for
#          byte (needs the pinned badread; skipped otherwise)
#
# Adapted from nf-mitonumt's tests (its commit 7135892).

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    DEMO="${REPO_ROOT}/assets/demo"
}

# Read origins from the badread headers: "<id> <contig>,<strand>,<a>-<b> ...".
origins() {
    gzip -dc "${DEMO}/ont_reads.fastq.gz" | awk 'NR % 4 == 1 { split($2, f, ","); print f[1] }'
}

# Bases of the reads from contig $1.
bases_from() {
    gzip -dc "${DEMO}/ont_reads.fastq.gz" \
        | awk -v contig="${1}" 'NR % 4 == 1 { split($2, f, ","); keep = (f[1] == contig) }
                                NR % 4 == 2 && keep { n += length($0) } END { print n + 0 }'
}

# The plastome sequence, one line.
plastome() {
    grep -v '^>' "${DEMO}/NC_000932.1.fasta" | tr -d '\n'
}

# ------------------------------------------------------------------ DEM-02

@test "DEM-02a the demo files are committed" {
    local f
    for f in make_demo.sh simulate_genome.py NC_000932.1.fasta \
             ont_reads.fastq.gz nupts.tsv samplesheet.csv ; do
        git -C "${REPO_ROOT}" ls-files --error-unmatch "assets/demo/${f}" > /dev/null || {
            echo "assets/demo/${f} is not tracked"; return 1
        }
    done
}

@test "DEM-02b the seed plastome is the A. thaliana RefSeq NC_000932.1 (154,478 bp)" {
    run head -n 1 "${DEMO}/NC_000932.1.fasta"
    [[ "${output}" == ">NC_000932.1 Arabidopsis thaliana chloroplast"* ]]
    [ "$(plastome | wc -c)" -eq 154478 ]
}

@test "DEM-02c the samplesheet is valid and names one ONT sample" {
    run python3 "${REPO_ROOT}/bin/parse_samplesheet.py" "${DEMO}/samplesheet.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "${#lines[@]}" -eq 2 ]
    [[ "${lines[1]}" == "thaliana_demo"$'\t'*$'\t'"ont"$'\t'*"/assets/demo/ont_reads.fastq.gz"* ]] \
        || { echo "${lines[1]}"; return 1; }
}

@test "DEM-02d the reads come only from the two isomers and the synthetic background" {
    run bash -c "$(declare -f origins); DEMO='${DEMO}'; origins | LC_ALL=C sort -u | tr '\n' ' '"
    # badread's own junk and random reads (1% each) are the only others
    [ "${output}" = "isomer_A isomer_B junk_seq nuclear random_seq " ] || { echo "${output}"; return 1; }
}

@test "DEM-02e the plastome is at ~60x, half from each isomer" {
    local a
    a="$(bases_from isomer_A)"
    local b
    b="$(bases_from isomer_B)"
    # 60x of 154,478 bp within 15%; each isomer 30x within 20%
    (( a + b > 154478 * 51 && a + b < 154478 * 69 )) || { echo "plastid bases: $(( a + b ))"; return 1; }
    local n
    for n in "${a}" "${b}" ; do
        (( n > 154478 * 24 && n < 154478 * 36 )) || { echo "isomer bases: ${a} ${b}"; return 1; }
    done
}

@test "DEM-02f the background is 1 Mb at ~5x" {
    local n
    n="$(bases_from nuclear)"
    # 1 Mb plus 16 kb of insertions, 5x within 15%
    (( n > 1016000 * 425 / 100 && n < 1016000 * 575 / 100 )) || { echo "nuclear bases: ${n}"; return 1; }
}

@test "DEM-02g the three insertions are plastid DNA from the LSC, the SSC and across the LSC/IRb junction" {
    run cut -f 1,4,5,6 "${DEMO}/nupts.tsv"
    [ "${output}" = "$(printf 'name\tplastid_start\tplastid_end\tstrand\nnupt_lsc\t20000\t23000\t+\nnupt_ssc\t115000\t120000\t-\nnupt_jlb\t80000\t88000\t+')" ] \
        || { echo "${output}"; return 1; }
    # LSC 1-84,170; IRb 84,171-110,434; SSC 110,435-128,214 (NC_000932.1)
    (( 23000 <= 84170 && 115000 >= 110434 && 120000 <= 128214 && 80000 < 84170 && 88000 > 84170 ))
}

@test "DEM-02h background reads span every insertion junction" {
    local spanning
    spanning="$(gzip -dc "${DEMO}/ont_reads.fastq.gz" | awk -v nupts="${DEMO}/nupts.tsv" '
        BEGIN { while ((getline line < nupts) > 0) { if (line ~ /^name/) continue
                split(line, f, "\t"); n++; s[n] = f[2]; e[n] = f[3] } }
        NR % 4 == 1 && $2 ~ /^nuclear,/ {
            split($2, f, ","); split(f[3], r, "-")
            for (i = 1; i <= n; i++) {
                if (r[1] <= s[i] - 500 && r[2] >= s[i] + 500) c[i "s"]++
                if (r[1] <= e[i] - 500 && r[2] >= e[i] + 500) c[i "e"]++ } }
        END { for (i = 1; i <= n; i++) printf "%d %d ", c[i "s"] + 0, c[i "e"] + 0 }')"
    local count
    for count in ${spanning} ; do
        (( count >= 2 )) || { echo "reads over each junction (start end per insertion): ${spanning}"; return 1; }
    done
}

@test "DEM-02i make_demo.sh is seeded and pins badread" {
    grep -q '^readonly SEED=[0-9]' "${DEMO}/make_demo.sh"
    # shellcheck disable=SC2016 # the literal text of make_demo.sh
    grep -q -e '--seed "${seed}"' "${DEMO}/make_demo.sh"
    grep -q '^readonly BADREAD_VERSION="[0-9.]*"' "${DEMO}/make_demo.sh"
}

# ------------------------------------------------------------------ DEM-03

@test "DEM-03 make_demo.sh reproduces the committed files byte for byte" {
    require_tools badread
    local -r pinned="$(sed -nE 's/^readonly BADREAD_VERSION="(.*)"$/\1/p' "${DEMO}/make_demo.sh")"
    [[ "$(badread --version 2>&1)" == *"${pinned}"* ]] || skip "badread is not ${pinned}"
    run bash "${DEMO}/make_demo.sh" "${BATS_TEST_TMPDIR}/rebuilt"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local f
    for f in ont_reads.fastq.gz nupts.tsv samplesheet.csv ; do
        cmp "${DEMO}/${f}" "${BATS_TEST_TMPDIR}/rebuilt/${f}" || {
            echo "${f} differs"; return 1
        }
    done
}
