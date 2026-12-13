#!/usr/bin/env bats
#
# The demo dataset (assets/demo/, D03, D20):
#   DEM-02 synthetic, built by make_demo.sh with a fixed seed: ONT reads
#          at ~60x from the A. thaliana plastome NC_000932.1, half from
#          each isomer, and a 1 Mb nuclear-like background at ~5x carrying
#          three insertions of plastid DNA (3, 5 and 8 kb). The reads are
#          not committed (D20 amended): their MD5 is
#   DEM-03 re-running make_demo.sh reproduces the committed files, and
#          reads with the committed MD5
#
# The checks on the reads build them once, into a scratch directory
# (needs the pinned badread; skipped otherwise).
#
# Adapted from nf-mitonumt's tests (its commit 7135892).

bats_require_minimum_version 1.5.0

# The badread version make_demo.sh pins, and whether it is installed;
# with the Illumina sample (SRP-14, patch 15), the pinned wgsim and
# GetOrganelle too.
pinned_badread() {
    local -r pinned="$(sed -nE 's/^readonly BADREAD_VERSION="(.*)"$/\1/p' "${DEMO}/make_demo.sh")"
    local -r wgsim_pin="$(sed -nE 's/^readonly WGSIM_VERSION="(.*)"$/\1/p' "${DEMO}/make_demo.sh")"
    local -r getorganelle_pin="$(sed -nE 's/^readonly GETORGANELLE_VERSION="(.*)"$/\1/p' "${DEMO}/make_demo.sh")"
    command -v badread > /dev/null 2>&1 && [[ "$(badread --version 2>&1)" == *"${pinned}"* ]] \
        && command -v wgsim > /dev/null 2>&1 && [[ "$(wgsim 2>&1)" == *"Version: ${wgsim_pin}"* ]] \
        && command -v get_organelle_config.py > /dev/null 2>&1 \
        && [[ "$(get_organelle_config.py --version 2>&1)" == *"${getorganelle_pin}"* ]]
}

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export DEMO="${REPO_ROOT}/assets/demo"
    export BUILT="${BATS_FILE_TMPDIR}/built"
    if pinned_badread ; then
        bash "${DEMO}/make_demo.sh" "${BUILT}" > "${BATS_FILE_TMPDIR}/build.log" 2>&1 \
            || echo "make_demo.sh failed" > "${BATS_FILE_TMPDIR}/build.failed"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
}

# The tests on the reads need them built.
needs_reads() {
    [ ! -e "${BATS_FILE_TMPDIR}/build.failed" ] || { cat "${BATS_FILE_TMPDIR}/build.log"; return 1; }
    [ -s "${BUILT}/ont_reads.fastq.gz" ] || skip "the pinned badread is not installed"
}

# Read origins from the badread headers: "<id> <contig>,<strand>,<a>-<b> ...".
origins() {
    gzip -dc "${BUILT}/ont_reads.fastq.gz" | awk 'NR % 4 == 1 { split($2, f, ","); print f[1] }'
}

# Bases of the reads from contig $1.
bases_from() {
    gzip -dc "${BUILT}/ont_reads.fastq.gz" \
        | awk -v contig="${1}" 'NR % 4 == 1 { split($2, f, ","); keep = (f[1] == contig) }
                                NR % 4 == 2 && keep { n += length($0) } END { print n + 0 }'
}

# The plastome sequence, one line.
plastome() {
    grep -v '^>' "${DEMO}/NC_000932.1.fasta" | tr -d '\n'
}

# ------------------------------------------------------------------ DEM-02

@test "DEM-02a the demo files are committed, the reads are not" {
    local f
    for f in make_demo.sh simulate_genome.py NC_000932.1.fasta \
             ont_reads.fastq.gz.md5 nupts.tsv samplesheet.csv ; do
        git -C "${REPO_ROOT}" ls-files --error-unmatch "assets/demo/${f}" > /dev/null || {
            echo "assets/demo/${f} is not tracked"; return 1
        }
    done
    [ -z "$(git -C "${REPO_ROOT}" ls-files assets/demo/ont_reads.fastq.gz)" ]
    git -C "${REPO_ROOT}" check-ignore -q assets/demo/ont_reads.fastq.gz
}

@test "DEM-02b the seed plastome is the A. thaliana RefSeq NC_000932.1 (154,478 bp)" {
    run head -n 1 "${DEMO}/NC_000932.1.fasta"
    [[ "${output}" == ">NC_000932.1 Arabidopsis thaliana chloroplast"* ]]
    [ "$(plastome | wc -c)" -eq 154478 ]
}

@test "DEM-02c the samplesheet is valid and names the ONT sample and the Illumina sample (SRP-14)" {
    needs_reads
    run python3 "${REPO_ROOT}/bin/parse_samplesheet.py" "${BUILT}/samplesheet.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "${#lines[@]}" -eq 3 ]
    [[ "${lines[1]}" == "thaliana_demo"$'\t'*$'\t'"ont"$'\t'*"/built/ont_reads.fastq.gz"* ]] \
        || { echo "${lines[1]}"; return 1; }
    [[ "${lines[2]}" == "thaliana_demo_illumina"$'\t'*$'\t'"illumina"$'\t'*"/built/illumina_R1.fastq.gz"$'\t'*"/built/illumina_R2.fastq.gz"* ]] \
        || { echo "${lines[2]}"; return 1; }
}

@test "DEM-02d the reads come only from the two isomers and the synthetic background" {
    needs_reads
    run bash -c "$(declare -f origins); BUILT='${BUILT}'; origins | LC_ALL=C sort -u | tr '\n' ' '"
    # badread's own junk and random reads (1% each) are the only others
    [ "${output}" = "isomer_A isomer_B junk_seq nuclear random_seq " ] || { echo "${output}"; return 1; }
}

@test "DEM-02e the plastome is at ~60x, half from each isomer" {
    needs_reads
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
    needs_reads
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
    needs_reads
    local spanning
    spanning="$(gzip -dc "${BUILT}/ont_reads.fastq.gz" | awk -v nupts="${DEMO}/nupts.tsv" '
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

@test "DEM-03 make_demo.sh reproduces the committed files, and reads with the committed MD5" {
    needs_reads
    local f
    for f in ont_reads.fastq.gz.md5 nupts.tsv samplesheet.csv ; do
        cmp "${DEMO}/${f}" "${BUILT}/${f}" || { echo "${f} differs"; return 1; }
    done
    (cd "${BUILT}" && md5sum -c --quiet "${DEMO}/ont_reads.fastq.gz.md5")
}

# ------------------------------------------------------------------ SRP-14
# wgsim names a read contig_start_end_errors1_errors2_counter/mate.

@test "SRP-14a the Illumina reads' MD5 is committed, the reads and the database are not" {
    git -C "${REPO_ROOT}" ls-files --error-unmatch assets/demo/illumina_reads.md5 > /dev/null
    local f
    for f in illumina_R1.fastq.gz illumina_R2.fastq.gz getorganelle_db/SeedDatabase/embplant_pt.fasta ; do
        [ -z "$(git -C "${REPO_ROOT}" ls-files "assets/demo/${f}")" ] || { echo "${f} is tracked"; return 1; }
        git -C "${REPO_ROOT}" check-ignore -q "assets/demo/${f}" || { echo "${f} is not ignored"; return 1; }
    done
}

@test "SRP-14b Illumina pairs: 2 x 150 bp, mates in step, from the isomers (~50x each) and the background" {
    needs_reads
    run bash -c "paste <(gzip -dc '${BUILT}/illumina_R1.fastq.gz' | awk 'NR % 4 == 1 || NR % 4 == 2') \
                       <(gzip -dc '${BUILT}/illumina_R2.fastq.gz' | awk 'NR % 4 == 1 || NR % 4 == 2') \
        | awk -F'\t' 'NR % 2 == 1 { a = \$1; b = \$2; sub(/\/1\$/, \"\", a); sub(/\/2\$/, \"\", b)
                                    if (a != b) bad++; k = split(substr(a, 2), f, \"_\"); o = f[1]
                                    for (i = 2; i <= k - 5; i++) o = o \"_\" f[i]; next }
                      { if (length(\$1) != 150 || length(\$2) != 150) bad++; n[o]++ }
                      END { print bad + 0, n[\"isomer_A\"] + 0, n[\"isomer_B\"] + 0, n[\"nuclear\"] + 0 }'"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local bad a b nuclear
    read -r bad a b nuclear <<< "${output}"
    [ "${bad}" -eq 0 ] || { echo "${output}"; return 1; }
    # 50x of 154,478 bp is ~25,700 pairs of 300 bases, within 15%
    local n
    for n in "${a}" "${b}" ; do
        (( n > 21900 && n < 29600 )) || { echo "isomer pairs: ${a} ${b}"; return 1; }
    done
    (( nuclear > 14000 && nuclear < 19500 )) || { echo "nuclear pairs: ${nuclear}"; return 1; }
}

@test "SRP-14c make_demo.sh reproduces the Illumina reads' MD5" {
    needs_reads
    cmp "${DEMO}/illumina_reads.md5" "${BUILT}/illumina_reads.md5"
    (cd "${BUILT}" && md5sum -c --quiet "${DEMO}/illumina_reads.md5")
}

@test "SRP-14d make_demo.sh pins wgsim, GetOrganelle and its database; the demo profile points at the database" {
    grep -q '^readonly WGSIM_VERSION="[0-9.a-z-]*"' "${DEMO}/make_demo.sh"
    grep -q '^readonly GETORGANELLE_VERSION="1.7.7.1"' "${DEMO}/make_demo.sh"
    grep -q '^readonly GETORGANELLE_DB_VERSION="[0-9.]*"' "${DEMO}/make_demo.sh"
    # shellcheck disable=SC2016 # the literal text of make_demo.sh
    grep -q -e '-a embplant_pt,embplant_mt --use-version "${GETORGANELLE_DB_VERSION}"' "${DEMO}/make_demo.sh"
    # GetOrganelle's own BLAST builds the database (a newer one writes a
    # version 5 database its BLAST 2.5.0 cannot read)
    # shellcheck disable=SC2016 # the literal text of make_demo.sh
    grep -q -e '--which-blast "${getorganelle_bin}" --which-bowtie2 "${getorganelle_bin}"' "${DEMO}/make_demo.sh"
    # shellcheck disable=SC2016 # the literal text of make_demo.sh
    grep -q -e '-S "${seed}"' "${DEMO}/make_demo.sh"
    run nf_flat -profile demo
    [[ "${output}" == *"params.getorganelle_db = '${REPO_ROOT}/assets/demo/getorganelle_db'"* ]] \
        || { echo "${output}" | grep getorganelle; return 1; }
}
