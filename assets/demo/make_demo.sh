#!/usr/bin/env bash
#
# Builds the demo dataset (DEM-02, D03, D20), seeded: running it again
# with the same badread gives byte-identical files (DEM-03). Run it once
# before the demo (DEM-01): the reads are not committed.
#
#   bash assets/demo/make_demo.sh            # writes into assets/demo/
#   bash assets/demo/make_demo.sh OUTDIR     # writes elsewhere (DEM-03 test)
#
# Inputs (committed):
#   NC_000932.1.fasta  Arabidopsis thaliana plastome, RefSeq, 154,478 bp,
#                      circular (D03). Fetched once with
#                      https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000932.1&rettype=fasta&retmode=text
#   simulate_genome.py the two isomers, and the nuclear-like background
#                      with its NUPT-like insertions
#
# Outputs (all committed but the reads, D20 amended):
#   ont_reads.fastq.gz  simulated ONT reads: the plastome at ~60x, half
#                       from each isomer (below --target_coverage, so
#                       subsampling keeps them all), and a 1 Mb nuclear-like
#                       background at ~5x carrying three insertions of
#                       plastid DNA (3, 5 and 8 kb: LSC, SSC, across the
#                       LSC/IRb junction)
#   ont_reads.fastq.gz.md5  their MD5 (DEM-03)
#   illumina_R1.fastq.gz, illumina_R2.fastq.gz
#                       simulated Illumina pairs (SRP-14, D28): 2 x 150 bp
#                       from the same two isomers (~50x each, ~100x of the
#                       plastome) and the same background (~5x)
#   illumina_reads.md5  their MD5
#   nupts.tsv           where the insertions are (for DEM-06)
#   samplesheet.csv     the ONT sample and the Illumina sample
#   getorganelle_db/    the GetOrganelle database the Illumina sample needs
#                       (SRP-04; plastid and mitochondrial, D29), always in assets/demo/, whatever OUTDIR;
#                       downloaded once (network), kept when present, not
#                       committed
#
# The data are synthetic and public: no private reads are used.
#
# Needs badread and wgsim (pinned below: other versions draw different
# reads), GetOrganelle's get_organelle_config.py (pinned: the database
# must match the GetOrganelle the pipeline runs), python3 and gzip.

set -euo pipefail

readonly BADREAD_VERSION="0.4.2"
readonly SEED=20261210
# --quantity is a depth over the whole reference: the two isomers make a
# 309 kb reference, so 30x of it is ~60x of the plastome (D20).
readonly PLASTID_DEPTH="30x"
readonly NUCLEAR_DEPTH="5x"
# Read lengths (mean, stdev): badread's default, so that some reads span
# the 26 kb IR with anchors (ISO-01, D20).
readonly READ_LENGTH="15000,13000"
# Read identity (mean, max, stdev of badread's beta distribution): R10.4.1
# sup-like, rather than badread's 95% default, which sits on the ONT
# plastid cut-off (0.95, CLS) and would blur plastid and NUPT-like reads.
readonly READ_IDENTITY="98,99.5,1"

# Illumina pairs (SRP-14): wgsim 0.3.1-r13 (bioconda wgsim 1.0). Its
# mutation and indel rates are set to 0, so that the reads carry no
# haplotype; base errors at 0.2 %. Pair counts: depth x reference length
# / 300 bases per pair.
readonly WGSIM_VERSION="0.3.1-r13"
readonly ILLUMINA_LENGTH=150
readonly ILLUMINA_ERROR=0.002
readonly ILLUMINA_FRAGMENT=350
readonly ILLUMINA_FRAGMENT_SD=50
readonly ILLUMINA_PLASTID_PAIRS=51500
readonly ILLUMINA_NUCLEAR_PAIRS=16700
# wgsim reads a reference as linear: each isomer gets its first bases
# appended, so that pairs cross the junction at the sequence's start.
readonly CIRCULAR_OVERLAP=600

readonly GETORGANELLE_VERSION="1.7.7.1"
readonly GETORGANELLE_DB_VERSION="0.0.1"

DEMO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly DEMO_DIR
readonly OUTDIR="${1:-${DEMO_DIR}}"

found="$(badread --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' || true)"
if [[ "${found}" != "${BADREAD_VERSION}" ]] ; then
    echo "make_demo.sh: badread ${BADREAD_VERSION} required (found: '${found:-none}')" >&2
    exit 1
fi
found="$(wgsim 2>&1 | sed -nE 's/^Version: (.*)$/\1/p' || true)"
if [[ "${found}" != "${WGSIM_VERSION}" ]] ; then
    echo "make_demo.sh: wgsim ${WGSIM_VERSION} required, bioconda wgsim=1.0 (found: '${found:-none}')" >&2
    exit 1
fi
found="$(get_organelle_config.py --version 2>&1 | grep -oE '[0-9]+(\.[0-9]+)+' | head -n 1 || true)"
if [[ "${found}" != "${GETORGANELLE_VERSION}" ]] ; then
    echo "make_demo.sh: get_organelle_config.py of GetOrganelle ${GETORGANELLE_VERSION} required (found: '${found:-none}')" >&2
    exit 1
fi

scratch="$(mktemp -d)"
readonly scratch
trap 'rm -rf "${scratch}"' EXIT
mkdir -p "${OUTDIR}"

python3 "${DEMO_DIR}/simulate_genome.py" --seed "${SEED}" \
    "${DEMO_DIR}/NC_000932.1.fasta" "${scratch}"

# Adapters off: basecalled reads come trimmed. Junk, random and chimeric
# reads stay at badread's defaults (1% each), as in a real run.
simulate() {
    local -r reference="${1}"
    local -r depth="${2}"
    local -r seed="${3}"
    badread simulate --reference "${reference}" --quantity "${depth}" \
        --length "${READ_LENGTH}" --identity "${READ_IDENTITY}" \
        --seed "${seed}" \
        --error_model nanopore2023 --qscore_model nanopore2023 \
        --start_adapter_seq "" --end_adapter_seq "" 2> /dev/null
}

simulate "${scratch}/isomers.fasta" "${PLASTID_DEPTH}" "${SEED}" > "${scratch}/plastid.fastq"
simulate "${scratch}/nuclear.fasta" "${NUCLEAR_DEPTH}" "$(( SEED + 1 ))" > "${scratch}/nuclear.fastq"

# Interleave the two read sets in a seeded order, so the file does not
# start with every plastid read; gzip -n keeps no name or timestamp.
python3 - "${scratch}/plastid.fastq" "${scratch}/nuclear.fastq" "${SEED}" \
    > "${scratch}/ont_reads.fastq" <<'PYTHON'
import random
import sys

records = []
for path in sys.argv[1:3]:
    with open(path) as handle:
        lines = handle.read().splitlines()
    records += ["\n".join(lines[i:i + 4]) for i in range(0, len(lines), 4)]
rng = random.Random(int(sys.argv[3]))
keyed = sorted((rng.random(), i) for i in range(len(records)))
sys.stdout.write("".join(records[i] + "\n" for _, i in keyed))
PYTHON
gzip -n -9 < "${scratch}/ont_reads.fastq" > "${OUTDIR}/ont_reads.fastq.gz"
# The reads are not committed (15 MB, D20 amended): their MD5 is, and a
# rebuild must give it again (DEM-03).
(cd "${OUTDIR}" && md5sum ont_reads.fastq.gz > ont_reads.fastq.gz.md5)
cp "${scratch}/nupts.tsv" "${OUTDIR}/nupts.tsv"

# ---- Illumina pairs (SRP-14) ----------------------------------------------
awk -v n="${CIRCULAR_OVERLAP}" '
    /^>/ { if (name) print name "\n" seq substr(seq, 1, n); name = $1; seq = ""; next }
    { seq = seq $0 }
    END { print name "\n" seq substr(seq, 1, n) }
' "${scratch}/isomers.fasta" > "${scratch}/isomers_linear.fasta"

pairs() {
    local -r reference="${1}"
    local -r count="${2}"
    local -r seed="${3}"
    local -r prefix="${4}"
    wgsim -e "${ILLUMINA_ERROR}" -d "${ILLUMINA_FRAGMENT}" -s "${ILLUMINA_FRAGMENT_SD}" \
        -N "${count}" -1 "${ILLUMINA_LENGTH}" -2 "${ILLUMINA_LENGTH}" \
        -r 0 -R 0 -X 0 -S "${seed}" \
        "${reference}" "${prefix}_1.fastq" "${prefix}_2.fastq" > /dev/null 2>&1
}

pairs "${scratch}/isomers_linear.fasta" "${ILLUMINA_PLASTID_PAIRS}" "$(( SEED + 2 ))" "${scratch}/ill_plastid"
pairs "${scratch}/nuclear.fasta" "${ILLUMINA_NUCLEAR_PAIRS}" "$(( SEED + 3 ))" "${scratch}/ill_nuclear"

# The pairs in one seeded order, the same in both files.
python3 - "${scratch}" "${SEED}" <<'PYTHON'
import random
import sys
from pathlib import Path

scratch = Path(sys.argv[1])


def records(path):
    lines = path.read_text().splitlines()
    return ["\n".join(lines[i:i + 4]) for i in range(0, len(lines), 4)]


mates = {}
for mate in ("1", "2"):
    mates[mate] = (records(scratch / f"ill_plastid_{mate}.fastq")
                   + records(scratch / f"ill_nuclear_{mate}.fastq"))
assert len(mates["1"]) == len(mates["2"])
rng = random.Random(int(sys.argv[2]))
keyed = sorted((rng.random(), i) for i in range(len(mates["1"])))
for mate in ("1", "2"):
    with open(scratch / f"illumina_R{mate}.fastq", "w") as out:
        out.write("".join(mates[mate][i] + "\n" for _, i in keyed))
PYTHON
for mate in 1 2 ; do
    gzip -n -9 < "${scratch}/illumina_R${mate}.fastq" > "${OUTDIR}/illumina_R${mate}.fastq.gz"
done
(cd "${OUTDIR}" && md5sum illumina_R1.fastq.gz illumina_R2.fastq.gz > illumina_reads.md5)

printf '%s\n' "sample,biosample,platform,reads_1,reads_2" \
    "thaliana_demo,DEMO_SYNTHETIC,ont,ont_reads.fastq.gz," \
    "thaliana_demo_illumina,DEMO_SYNTHETIC,illumina,illumina_R1.fastq.gz,illumina_R2.fastq.gz" \
    > "${OUTDIR}/samplesheet.csv"

# ---- GetOrganelle database (SRP-04, SRP-14) --------------------------------
readonly DB_DIR="${DEMO_DIR}/getorganelle_db"
if [[ -s "${DB_DIR}/SeedDatabase/embplant_mt.fasta" && -s "${DB_DIR}/LabelDatabase/embplant_mt.fasta" ]] ; then
    echo "GetOrganelle database kept: ${DB_DIR}"
else
    # GetOrganelle's own BLAST (2.5.0) and bowtie2, those installed with
    # get_organelle_config.py: a newer makeblastdb earlier on PATH writes
    # a version 5 database, which GetOrganelle's BLAST cannot read.
    getorganelle_bin="$(dirname "$(command -v get_organelle_config.py)")"
    readonly getorganelle_bin
    for tool in makeblastdb bowtie2-build ; do
        [[ -x "${getorganelle_bin}/${tool}" ]] || {
            echo "make_demo.sh: ${tool} not found next to get_organelle_config.py (${getorganelle_bin})" >&2
            exit 1
        }
    done
    get_organelle_config.py -a embplant_pt,embplant_mt --use-version "${GETORGANELLE_DB_VERSION}" \
        --which-blast "${getorganelle_bin}" --which-bowtie2 "${getorganelle_bin}" \
        --config-dir "${DB_DIR}" > "${scratch}/getorganelle_config.log" 2>&1 || {
        cat "${scratch}/getorganelle_config.log" >&2
        echo "make_demo.sh: the GetOrganelle database could not be built (network needed once)" >&2
        exit 1
    }
fi

echo "demo dataset written to ${OUTDIR}"
