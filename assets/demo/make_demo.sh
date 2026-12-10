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
#   nupts.tsv           where the insertions are (for DEM-06)
#   samplesheet.csv     one ONT sample
#
# The data are synthetic and public: no private reads are used.
#
# Needs badread (pinned below: other versions draw different reads),
# python3 and gzip.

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

DEMO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly DEMO_DIR
readonly OUTDIR="${1:-${DEMO_DIR}}"

found="$(badread --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' || true)"
if [[ "${found}" != "${BADREAD_VERSION}" ]] ; then
    echo "make_demo.sh: badread ${BADREAD_VERSION} required (found: '${found:-none}')" >&2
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

printf '%s\n' "sample,biosample,platform,reads_1,reads_2" \
    "thaliana_demo,DEMO_SYNTHETIC,ont,ont_reads.fastq.gz," \
    > "${OUTDIR}/samplesheet.csv"

echo "demo dataset written to ${OUTDIR}"
