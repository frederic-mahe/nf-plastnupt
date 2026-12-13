#!/usr/bin/env bash
#
# Rebuilds every file under tests/fixtures/ (except this script), seeded
# and deterministic: running it twice gives byte-identical files, so a
# `git status` after a rebuild shows only intended changes.
#
#   bash tests/fixtures/generate.sh
#
# Adapted from nf-mitonumt's generator (its commit 689fcbf). Fixtures stay
# tiny on purpose: a toy 6 kb "plastome" (LSC 3 kb, IRb 1 kb, SSC 1 kb,
# IRa = reverse complement of IRb) and a handful of reads per platform are
# enough to drive the samplesheet parser and the -stub-run topology. Read
# content is never assembled in M0 — only the file's existence and shape
# matter. Needs python3 (standard library).

set -euo pipefail

FIXTURES="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly FIXTURES
readonly SEED=20261209

mkdir -p "${FIXTURES}/reads" "${FIXTURES}/samplesheets"

# ---- reads: a toy plastome and reads drawn from it -------------------------
python3 - "${FIXTURES}/reads" "${SEED}" <<'PYTHON'
import sys
from pathlib import Path
import random

out = Path(sys.argv[1])
rng = random.Random(int(sys.argv[2]))


def base(at_rich: float = 0.63) -> str:
    # random() only: its stream is stable across Python releases, unlike
    # choice()/randrange(), whose implementations have changed.
    x = rng.random()
    if x < at_rich:
        return "A" if x < at_rich / 2 else "T"
    return "C" if x < (1 + at_rich) / 2 else "G"


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


lsc = "".join(base() for _ in range(3000))
irb = "".join(base() for _ in range(1000))
ssc = "".join(base() for _ in range(1000))
plastome = lsc + irb + ssc + revcomp(irb)
(out / "toy_plastome.fasta").write_text(
    ">toy_plastome circular=true lsc=1-3000 irb=3001-4000 ssc=4001-5000"
    " ira=5001-6000\n"
    + "\n".join(plastome[i:i + 70] for i in range(0, len(plastome), 70))
    + "\n")


def read_at(length: int) -> str:
    start = int(rng.random() * len(plastome))
    seq = (plastome + plastome)[start:start + length]   # crosses the end
    return revcomp(seq) if rng.random() < 0.5 else seq


def fastq(name: str, reads: list[str], qual: str) -> None:
    with open(out / name, "w") as handle:
        for i, seq in enumerate(reads, start=1):
            handle.write(f"@{name.split('.')[0]}_{i}\n{seq}\n+\n"
                         f"{qual * len(seq)}\n")


fastq("ont.fastq", [read_at(1500) for _ in range(8)], "5")
fastq("clr.fastq", [read_at(2000) for _ in range(8)], "!")
fastq("hifi.fastq", [read_at(2500) for _ in range(8)], "I")
pairs = [read_at(300) for _ in range(8)]
fastq("ill_R1.fastq", [p[:150] for p in pairs], "F")
fastq("ill_R2.fastq", [revcomp(p)[:150] for p in pairs], "F")
PYTHON

# ---- samplesheets -----------------------------------------------------------
readonly HEADER="sample,biosample,platform,reads_1,reads_2"

write_sheet() {
    local -r name="${1}"
    shift
    printf '%s\n' "${HEADER}" "$@" > "${FIXTURES}/samplesheets/${name}"
}

# One row per platform (PLT-03), the four together plus a long+short pair
# (STB-05), and the pair alone (SS-05).
write_sheet ont.csv         "ont_s,BS_ONT,ont,../reads/ont.fastq,"
write_sheet pacbio_clr.csv  "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq,"
write_sheet pacbio_hifi.csv "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq,"
write_sheet illumina.csv \
    "ill_s,BS_ILL,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq"
write_sheet pair.csv \
    "pair_s,BS_PAIR,pacbio_hifi,../reads/hifi.fastq," \
    "pair_s,BS_PAIR,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq"
write_sheet all_platforms.csv \
    "ont_s,BS_ONT,ont,../reads/ont.fastq," \
    "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq," \
    "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq," \
    "ill_s,BS_ILL,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq" \
    "pair_s,BS_PAIR,ont,../reads/ont.fastq," \
    "pair_s,BS_PAIR,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq"
# The three long-read platforms together: an override that suits them all
# (PLT-02c; an override that does not suit a platform present is refused).
write_sheet long_reads.csv \
    "ont_s,BS_ONT,ont,../reads/ont.fastq," \
    "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq," \
    "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq,"
# An invalid sheet: one error per line, for the aggregated report (WF-03).
write_sheet invalid.csv \
    "bad name,BS1,ont,../reads/ont.fastq," \
    "s2,BS2,nanopore,../reads/ont.fastq," \
    "s3,BS3,ont,../reads/missing.fastq,"

# A placeholder GetOrganelle database (SRP-04): the two directories
# get_organelle_config.py builds, for startup validation and staging; no
# test runs GetOrganelle on it.
mkdir -p "${FIXTURES}/getorganelle_db/SeedDatabase" "${FIXTURES}/getorganelle_db/LabelDatabase"
printf 'placeholder: no real GetOrganelle database (tests/fixtures/generate.sh)\n' \
    | tee "${FIXTURES}/getorganelle_db/SeedDatabase/README" \
    > "${FIXTURES}/getorganelle_db/LabelDatabase/README"
# Each holds the plastid and mitochondrial files startup checks for (D29).
for sub in SeedDatabase LabelDatabase ; do
    for organelle in embplant_pt embplant_mt ; do
        printf '>placeholder\nN\n' > "${FIXTURES}/getorganelle_db/${sub}/${organelle}.fasta"
    done
done

echo "fixtures rebuilt under ${FIXTURES}"
