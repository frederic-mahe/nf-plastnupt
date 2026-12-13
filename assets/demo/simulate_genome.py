#!/usr/bin/env python3
"""Build the demo's references: the two plastome isomers and a
nuclear-like background carrying NUPT-like insertions (D20).

Writes, from the plastome FASTA (NC_000932.1) and a seed:

  isomers.fasta  isomer A (the RefSeq sequence) and isomer B (its SSC
                 reversed), both marked circular for badread
  nuclear.fasta  one random "nuclear" contig (36% GC) carrying three
                 insertions of plastid DNA: 3 kb from the LSC, 5 kb from
                 the SSC (reverse complement) and 8 kb across the LSC/IRb
                 junction
  nupts.tsv      where each insertion sits: nuclear start and end, plastid
                 start and end (0-based, half-open, on NC_000932.1), and
                 strand

Used by make_demo.sh (DEM-02); the reads are then simulated by badread.
Only random.Random.random() is drawn from: its stream is stable across
Python releases, unlike choice() or randrange(), so the files are
byte-identical on any Python >= 3.10 (DEM-03). Standard library only.
"""

import argparse
import random
from pathlib import Path

# NC_000932.1 (Sato et al. 1999): LSC 84,170, IR 26,264, SSC 17,780 bp;
# the sequence starts at JLA.
LSC = 84_170
IR = 26_264
SSC = 17_780

NUCLEAR_LENGTH = 1_000_000
NUCLEAR_GC = 0.36

# Plastid segments inserted into the background (0-based, half-open on
# NC_000932.1), where each goes, and whether it is reverse-complemented.
NUPTS = [
    # (name, plastid start, plastid end, nuclear position, reverse)
    ("nupt_lsc", 20_000, 23_000, 200_000, False),
    ("nupt_ssc", 115_000, 120_000, 500_000, True),
    ("nupt_jlb", 80_000, 88_000, 800_000, False),
]

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def read_fasta(path: Path) -> str:
    lines = path.read_text().splitlines()
    return "".join(line.strip() for line in lines
                   if not line.startswith(">")).upper()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def random_base(rng: random.Random, gc: float) -> str:
    x = rng.random()
    if x < gc:
        return "G" if x < gc / 2 else "C"
    return "A" if x < (1 + gc) / 2 else "T"


def wrap(sequence: str, width: int = 80) -> str:
    return "".join(sequence[i:i + width] + "\n"
                   for i in range(0, len(sequence), width))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("plastome", type=Path)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()

    plastome = read_fasta(args.plastome)
    assert len(plastome) == LSC + 2 * IR + SSC, len(plastome)
    ssc_start = LSC + IR
    isomer_b = (plastome[:ssc_start]
                + reverse_complement(plastome[ssc_start:ssc_start + SSC])
                + plastome[ssc_start + SSC:])
    with open(args.outdir / "isomers.fasta", "w") as handle:
        handle.write(">isomer_A circular=true\n" + wrap(plastome))
        handle.write(">isomer_B circular=true\n" + wrap(isomer_b))

    rng = random.Random(args.seed)
    background = "".join(random_base(rng, NUCLEAR_GC)
                         for _ in range(NUCLEAR_LENGTH))
    pieces = []
    rows = []
    previous = 0
    shift = 0
    for name, start, end, position, reverse in NUPTS:
        segment = plastome[start:end]
        if reverse:
            segment = reverse_complement(segment)
        pieces.append(background[previous:position])
        pieces.append(segment)
        nuclear_start = position + shift
        rows.append((name, nuclear_start, nuclear_start + len(segment),
                     start, end, "-" if reverse else "+"))
        shift += len(segment)
        previous = position
    pieces.append(background[previous:])
    with open(args.outdir / "nuclear.fasta", "w") as handle:
        handle.write(">nuclear\n" + wrap("".join(pieces)))
    with open(args.outdir / "nupts.tsv", "w") as handle:
        handle.write("name\tnuclear_start\tnuclear_end\tplastid_start\t"
                     "plastid_end\tstrand\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
