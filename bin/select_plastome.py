#!/usr/bin/env python3
"""Select one candidate plastome per sample (ASM-02, D06).

  select_plastome.py --candidates IN.tsv --fasta IN.fasta --paf BAIT.paf
                     --plastome-size N --assemblers a,b
                     --out OUT.fasta --table OUT.tsv

Candidates (name, assembler, layout, length) are ranked by: a tripartite
layout before an IR-less one; then the higher bait coverage, the largest
fraction of one bait plastome covered by the candidate's alignments
(union of target intervals / target length; BAIT.paf is the candidates
mapped to the bait plastomes); then the length closer to
--plastome-size; then assembler order; then name. The first is written
whole; every candidate gets a row, sorted by name. Standard library only.
"""

import argparse
import sys
from fractions import Fraction
from typing import NamedTuple, Optional

from double_sequence import read_fasta, write_fasta

LAYOUTS = ("tripartite", "irless")


class Candidate(NamedTuple):
    name: str
    assembler: str
    layout: str
    length: int


def layout_rank(layout: str) -> int:
    return LAYOUTS.index(layout) if layout in LAYOUTS else len(LAYOUTS)


def union_length(intervals: list[tuple[int, int]]) -> int:
    total = 0
    end = -1
    for start, stop in sorted(intervals):
        if stop <= end:
            continue
        total += stop - max(start, end)
        end = stop
    return total


def bait_coverage(paf: str) -> dict[str, tuple[str, Fraction]]:
    """Per candidate: (best bait, covered fraction of that bait); ties go
    to the bait name first in sort order."""
    spans: dict[tuple[str, str], list[tuple[int, int]]] = {}
    lengths: dict[str, int] = {}
    with open(paf) as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            key = (fields[0], fields[5])
            lengths[fields[5]] = int(fields[6])
            spans.setdefault(key, []).append((int(fields[7]),
                                              int(fields[8])))
    best: dict[str, tuple[str, Fraction]] = {}
    for (query, bait) in sorted(spans):
        fraction = Fraction(union_length(spans[(query, bait)]),
                            lengths[bait])
        if query not in best or fraction > best[query][1]:
            best[query] = (bait, fraction)
    return best


def read_candidates(path: str) -> list[Candidate]:
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    return [Candidate(r[0], r[1], r[2], int(r[3])) for r in rows[1:]]


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--plastome-size", type=int, required=True)
    parser.add_argument("--assemblers", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--table", required=True)
    args = parser.parse_args(argv)

    candidates = read_candidates(args.candidates)
    if not candidates:
        print("select_plastome.py: no candidate", file=sys.stderr)
        return 1
    assemblers = args.assemblers.split(",")
    coverage = bait_coverage(args.paf)

    def key(c: Candidate) -> tuple[int, Fraction, int, int, str]:
        cov = coverage.get(c.name, ("", Fraction(0)))[1]
        order = (assemblers.index(c.assembler) if c.assembler in assemblers
                 else len(assemblers))
        return (layout_rank(c.layout), -cov,
                abs(c.length - args.plastome_size), order, c.name)

    chosen = min(candidates, key=key)
    with open(args.fasta) as handle:
        sequences = dict(read_fasta(handle))
    with open(args.out, "w") as out:
        write_fasta(out, chosen.name, sequences[chosen.name])
    with open(args.table, "w") as out:
        out.write("name\tassembler\tlayout\tlength\tbait\tbait_coverage\t"
                  "selected\n")
        for c in sorted(candidates, key=lambda c: c.name):
            bait, cov = coverage.get(c.name, ("", Fraction(0)))
            out.write(f"{c.name}\t{c.assembler}\t{c.layout}\t{c.length}\t"
                      f"{bait}\t{float(cov):.4f}\t"
                      f"{'yes' if c is chosen else 'no'}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
