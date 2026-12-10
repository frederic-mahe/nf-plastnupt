#!/usr/bin/env python3
"""Classify reads against the plastome (CLS-02, CLS-03, CLS-04).

  classify_reads.py --paf IN.paf --min-identity X --min-aligned-fraction F
                    --nupt-min-flank N --nupt-min-plastid N --reads-in N
                    --table OUT.tsv --plastid-ids OUT.txt --counts OUT.tsv

IN.paf: the reads mapped to the plastome written twice (minimap2 -c
--secondary=no), or to its two isomers, each written twice (D21). Per
read: identity = matches / block length of the primary hit (tp:A:P) with
the most matches; that hit's target is the read's isomer; covered = the
read bases under any of its hits on that target. Classes, first match wins:
  NUPT_like     an uncovered read end >= --nupt-min-flank, and
                >= --nupt-min-plastid covered bases
  plastid       identity >= --min-identity and covered / length >=
                --min-aligned-fraction
  low_identity  the fraction passes, the identity fails
  partial       otherwise
Reads absent from the PAF are counted as unmapped (--reads-in minus the
reads classified). Outputs are sorted by read, whatever the line order.
Standard library only.
"""

import argparse
import sys
from fractions import Fraction
from typing import NamedTuple, Optional

CLASSES = ("plastid", "NUPT_like", "low_identity", "partial")
HEADER = ["read", "length", "covered_bp", "covered_fraction", "matches",
          "identity", "left_uncovered", "right_uncovered", "class"]


class Read(NamedTuple):
    name: str
    length: int
    covered: int
    matches: int
    block: int
    left: int
    right: int


class Cutoffs(NamedTuple):
    identity: Fraction
    fraction: Fraction
    flank: int
    plastid: int


def merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def summarise(paf: str) -> list[Read]:
    hits: dict[str, list[list[str]]] = {}
    with open(paf) as handle:
        for line in handle:
            if line.strip():
                fields = line.rstrip("\n").split("\t")
                hits.setdefault(fields[0], []).append(fields)
    reads = []
    for name in sorted(hits):
        lines = hits[name]
        length = int(lines[0][1])
        primary = [f for f in lines if "tp:A:P" in f[12:]] or lines
        best = max(primary, key=lambda f: (int(f[9]), -int(f[10]), f[5]))
        # Mapped to both isomers (D21): the best primary's target is the
        # read's isomer, and only its hits there cover the read.
        lines = [f for f in lines if f[5] == best[5]]
        spans = merge([(int(f[2]), int(f[3])) for f in lines])
        reads.append(Read(name, length, sum(e - s for s, e in spans),
                          int(best[9]), int(best[10]), spans[0][0],
                          length - spans[-1][1]))
    return reads


def classify(read: Read, cut: Cutoffs) -> str:
    if (max(read.left, read.right) >= cut.flank
            and read.covered >= cut.plastid):
        return "NUPT_like"
    fraction_ok = read.covered >= cut.fraction * read.length
    identity_ok = read.block > 0 and read.matches >= cut.identity * read.block
    if fraction_ok and identity_ok:
        return "plastid"
    if fraction_ok:
        return "low_identity"
    return "partial"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-identity", type=Fraction, required=True)
    parser.add_argument("--min-aligned-fraction", type=Fraction,
                        required=True)
    parser.add_argument("--nupt-min-flank", type=int, required=True)
    parser.add_argument("--nupt-min-plastid", type=int, required=True)
    parser.add_argument("--reads-in", type=int, required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--plastid-ids", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args(argv)
    cut = Cutoffs(args.min_identity, args.min_aligned_fraction,
                  args.nupt_min_flank, args.nupt_min_plastid)

    reads = summarise(args.paf)
    if len(reads) > args.reads_in:
        print(f"classify_reads.py: {len(reads)} reads in the PAF, more than "
              f"--reads-in {args.reads_in}", file=sys.stderr)
        return 1
    counts = dict.fromkeys(CLASSES, 0)
    with open(args.table, "w") as table, open(args.plastid_ids, "w") as ids:
        table.write("\t".join(HEADER) + "\n")
        for read in reads:
            label = classify(read, cut)
            counts[label] += 1
            identity = read.matches / read.block if read.block else 0.0
            table.write("\t".join([
                read.name, str(read.length), str(read.covered),
                f"{read.covered / read.length:.4f}", str(read.matches),
                f"{identity:.4f}", str(read.left), str(read.right),
                label]) + "\n")
            if label == "plastid":
                ids.write(read.name + "\n")
    with open(args.counts, "w") as out:
        out.write("class\treads\n")
        for label in CLASSES:
            out.write(f"{label}\t{counts[label]}\n")
        out.write(f"unmapped\t{args.reads_in - len(reads)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
