#!/usr/bin/env python3
"""Recruit the reads whose bait hits pass the cut-offs (RCR-02).

  filter_bait_hits.py --paf BAIT.paf --ids OUT.txt --counts OUT.tsv
                      --reads-in N [--min-aligned-fraction 0.5]
                      [--min-identity 0.7]

A read is kept when one of its hits covers at least --min-aligned-fraction
of the read ((qend - qstart) / qlen) at --min-identity or more (matches /
alignment block length). The kept read IDs are written sorted and unique;
the count table gives the reads in (from the caller), the reads with a hit
and the reads kept. The same PAF lines in any order give the same bytes.

Adapted from nf-mitonumt's filter_bait_hits.py (its commit 7135892):
other defaults (D14), read IDs and counts as output. Standard library
only.
"""

import argparse
import sys
from fractions import Fraction
from typing import Optional, Union

Number = Union[float, Fraction]


def passes(fields: list[str], min_fraction: Number,
           min_identity: Number) -> bool:
    """True when this PAF line recruits its read."""
    qlen = int(fields[1])
    aligned = int(fields[3]) - int(fields[2])
    matches = int(fields[9])
    block = int(fields[10])
    if qlen <= 0 or block <= 0:
        return False
    # cross-multiplied with exact fractions (main), so that a cut-off
    # met exactly is met
    return aligned >= min_fraction * qlen and matches >= min_identity * block


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--ids", required=True)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--reads-in", type=int, required=True)
    parser.add_argument("--min-aligned-fraction", type=Fraction,
                        default=Fraction("0.5"))
    parser.add_argument("--min-identity", type=Fraction,
                        default=Fraction("0.7"))
    args = parser.parse_args(argv)

    hit: set[str] = set()
    kept: set[str] = set()
    with open(args.paf) as handle:
        for number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                print(f"filter_bait_hits.py: {args.paf}: line {number}: "
                      f"{len(fields)} columns, PAF has 12 or more",
                      file=sys.stderr)
                return 1
            hit.add(fields[0])
            if passes(fields, args.min_aligned_fraction, args.min_identity):
                kept.add(fields[0])

    with open(args.ids, "w") as out:
        for read in sorted(kept):
            out.write(read + "\n")
    with open(args.counts, "w") as out:
        out.write("reads_in\treads_hit\treads_kept\n")
        out.write(f"{args.reads_in}\t{len(hit)}\t{len(kept)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
