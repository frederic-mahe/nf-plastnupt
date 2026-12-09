#!/usr/bin/env python3
"""Depth of each NUPT flank in the read set (NPT-03, D10).

  flank_depth.py --flanks FLANKS.fasta --paf READS_ON_FLANKS.paf
                 --out DEPTHS.tsv

READS_ON_FLANKS.paf: the filtered reads not classified plastid, mapped to
the flanks (extract_flanks.py). A flank's depth is the bases aligned to it
(target span) by reads other than its own, divided by its length: a
mitochondrial flank (MTPT) shows tens of times the depth of a nuclear one.
One row per flank (read, side, depth with two decimals), sorted; a flank
without hits has depth 0.00. Standard library only.
"""

import argparse
import sys
from typing import Optional

from double_sequence import read_fasta


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--flanks", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    with open(args.flanks) as handle:
        lengths = {name: len(seq) for name, seq in read_fasta(handle)}
    aligned = dict.fromkeys(lengths, 0)
    with open(args.paf) as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            flank = fields[5]
            own_read = flank.rsplit(":", 1)[0]
            if flank in aligned and fields[0] != own_read:
                aligned[flank] += int(fields[8]) - int(fields[7])

    rows = []
    for flank, length in lengths.items():
        read, side = flank.rsplit(":", 1)
        depth = aligned[flank] / length if length else 0.0
        rows.append((read, side, f"{depth:.2f}"))
    with open(args.out, "w") as out:
        out.write("read\tside\tdepth\n")
        for row in sorted(rows):
            out.write("\t".join(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
