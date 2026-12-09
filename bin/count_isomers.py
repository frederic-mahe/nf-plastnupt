#!/usr/bin/env python3
"""Count the reads that span an IR copy, per isomer (ISO-01, ISO-02).

  count_isomers.py --paf READS.paf --layout LAYOUT.tsv --min-anchor N
                   --counts OUT.tsv --reads OUT.tsv

READS.paf: the long plastid reads mapped to the doubled isomers A and B
(make_isomers.py). A read supports an isomer when one of its alignments
covers an IR copy whole plus at least --min-anchor bases on each side, on
either copy of the doubled sequence. Counts are distinct reads per isomer
and IR copy; an IR-less plastome gives zero counts. Standard library
only.
"""

import argparse
import sys
from typing import Optional

from make_isomers import read_layout

ISOMERS = ("A", "B")
COPIES = ("IRb", "IRa")


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--layout", required=True)
    parser.add_argument("--min-anchor", type=int, required=True)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--reads", required=True)
    args = parser.parse_args(argv)

    layout = read_layout(args.layout)
    supports: set[tuple[str, str, str]] = set()
    if layout.get("jlb"):
        n = int(layout["length"])
        copies = {"IRb": (int(layout["jlb"]) - 1, int(layout["jsb"]) - 1),
                  "IRa": (int(layout["jsa"]) - 1, n)}
        with open(args.paf) as handle:
            for line in handle:
                if not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                if fields[5] not in ISOMERS:
                    continue
                tstart, tend = int(fields[7]), int(fields[8])
                for name, (start, end) in copies.items():
                    for offset in (0, n):
                        if (tstart <= start + offset - args.min_anchor
                                and tend >= end + offset + args.min_anchor):
                            supports.add((fields[0], fields[5], name))

    with open(args.counts, "w") as out:
        out.write("isomer\tirb_spanning\tira_spanning\n")
        for isomer in ISOMERS:
            counts = [len({r for r, i, c in supports
                           if i == isomer and c == copy}) for copy in COPIES]
            out.write(f"{isomer}\t{counts[0]}\t{counts[1]}\n")
    with open(args.reads, "w") as out:
        out.write("read\tisomer\tcopy\n")
        for row in sorted(supports):
            out.write("\t".join(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
