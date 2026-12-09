#!/usr/bin/env python3
"""Write the two IR/SSC isomers of the final plastome, each doubled
(ISO-01).

  make_isomers.py --fasta FINAL.fasta --layout LAYOUT.tsv --out OUT.fasta

A is the final plastome (LSC-IRb-SSC-IRa), B the same circle with the SSC
reversed; each is written twice end to end, so that reads across the
sequence end align whole (count_isomers.py). An IR-less plastome (empty
junctions in LAYOUT.tsv, LAY-06) has no isomers: the output is empty.
Standard library only.
"""

import argparse
import sys
from typing import Optional

from double_sequence import write_fasta
from find_inverted_repeat import read_single
from plastome_layout import reverse_complement


def read_layout(path: str) -> dict[str, str]:
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    return dict(zip(rows[0], rows[1]))


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--layout", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    try:
        _, sequence = read_single(args.fasta)
    except ValueError as error:
        print(f"make_isomers.py: {error}", file=sys.stderr)
        return 1
    layout = read_layout(args.layout)
    with open(args.out, "w") as out:
        if layout.get("jsb") and layout.get("jsa"):
            ssc_start = int(layout["jsb"]) - 1
            ssc_end = int(layout["jsa"]) - 1
            other = (sequence[:ssc_start]
                     + reverse_complement(sequence[ssc_start:ssc_end])
                     + sequence[ssc_end:])
            write_fasta(out, "A", sequence + sequence)
            write_fasta(out, "B", other + other)
    return 0


if __name__ == "__main__":
    sys.exit(main())
