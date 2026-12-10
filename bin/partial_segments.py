#!/usr/bin/env python3
"""Partial result of a sample with no candidate plastome (ASM-03, D08).

  partial_segments.py --gfa ASSEMBLER=GRAPH.gfa [--gfa ...]
                      --fasta OUT.fasta --table OUT.tsv

Every segment of every assembler's graph, in the order of the --gfa
arguments, then by segment name, named ASSEMBLER:SEGMENT; a segment
without sequence (`*`) is left out of the FASTA. The table has one row
per segment: segment, length, depth (the dp/DP tag, one decimal; empty
without one) and links (the number of distinct links touching the
segment). Standard library only.
"""

import argparse
import sys
from typing import Optional

from double_sequence import write_fasta
from plastome_layout import read_gfa

HEADER = ["segment", "length", "depth", "links"]


def parse_graph(value: str) -> tuple[str, str]:
    assembler, sep, path = value.partition("=")
    if not sep or not assembler or not path:
        raise argparse.ArgumentTypeError(
            f"expected ASSEMBLER=GRAPH.gfa, got '{value}'")
    return assembler, path


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--gfa", type=parse_graph, action="append",
                        required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--table", required=True)
    args = parser.parse_args(argv)

    rows = []
    with open(args.fasta, "w") as fasta:
        for assembler, path in args.gfa:
            segments, links = read_gfa(path)
            for name in sorted(segments):
                segment = segments[name]
                n_links = sum(1 for link in links
                              if any(end[0] == name for end in link))
                depth = ("" if segment.depth is None
                         else f"{float(segment.depth):.1f}")
                full = f"{assembler}:{name}"
                if segment.sequence:
                    write_fasta(fasta, full, segment.sequence)
                rows.append([full, str(len(segment.sequence)), depth,
                             str(n_links)])
    with open(args.table, "w") as table:
        table.write("\t".join(HEADER) + "\n")
        for row in rows:
            table.write("\t".join(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
