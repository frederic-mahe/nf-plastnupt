#!/usr/bin/env python3
"""The short path's candidate, or its partial result (SRP-06, SRP-07).

  getorganelle_candidate.py --dir DIR --min-length N --max-length N
                            --candidate OUT.fasta --partial OUT.fasta

DIR is GetOrganelle's output directory. Its first complete path (the
first record of *.complete.graph1.1.path_sequence.fasta; graph1.2 is the
other isomer) is the candidate, named getorganelle:graph1.1, when its
length lies within [--min-length, --max-length] (LAY-02's bounds).
Otherwise every path GetOrganelle wrote (complete or scaffolds, files in
name order) goes to --partial, each record named
getorganelle:KIND.GRAPH:NAME; with no path at all, --partial is empty.
Exactly one of the two outputs is written. Standard library only.
"""

import argparse
import sys
from pathlib import Path
from typing import Optional

SUFFIX = ".path_sequence.fasta"


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, list[str]]] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                records.append((line[1:].split()[0], []))
            elif line and records:
                records[-1][1].append(line)
    return [(name, "".join(parts)) for name, parts in records]


def label(path: Path) -> str:
    """KIND.GRAPH of PREFIX.KIND.GRAPH.path_sequence.fasta."""
    parts = path.name[:-len(SUFFIX)].split(".")
    return ".".join(parts[-3:]) if len(parts) >= 3 else path.name


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dir", required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--partial", required=True)
    args = parser.parse_args(argv)

    directory = Path(args.dir)
    complete = sorted(directory.glob("*.complete.graph1.1" + SUFFIX))
    if complete:
        records = read_fasta(complete[0])
        if records:
            sequence = records[0][1]
            if args.min_length <= len(sequence) <= args.max_length:
                with open(args.candidate, "w") as out:
                    out.write(f">getorganelle:graph1.1\n{sequence}\n")
                return 0
    with open(args.partial, "w") as out:
        for path in sorted(directory.glob("*" + SUFFIX)):
            for name, sequence in read_fasta(path):
                out.write(f">getorganelle:{label(path)}:{name}\n{sequence}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
