#!/usr/bin/env python3
"""Write each FASTA record twice end to end, under its own name (POL-04).

Reads that cross the junction of a circular sequence then align over
their whole length to the doubled copy.

  double_sequence.py draft.fasta > draft.x2.fasta

Sequence lines are 60 characters wide; the header keeps only the record
name (the first word), so minimap2 reports the same target name. Standard
library only.
"""

import sys
from typing import Iterator, Optional, TextIO


def read_fasta(handle: TextIO) -> Iterator[tuple[str, str]]:
    name: Optional[str] = None
    chunks: list[str] = []
    for line in handle:
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks)
            fields = line[1:].split()
            name = fields[0] if fields else ""
            chunks = []
        elif line:
            if name is None:
                raise ValueError("sequence before the first FASTA header")
            chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(handle: TextIO, name: str, sequence: str) -> None:
    handle.write(f">{name}\n")
    for i in range(0, len(sequence), 60):
        handle.write(sequence[i:i + 60] + "\n")


def main(argv: Optional[list[str]] = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        print("usage: double_sequence.py <fasta>", file=sys.stderr)
        return 2
    records = 0
    try:
        with open(args[0]) as handle:
            for name, sequence in read_fasta(handle):
                if not name or not sequence:
                    raise ValueError("a FASTA record has no name or no "
                                     "sequence")
                write_fasta(sys.stdout, name, sequence + sequence)
                records += 1
    except ValueError as error:
        print(f"ERROR: {args[0]}: {error}", file=sys.stderr)
        return 1
    if records == 0:
        print(f"ERROR: {args[0]}: no FASTA record", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
