#!/usr/bin/env python3
"""Cut the uncovered ends of the NUPT_like reads (NPT-03).

  extract_flanks.py --reads READS.fastq[.gz] --classes CLASSES.tsv
                    --min-flank N --out FLANKS.fasta

For each NUPT_like read of CLASSES.tsv (classify_reads.py), each end not
covered by the plastome over at least --min-flank bases is written as
READ:left or READ:right, records sorted by name; flank_depth.py measures
their depth. A read whose length differs from the table's is an error.
Standard library only.
"""

import argparse
import gzip
import sys
from typing import Iterator, Optional, TextIO

from double_sequence import write_fasta


def read_fastq(handle: TextIO) -> Iterator[tuple[str, str]]:
    while True:
        header = handle.readline()
        if not header:
            return
        sequence = handle.readline().strip()
        handle.readline()
        handle.readline()
        yield header[1:].split()[0], sequence


def open_text(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def wanted_ends(path: str, min_flank: int) -> dict[str, tuple[int, int, int]]:
    """Read -> (length, left flank, right flank), flanks below the
    minimum set to 0."""
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    columns = rows[0]
    wanted = {}
    for values in rows[1:]:
        row = dict(zip(columns, values))
        if row["class"] != "NUPT_like":
            continue
        left = int(row["left_uncovered"])
        right = int(row["right_uncovered"])
        left = left if left >= min_flank else 0
        right = right if right >= min_flank else 0
        if left or right:
            wanted[row["read"]] = (int(row["length"]), left, right)
    return wanted


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reads", required=True)
    parser.add_argument("--classes", required=True)
    parser.add_argument("--min-flank", type=int, required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    wanted = wanted_ends(args.classes, args.min_flank)
    flanks: dict[str, str] = {}
    with open_text(args.reads) as handle:
        for name, sequence in read_fastq(handle):
            if name not in wanted:
                continue
            length, left, right = wanted[name]
            if len(sequence) != length:
                print(f"extract_flanks.py: read {name}: length "
                      f"{len(sequence)}, table says {length}",
                      file=sys.stderr)
                return 1
            if left:
                flanks[f"{name}:left"] = sequence[:left]
            if right:
                flanks[f"{name}:right"] = sequence[length - right:]
    with open(args.out, "w") as out:
        for name in sorted(flanks):
            write_fasta(out, name, flanks[name])
    return 0


if __name__ == "__main__":
    sys.exit(main())
