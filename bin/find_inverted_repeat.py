#!/usr/bin/env python3
"""Find the inverted repeat of a circular plastome from its
self-alignment, and write it from the middle of the LSC (LAY-03, LAY-04,
LAY-05).

  find_inverted_repeat.py --fasta IN.fasta --paf SELF.paf
                          --min-ir-length N --out OUT.fasta
                          --coords OUT.tsv

SELF.paf is the sequence mapped to itself (minimap2 -c --cs -x asm5).
The longest reverse-strand alignment (block length) of at least
--min-ir-length is the IR pair; ties go to the smaller start. Of the two
regions between the copies, the longer is the LSC and the other the SSC;
IRb is the copy that follows the LSC. The output is the input rotated so
that it starts in the middle of the LSC (LSC-IRb-SSC-IRa, no reverse
complement). Without an IR the sequence is IR-less and written unchanged.

Coordinates (one row; 1-based, inclusive, on the output): name, length,
lsc, ir, ssc, irb_start, irb_end, ira_start, ira_end, ir_source
(sequence, none). Standard library only.
"""

import argparse
import sys
from typing import Optional

from double_sequence import read_fasta, write_fasta

COORDS_HEADER = ["name", "length", "lsc", "ir", "ssc", "irb_start",
                 "irb_end", "ira_start", "ira_end", "ir_source"]

Interval = tuple[int, int]


def read_paf(path: str) -> list[list[str]]:
    with open(path) as handle:
        return [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]


def best_ir(lines: list[list[str]],
            min_length: int) -> Optional[tuple[Interval, Interval]]:
    """The two copies (0-based, half-open, sorted by start) of the
    longest reverse-strand self-alignment, or None."""
    best: Optional[tuple[int, Interval, Interval]] = None
    for fields in lines:
        if fields[4] != "-" or fields[0] != fields[5]:
            continue
        block = int(fields[10])
        if block < min_length:
            continue
        query = (int(fields[2]), int(fields[3]))
        target = (int(fields[7]), int(fields[8]))
        first, second = sorted((query, target))
        key = (-block, first, second)
        if best is None or key < (-best[0], best[1], best[2]):
            best = (block, first, second)
    if best is None:
        return None
    return best[1], best[2]


def layout(length: int, copies: tuple[Interval, Interval]
           ) -> tuple[int, int, Interval, Interval, int]:
    """(LSC start, LSC length, IRb, IRa, SSC length) on the input, for
    copies sorted by start; IRb is the copy after the LSC."""
    first, second = copies
    between = second[0] - first[1]
    around = length - second[1] + first[0]
    if between >= around:
        return first[1], between, second, first, around
    return second[1], around, first, second, between


def rotate(sequence: str, start: int) -> str:
    start %= len(sequence)
    return sequence[start:] + sequence[:start]


def arrange(sequence: str, copies: Optional[tuple[Interval, Interval]]
            ) -> tuple[str, list[str]]:
    """The output sequence and the coordinate fields after `name`."""
    n = len(sequence)
    if copies is None:
        return sequence, [str(n), str(n), "0", "0", "", "", "", "", "none"]
    lsc_start, lsc_len, irb, ira, ssc_len = layout(n, copies)
    shift = lsc_start + lsc_len // 2

    def moved(iv: Interval) -> tuple[str, str]:
        start = (iv[0] - shift) % n
        return str(start + 1), str(start + iv[1] - iv[0])

    return rotate(sequence, shift), [
        str(n), str(lsc_len), str(irb[1] - irb[0]), str(ssc_len),
        *moved(irb), *moved(ira), "sequence"]


def write_coords(path: str, name: str, fields: list[str]) -> None:
    with open(path, "w") as out:
        out.write("\t".join(COORDS_HEADER) + "\n")
        out.write("\t".join([name, *fields]) + "\n")


def read_single(path: str) -> tuple[str, str]:
    with open(path) as handle:
        records = list(read_fasta(handle))
    if len(records) != 1:
        raise ValueError(f"{path}: {len(records)} records, one sequence "
                         "expected")
    name, sequence = records[0]
    return name, sequence.upper()


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-ir-length", type=int, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--coords", required=True)
    args = parser.parse_args(argv)

    try:
        name, sequence = read_single(args.fasta)
    except ValueError as error:
        print(f"find_inverted_repeat.py: {error}", file=sys.stderr)
        return 1
    copies = best_ir(read_paf(args.paf), args.min_ir_length)
    out_sequence, fields = arrange(sequence, copies)
    with open(args.out, "w") as out:
        write_fasta(out, name, out_sequence)
    write_coords(args.coords, name, fields)
    return 0


if __name__ == "__main__":
    sys.exit(main())
