#!/usr/bin/env python3
"""Make the two IR copies of a polished plastome identical (POL-03, D16).

  sync_ir.py --fasta IN.fasta --paf SELF.paf --min-ir-length N
             --out OUT.fasta --coords OUT.tsv --differences OUT.tsv

The IR pair is found as find_inverted_repeat.py finds it (LAY-03); IRb is
the copy that follows the LSC. IRa is replaced by the reverse complement
of IRb, and the differences between the copies before the replacement are
read from the cs tag of the alignment whose target is IRb (query IRa,
reverse strand: cs runs along IRb, query bases on IRb's strand). The
sequence is not rotated.

Differences: position (1-based, on IRb), type (sub, ins, del), irb, ira.
Coordinates: the find_inverted_repeat.py table, on the output. Without
an IR the sequence goes on unchanged, with a warning. Standard library
only.
"""

import argparse
import re
import sys
from typing import Optional

from double_sequence import write_fasta
from find_inverted_repeat import (Interval, best_ir, layout, read_paf,
                                  read_single, write_coords)
from plastome_layout import reverse_complement

CS_OP = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+-][a-z]+|~[a-z]{2}[0-9]+"
                   r"[a-z]{2})")


def differences(cs: str, irb_start: int) -> list[tuple[int, str, str, str]]:
    """(1-based position on the sequence, type, IRb bases, IRa bases)."""
    rows = []
    position = irb_start
    for op in CS_OP.findall(cs):
        if op[0] == ":":
            position += int(op[1:])
        elif op[0] == "*":
            rows.append((position + 1, "sub", op[1].upper(), op[2].upper()))
            position += 1
        elif op[0] == "-":
            rows.append((position + 1, "del", op[1:].upper(), ""))
            position += len(op) - 1
        elif op[0] == "+":
            rows.append((position + 1, "ins", "", op[1:].upper()))
    return rows


def invert_cs(cs: str) -> str:
    """A reverse-strand cs string read from the other copy: the ops in
    reverse order, bases complemented, insertions and deletions swapped."""
    comp = str.maketrans("acgtn", "tgcan")
    ops = []
    for op in reversed(CS_OP.findall(cs)):
        if op[0] == "*":
            ops.append("*" + op[2].translate(comp) + op[1].translate(comp))
        elif op[0] == "+":
            ops.append("-" + op[1:].translate(comp)[::-1])
        elif op[0] == "-":
            ops.append("+" + op[1:].translate(comp)[::-1])
        else:
            ops.append(op)
    return "".join(ops)


def cs_tag(fields: list[str]) -> Optional[str]:
    for tag in fields[12:]:
        if tag.startswith("cs:Z:"):
            return tag[5:]
    return None


def cs_of(lines: list[list[str]], query: Interval,
          target: Interval) -> Optional[str]:
    """The cs string along `target` of the reverse-strand alignment of
    `query` on `target`; from the mirror alignment, inverted, when
    minimap2 gave only that one (or with other ends)."""
    for fields in lines:
        if (fields[4] == "-" and (int(fields[2]), int(fields[3])) == query
                and (int(fields[7]), int(fields[8])) == target):
            return cs_tag(fields)
    for fields in lines:
        if (fields[4] == "-" and (int(fields[2]), int(fields[3])) == target
                and (int(fields[7]), int(fields[8])) == query):
            cs = cs_tag(fields)
            return None if cs is None else invert_cs(cs)
    return None


def coordinate_fields(n: int, irb: Interval, ira: Interval) -> list[str]:
    copies: tuple[Interval, Interval] = (min(irb, ira), max(irb, ira))
    _, lsc_len, _, _, ssc_len = layout(n, copies)
    return [str(n), str(lsc_len), str(irb[1] - irb[0]), str(ssc_len),
            str(irb[0] + 1), str(irb[1]), str(ira[0] + 1), str(ira[1]),
            "sequence"]


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-ir-length", type=int, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--coords", required=True)
    parser.add_argument("--differences", required=True)
    args = parser.parse_args(argv)

    try:
        name, sequence = read_single(args.fasta)
    except ValueError as error:
        print(f"sync_ir.py: {error}", file=sys.stderr)
        return 1
    lines = read_paf(args.paf)
    copies = best_ir(lines, args.min_ir_length)
    n = len(sequence)
    rows: list[tuple[int, str, str, str]] = []
    if copies is None:
        print(f"sync_ir.py: warning: {name}: IR not found, sequence "
              "unchanged", file=sys.stderr)
        out_sequence = sequence
        fields = [str(n), str(n), "0", "0", "", "", "", "", "none"]
    else:
        _, _, irb, ira, _ = layout(n, copies)
        cs = cs_of(lines, ira, irb)
        if cs is None:
            print(f"sync_ir.py: {name}: no cs tag on the IRa -> IRb "
                  "alignment", file=sys.stderr)
            return 1
        rows = differences(cs, irb[0])
        new_ira = reverse_complement(sequence[irb[0]:irb[1]])
        out_sequence = sequence[:ira[0]] + new_ira + sequence[ira[1]:]
        delta = len(new_ira) - (ira[1] - ira[0])
        if irb[0] > ira[0]:
            irb = (irb[0] + delta, irb[1] + delta)
        ira = (ira[0], ira[0] + len(new_ira))
        fields = coordinate_fields(len(out_sequence), irb, ira)

    with open(args.out, "w") as out:
        write_fasta(out, name, out_sequence)
    write_coords(args.coords, name, fields)
    with open(args.differences, "w") as out:
        out.write("position\ttype\tirb\tira\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
