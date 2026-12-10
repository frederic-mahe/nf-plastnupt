#!/usr/bin/env python3
"""Lay out candidate plastomes from an assembly graph (LAY-01, LAY-02,
LAY-04).

  plastome_layout.py --gfa GRAPH.gfa --assembler NAME --min-length N
                     --max-length N --fasta OUT.fasta --table OUT.tsv

The graph is read one connected component at a time:
- tripartite: one segment R linked at both ends to two segments A and B,
  each linked only to R, with depth(R) / mean depth(A, B) in [1.5, 2.5].
  R is the IR, the longer of A and B the LSC (ties: the smaller name),
  the other the SSC. The circle LSC-IRb-SSC-IRa is written with the LSC
  on its segment's forward strand, starting in the middle of the LSC;
- circular: one segment linked to itself, written as it is (its IR is
  found from the sequence: find_inverted_repeat.py);
- anything else: none, not a candidate.
A tripartite or circular component is a candidate when its plastome length
(IR counted twice) lies within [--min-length, --max-length].

Components are numbered by their smallest segment name; candidates are
named NAME:component_K. Standard library only.
"""

import argparse
import sys
from fractions import Fraction
from typing import NamedTuple, Optional

from double_sequence import write_fasta

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# A segment end: (segment name, "S" for its start, "E" for its end).
End = tuple[str, str]


class Segment(NamedTuple):
    name: str
    sequence: str
    depth: Optional[Fraction]


class Layout(NamedTuple):
    component: str
    segments: list[str]
    shape: str            # tripartite, circular, none
    lsc: Optional[int]
    ir: Optional[int]
    ssc: Optional[int]
    length: int
    sequence: Optional[str]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def read_depth(tags: list[str]) -> Optional[Fraction]:
    for tag in tags:
        parts = tag.split(":", 2)
        if len(parts) == 3 and parts[0] in ("dp", "DP"):
            return Fraction(parts[2])
    return None


def read_gfa(path: str) -> tuple[dict[str, Segment], set[frozenset[End]]]:
    """Segments, and links as unordered pairs of segment ends: a link
    written from either side gives the same pair."""
    segments: dict[str, Segment] = {}
    links: set[frozenset[End]] = set()
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                sequence = "" if fields[2] == "*" else fields[2].upper()
                segments[fields[1]] = Segment(fields[1], sequence,
                                              read_depth(fields[3:]))
            elif fields[0] == "L" and len(fields) >= 5:
                leave: End = (fields[1], "E" if fields[2] == "+" else "S")
                enter: End = (fields[3], "S" if fields[4] == "+" else "E")
                links.add(frozenset((leave, enter)))
    return segments, links


def components(segments: dict[str, Segment],
               links: set[frozenset[End]]) -> list[list[str]]:
    parent = {name: name for name in segments}

    def find(name: str) -> str:
        while parent[name] != name:
            parent[name] = parent[parent[name]]
            name = parent[name]
        return name

    for link in links:
        names = [end[0] for end in link]
        if all(name in parent for name in names):
            a, b = find(names[0]), find(names[-1])
            if a != b:
                parent[max(a, b)] = min(a, b)
    groups: dict[str, list[str]] = {}
    for name in segments:
        groups.setdefault(find(name), []).append(name)
    return sorted((sorted(group) for group in groups.values()),
                  key=lambda group: group[0])


def partners(end: End, links: set[frozenset[End]]) -> list[End]:
    """The segment ends linked to `end` (itself for a self-loop)."""
    found = []
    for link in links:
        if end in link:
            others = [e for e in link if e != end]
            found.append(others[0] if others else end)
    return sorted(found)


def tripartite(names: list[str], segments: dict[str, Segment],
               links: set[frozenset[End]]) -> Optional[tuple[str, str, str]]:
    """(IR, LSC, SSC) when the component has the tripartite shape."""
    if len(names) != 3:
        return None
    local = [link for link in links if {e[0] for e in link} <= set(names)]
    for r in names:
        a, b = sorted(n for n in names if n != r)
        expected = {frozenset((x, y)) for x in ((r, "S"), (r, "E"))
                    for y in ((a, "S"), (a, "E"), (b, "S"), (b, "E"))}
        if not set(local) <= expected or len(local) != 4:
            continue
        ends = [e for link in local for e in link]
        if any(ends.count((n, side)) != 1 for n in (a, b)
               for side in "SE"):
            continue
        if ends.count((r, "S")) != 2 or ends.count((r, "E")) != 2:
            continue
        depths = [segments[n].depth for n in (r, a, b)]
        if any(d is None for d in depths):
            continue
        ir_depth, a_depth, b_depth = depths
        assert ir_depth is not None and a_depth is not None \
            and b_depth is not None
        mean = (a_depth + b_depth) / 2
        if mean <= 0 or not 1.5 <= ir_depth / mean <= Fraction(5, 2):
            continue
        la, lb = len(segments[a].sequence), len(segments[b].sequence)
        lsc, ssc = (a, b) if la >= lb else (b, a)
        return r, lsc, ssc
    return None


def walk(ir: str, lsc: str, ssc: str, segments: dict[str, Segment],
         links: set[frozenset[End]]) -> str:
    """LSC forward, then IRb, SSC (forward when its start is linked to
    IRb's exit), IRa; rotated to start in the middle of the LSC."""
    lsc_seq = segments[lsc].sequence
    ir_seq = segments[ir].sequence
    ssc_seq = segments[ssc].sequence
    entry = [e for e in partners((lsc, "E"), links) if e[0] == ir][0]
    irb = ir_seq if entry[1] == "S" else reverse_complement(ir_seq)
    exit_end: End = (ir, "E" if entry[1] == "S" else "S")
    ssc_ends = [e for e in partners(exit_end, links) if e[0] == ssc]
    ssc_fwd = ssc_seq if (ssc, "S") in ssc_ends \
        else reverse_complement(ssc_seq)
    circle = lsc_seq + irb + ssc_fwd + reverse_complement(irb)
    half = len(lsc_seq) // 2
    return circle[half:] + circle[:half]


def lay_out(names: list[str], label: str, segments: dict[str, Segment],
            links: set[frozenset[End]]) -> Layout:
    total = sum(len(segments[n].sequence) for n in names)
    shape = tripartite(names, segments, links)
    if shape is not None:
        ir, lsc, ssc = shape
        lengths = [len(segments[n].sequence) for n in (lsc, ir, ssc)]
        return Layout(label, names, "tripartite", lengths[0], lengths[1],
                      lengths[2], lengths[0] + 2 * lengths[1] + lengths[2],
                      walk(ir, lsc, ssc, segments, links))
    if len(names) == 1:
        name = names[0]
        ends = partners((name, "E"), links) + partners((name, "S"), links)
        if any(e[0] == name for e in ends) and segments[name].sequence:
            return Layout(label, names, "circular", None, None, None, total,
                          segments[name].sequence)
    return Layout(label, names, "none", None, None, None, total, None)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--gfa", required=True)
    parser.add_argument("--assembler", required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--table", required=True)
    args = parser.parse_args(argv)

    segments, links = read_gfa(args.gfa)
    layouts = [lay_out(names, f"{args.assembler}:component_{k}", segments,
                       links)
               for k, names in enumerate(components(segments, links),
                                         start=1)]

    def text(value: Optional[int]) -> str:
        return "" if value is None else str(value)

    with open(args.table, "w") as table, open(args.fasta, "w") as fasta:
        table.write("component\tsegments\tlayout\tlsc\tir\tssc\tlength\t"
                    "candidate\n")
        for layout in layouts:
            candidate = (layout.sequence is not None
                         and args.min_length <= layout.length
                         <= args.max_length)
            table.write("\t".join([
                layout.component, ",".join(layout.segments), layout.shape,
                text(layout.lsc), text(layout.ir), text(layout.ssc),
                str(layout.length), "yes" if candidate else "no"]) + "\n")
            if candidate and layout.sequence is not None:
                write_fasta(fasta, layout.component, layout.sequence)
    return 0


if __name__ == "__main__":
    sys.exit(main())
