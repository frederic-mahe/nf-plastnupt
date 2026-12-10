#!/usr/bin/env python3
"""NUPT junction reads and candidate insertion ends (NPT-01, NPT-02,
NPT-04; D09, D10).

  nupt_junctions.py --classes CLASSES.tsv --paf FINAL.paf
                    --layout LAYOUT.tsv --depths DEPTHS.tsv --min-flank N
                    --cluster-distance N --junctions OUT.tsv
                    --candidates OUT.tsv

Each uncovered end (>= --min-flank) of a NUPT_like read gives a junction:
the plastome position where the read's plastid part begins (left end) or
ends (right end), from the hit nearest that end, folded from the doubled
plastome (FINAL.paf targets it, or its two isomers A and B: only the
hits on the read's isomer count, and a position on B is given on A,
mirrored inside the SSC with the strand flipped; D21); the hit's
strand; the flank length and the read's identity (from CLASSES.tsv,
classify_reads.py); in_ir and, for
a breakpoint in IRa, its mirror position on IRb (LAYOUT.tsv, LAY-06); the
flank's depth (DEPTHS.tsv, flank_depth.py; empty when absent).

Junctions with the same strand and side whose breakpoints lie within
--cluster-distance of each other (single linkage) form a candidate:
median (low) breakpoint, reads, median (low) flank length, median flank
depth, in_ir. Reads are NUPT_like, never "nuclear": a mitochondrial
flank (MTPT) gives the same pattern, at a higher depth. Standard library
only.
"""

import argparse
import statistics
import sys
from typing import NamedTuple, Optional

J_HEADER = ["read", "side", "breakpoint", "strand", "flank_length",
            "identity", "in_ir", "ir_position", "flank_depth"]
C_HEADER = ["id", "breakpoint", "strand", "side", "reads", "flank_length",
            "flank_depth", "in_ir"]


class Junction(NamedTuple):
    read: str
    side: str
    breakpoint: int       # 1-based on the plastome
    strand: str
    flank: int
    identity: str
    in_ir: bool
    ir_position: Optional[int]
    depth: str


def read_table(path: str) -> list[dict[str, str]]:
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def read_hits(path: str) -> dict[str, list[list[str]]]:
    hits: dict[str, list[list[str]]] = {}
    with open(path) as handle:
        for line in handle:
            if line.strip():
                fields = line.rstrip("\n").split("\t")
                hits.setdefault(fields[0], []).append(fields)
    return hits


def breakpoint_of(fields: list[str], side: str) -> tuple[int, str]:
    """0-based position on the doubled plastome, and strand."""
    strand = fields[4]
    tstart, tend = int(fields[7]), int(fields[8])
    starts_here = (side == "left") == (strand == "+")
    return (tstart if starts_here else tend - 1), strand


def chosen_hits(lines: list[list[str]]) -> list[list[str]]:
    """The hits on the read's isomer: the target of its primary hit with
    the most matches, as classify_reads.py chooses it (D21)."""
    primary = [f for f in lines if "tp:A:P" in f[12:]] or lines
    best = max(primary, key=lambda f: (int(f[9]), -int(f[10]), f[5]))
    return [f for f in lines if f[5] == best[5]]


def to_isomer_a(position: int, strand: str, target: str,
                layout: dict[str, str]) -> tuple[int, str]:
    """A 0-based position (folded) on isomer B, and its strand, on isomer
    A: mirrored inside the SSC, strand flipped (D21)."""
    if target != "B" or not layout.get("jsb"):
        return position, strand
    ssc_start = int(layout["jsb"]) - 1
    ssc_end = int(layout["jsa"]) - 1
    if ssc_start <= position < ssc_end:
        return (ssc_start + ssc_end - 1 - position,
                "-" if strand == "+" else "+")
    return position, strand


def ir_mirror(position: int, layout: dict[str, str]) -> Optional[int]:
    """The IRb position of a breakpoint in an IR (itself in IRb)."""
    if not layout.get("jlb"):
        return None
    n = int(layout["length"])
    jlb, jsb, jsa = (int(layout[k]) for k in ("jlb", "jsb", "jsa"))
    if jlb <= position < jsb:
        return position
    if jsa <= position <= n:
        return jlb + (n - position)
    return None


def junctions(classes: list[dict[str, str]], hits: dict[str, list[list[str]]],
              layout: dict[str, str], depths: dict[tuple[str, str], str],
              min_flank: int) -> list[Junction]:
    n = int(layout["length"])
    found = []
    for row in classes:
        if row["class"] != "NUPT_like" or row["read"] not in hits:
            continue
        lines = chosen_hits(hits[row["read"]])
        for side, column in (("left", "left_uncovered"),
                             ("right", "right_uncovered")):
            flank = int(row[column])
            if flank < min_flank:
                continue
            if side == "left":
                nearest = min(lines, key=lambda f: (int(f[2]), int(f[3])))
            else:
                nearest = max(lines, key=lambda f: (int(f[3]), int(f[2])))
            position, strand = breakpoint_of(nearest, side)
            position, strand = to_isomer_a(position % n, strand,
                                           nearest[5], layout)
            breakpoint = position + 1
            mirror = ir_mirror(breakpoint, layout)
            found.append(Junction(row["read"], side, breakpoint, strand,
                                  flank, row["identity"], mirror is not None,
                                  mirror, depths.get((row["read"], side), "")))
    return sorted(found, key=lambda j: (j.breakpoint, j.read, j.side))


def clusters(found: list[Junction], distance: int) -> list[list[Junction]]:
    groups: dict[tuple[str, str], list[Junction]] = {}
    for junction in found:
        groups.setdefault((junction.strand, junction.side),
                          []).append(junction)
    result = []
    for members in groups.values():
        members.sort(key=lambda j: (j.breakpoint, j.read))
        current = [members[0]]
        for junction in members[1:]:
            if junction.breakpoint - current[-1].breakpoint <= distance:
                current.append(junction)
            else:
                result.append(current)
                current = [junction]
        result.append(current)
    return sorted(result, key=lambda c: (statistics.median_low(
        [j.breakpoint for j in c]), c[0].strand, c[0].side))


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--classes", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--layout", required=True)
    parser.add_argument("--depths", required=True)
    parser.add_argument("--min-flank", type=int, required=True)
    parser.add_argument("--cluster-distance", type=int, required=True)
    parser.add_argument("--junctions", required=True)
    parser.add_argument("--candidates", required=True)
    args = parser.parse_args(argv)

    layout = read_table(args.layout)[0]
    depths = {(r["read"], r["side"]): r["depth"]
              for r in read_table(args.depths)}
    found = junctions(read_table(args.classes), read_hits(args.paf), layout,
                      depths, args.min_flank)

    with open(args.junctions, "w") as out:
        out.write("\t".join(J_HEADER) + "\n")
        for j in found:
            out.write("\t".join([
                j.read, j.side, str(j.breakpoint), j.strand, str(j.flank),
                j.identity, "yes" if j.in_ir else "no",
                "" if j.ir_position is None else str(j.ir_position),
                j.depth]) + "\n")
    with open(args.candidates, "w") as out:
        out.write("\t".join(C_HEADER) + "\n")
        if found:
            for k, members in enumerate(clusters(found,
                                                 args.cluster_distance),
                                        start=1):
                known = [float(j.depth) for j in members if j.depth]
                depth = f"{statistics.median(known):.2f}" if known else ""
                out.write("\t".join([
                    f"NUPT_{k:04d}",
                    str(statistics.median_low([j.breakpoint
                                               for j in members])),
                    members[0].strand, members[0].side,
                    str(len({j.read for j in members})),
                    str(statistics.median_low([j.flank for j in members])),
                    depth,
                    "yes" if any(j.in_ir for j in members) else "no"])
                    + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
