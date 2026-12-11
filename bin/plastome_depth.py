#!/usr/bin/env python3
"""Depth of the final plastome from the final mapping (RPT-03, D24).

  plastome_depth.py --paf FINAL.paf --classes CLASSES.tsv
                    --layout LAYOUT.tsv --out DEPTH.tsv

FINAL.paf maps the reads to the doubled final plastome, or to its two
doubled isomers A and B (CLS-01, D21); CLASSES.tsv is
classify_reads.py's table (CLS-04). Only the reads classified "plastid"
count, and only their hits on their isomer (the target of their primary
hit with the most matches, as classify_reads.py and nupt_junctions.py
choose it). Target positions are folded from the doubled plastome; a
position on isomer B is moved to isomer A, mirrored inside the SSC
(LAYOUT.tsv, LAY-06). A read counts at most once per position.

DEPTH.tsv: one row, mean_depth (one decimal), median_depth (the lower
middle value) and min_depth over every position of the plastome (its
length from LAYOUT.tsv). Standard library only.
"""

import argparse
import statistics
import sys
from typing import Optional

from nupt_junctions import chosen_hits, read_hits, read_table


def folded(start: int, end: int, n: int) -> list[tuple[int, int]]:
    """[start, end) on the doubled plastome, as intervals on [0, n)."""
    if end - start >= n:
        return [(0, n)]
    start, end = start % n, end % n or n
    if start < end:
        return [(start, end)]
    return [(start, n), (0, end)]


def on_isomer_a(start: int, end: int, target: str,
                layout: dict[str, str]) -> list[tuple[int, int]]:
    """[start, end) on isomer B as intervals on isomer A: the part inside
    the SSC is mirrored there (D21)."""
    if target != "B" or not layout.get("jsb"):
        return [(start, end)]
    ssc_start = int(layout["jsb"]) - 1
    ssc_end = int(layout["jsa"]) - 1
    parts = []
    if start < ssc_start:
        parts.append((start, min(end, ssc_start)))
    inner = (max(start, ssc_start), min(end, ssc_end))
    if inner[0] < inner[1]:
        parts.append((ssc_start + ssc_end - inner[1],
                      ssc_start + ssc_end - inner[0]))
    if end > ssc_end:
        parts.append((max(start, ssc_end), end))
    return parts


def merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def depths(hits: dict[str, list[list[str]]], plastid: set[str],
           layout: dict[str, str]) -> list[int]:
    n = int(layout["length"])
    change = [0] * (n + 1)
    for read in sorted(plastid & hits.keys()):
        covered: list[tuple[int, int]] = []
        for fields in chosen_hits(hits[read]):
            for start, end in folded(int(fields[7]), int(fields[8]), n):
                covered += on_isomer_a(start, end, fields[5], layout)
        for start, end in merge(covered):
            change[start] += 1
            change[end] -= 1
    found = []
    level = 0
    for step in change[:n]:
        level += step
        found.append(level)
    return found


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--classes", required=True)
    parser.add_argument("--layout", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    layout = read_table(args.layout)[0]
    plastid = {row["read"] for row in read_table(args.classes)
               if row["class"] == "plastid"}
    found = depths(read_hits(args.paf), plastid, layout)
    with open(args.out, "w") as out:
        out.write("mean_depth\tmedian_depth\tmin_depth\n")
        out.write(f"{sum(found) / len(found):.1f}\t"
                  f"{statistics.median_low(found)}\t{min(found)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
