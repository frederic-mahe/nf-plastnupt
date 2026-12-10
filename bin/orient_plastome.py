#!/usr/bin/env python3
"""Write the plastome in the standard orientation (ORI-02..ORI-05,
LAY-06; D07, D17).

  orient_plastome.py --fasta IN.fasta [--coords IN.tsv] --hits DIAMOND.tsv
                     --sample S --ir-source graph|sequence|none
                     [--differences SYNC.tsv] --out OUT.fasta
                     --layout OUT.tsv

The circle is written LSC-IRb-SSC-IRa from JLA, the first LSC base after
IRa. Strand: the best psbA hit lies in the first half of the LSC; without
one in the LSC, the strand stays as assembled (warning). SSC: reversed
when needed so that the best ycf1 hit lies in the half of the SSC next to
IRa, else the best ndhF hit in the half next to IRb; without either, the
SSC stays as assembled (warning). An IR-less plastome starts at the 3' end
of the best psbA hit, read on the reverse strand, or stays as assembled.

Only rotation, reverse complement and the reversal of the SSC: the output
has the input's length and, as a circle, is the input or its other
isomer. --coords is the find_inverted_repeat.py table; --hits the DIAMOND
outfmt 6 table (subjects ACCESSION|gene; qstart > qend on the reverse
strand). A hit is placed by its middle base. An IR-less plastome skips
the IR step (POL-03): without --coords it is IR-less, without
--differences the layout table records 0 differences. Standard library
only.
"""

import argparse
import sys
from typing import NamedTuple, Optional

from double_sequence import write_fasta
from find_inverted_repeat import Interval, layout, read_single
from plastome_layout import reverse_complement

LAYOUT_HEADER = ["sample", "length", "lsc", "ir", "ssc", "jlb", "jsb", "jsa",
                 "jla", "ir_source", "ir_differences", "strand",
                 "ssc_marker"]


class Hit(NamedTuple):
    start: int        # 0-based, half-open, on the input
    end: int
    reverse: bool


def best_hits(path: str) -> dict[str, Hit]:
    """The best hit of each gene: highest bit score, then lowest e-value,
    then leftmost."""
    ranked: dict[str, tuple[tuple[float, float, int, int], Hit]] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            gene = f[1].rsplit("|", 1)[-1]
            qstart, qend = int(f[6]), int(f[7])
            hit = Hit(min(qstart, qend) - 1, max(qstart, qend), qstart > qend)
            key = (-float(f[11]), float(f[10]), hit.start, hit.end)
            if gene not in ranked or key < ranked[gene][0]:
                ranked[gene] = (key, hit)
    return {gene: value[1] for gene, value in ranked.items()}


def read_copies(path: str) -> Optional[tuple[Interval, Interval]]:
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    row = dict(zip(rows[0], rows[1]))
    if row["ir_source"] == "none" or not row["irb_start"]:
        return None
    irb = (int(row["irb_start"]) - 1, int(row["irb_end"]))
    ira = (int(row["ira_start"]) - 1, int(row["ira_end"]))
    return min(irb, ira), max(irb, ira)


def circular(sequence: str, start: int, length: int) -> str:
    doubled = sequence + sequence
    start %= len(sequence)
    return doubled[start:start + length]


def offset_in(hit: Hit, start: int, length: int,
              n: int) -> Optional[int]:
    """The offset of the hit's middle base in the region, if inside."""
    middle = (hit.start + hit.end - 1) // 2
    offset = (middle - start) % n
    return offset if offset < length else None


def warn(sample: str, message: str) -> None:
    print(f"orient_plastome.py: warning: {sample}: {message}",
          file=sys.stderr)


def orient_tripartite(sequence: str, copies: tuple[Interval, Interval],
                      hits: dict[str, Hit], sample: str
                      ) -> tuple[list[str], str, str]:
    """The four regions in output order, the strand and SSC markers."""
    n = len(sequence)
    lsc_start, lsc_len, irb, ira, ssc_len = layout(n, copies)
    lsc = circular(sequence, lsc_start, lsc_len)
    b = sequence[irb[0]:irb[1]]
    ssc_start = irb[1]
    ssc = circular(sequence, ssc_start, ssc_len)
    a = sequence[ira[0]:ira[1]]

    def place(gene: str, start: int, length: int) -> Optional[int]:
        return (None if gene not in hits
                else offset_in(hits[gene], start, length, n))

    psba = place("psbA", lsc_start, lsc_len)
    ycf1 = place("ycf1", ssc_start, ssc_len)
    ndhf = place("ndhF", ssc_start, ssc_len)
    strand = "psbA"
    if psba is None:
        warn(sample, "no psbA hit in the LSC, strand as assembled")
        strand = "none"
    elif psba >= lsc_len / 2:
        # the circle read on the other strand, from its LSC start
        lsc, b, ssc, a = (reverse_complement(lsc), reverse_complement(a),
                          reverse_complement(ssc), reverse_complement(b))
        ycf1 = None if ycf1 is None else ssc_len - 1 - ycf1
        ndhf = None if ndhf is None else ssc_len - 1 - ndhf
    marker = "none"
    flip = False
    if ycf1 is not None:
        marker = "ycf1"
        flip = ycf1 < ssc_len / 2
    elif ndhf is not None:
        marker = "ndhF"
        flip = ndhf >= ssc_len / 2
    else:
        warn(sample, "no ycf1 or ndhF hit in the SSC, SSC as assembled")
    if flip:
        ssc = reverse_complement(ssc)
    return [lsc, b, ssc, a], strand, marker


def orient_ir_less(sequence: str, hits: dict[str, Hit],
                   sample: str) -> tuple[str, str]:
    if "psbA" not in hits:
        warn(sample, "no psbA hit, IR-less plastome as assembled")
        return sequence, "none"
    hit = hits["psbA"]
    n = len(sequence)
    if hit.reverse:
        return circular(sequence, hit.start, n), "psbA"
    return circular(reverse_complement(sequence), n - hit.end, n), "psbA"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--coords")
    parser.add_argument("--hits", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--ir-source", required=True,
                        choices=("graph", "sequence", "none"))
    parser.add_argument("--differences")
    parser.add_argument("--out", required=True)
    parser.add_argument("--layout", required=True)
    args = parser.parse_args(argv)

    try:
        _, sequence = read_single(args.fasta)
    except ValueError as error:
        print(f"orient_plastome.py: {error}", file=sys.stderr)
        return 1
    hits = best_hits(args.hits)
    copies = None if args.coords is None else read_copies(args.coords)
    n_differences = 0
    if args.differences is not None:
        with open(args.differences) as handle:
            n_differences = sum(1 for line in handle if line.strip()) - 1
    n = len(sequence)

    if copies is None:
        out, strand = orient_ir_less(sequence, hits, args.sample)
        marker = "none"
        layout_text = "none"
        row = [args.sample, str(n), str(n), "0", "0", "", "", "", ""]
    else:
        regions, strand, marker = orient_tripartite(sequence, copies, hits,
                                                    args.sample)
        out = "".join(regions)
        lengths = [len(r) for r in regions]
        layout_text = (f"LSC:{lengths[0]},IRb:{lengths[1]},"
                       f"SSC:{lengths[2]},IRa:{lengths[3]}")
        jlb = lengths[0] + 1
        jsb = jlb + lengths[1]
        jsa = jsb + lengths[2]
        row = [args.sample, str(n), str(lengths[0]), str(lengths[1]),
               str(lengths[2]), str(jlb), str(jsb), str(jsa), "1"]

    header = (f"{args.sample} length={n} layout={layout_text} "
              f"topology=circular strand={strand} ssc={marker}")
    with open(args.out, "w") as handle:
        write_fasta(handle, header, out)
    with open(args.layout, "w") as handle:
        handle.write("\t".join(LAYOUT_HEADER) + "\n")
        handle.write("\t".join(row + [args.ir_source, str(n_differences),
                                      strand, marker]) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
