#!/usr/bin/env python3
"""One summary row for a sample with a final plastome (RPT-01, D24).

  sample_summary.py --sample ID --platform P --plastome FASTA
                    [--layout T] [--nanoq T] [--classes T] [--depth T]
                    [--junctions T] [--candidates T] [--isomers T] [--gff T]
                    [--trnascan T]
                    --out OUT.tsv

Every input but the plastome is optional: a column whose input is not
given stays empty (short path, IR-less plastome, annotation skipped).
  --layout      the LAY-06 layout table (lengths, IR differences, markers)
  --nanoq       nanoq's report of the filtered reads ("Number of reads:"),
                or one per read file of an Illumina sample: their sum
  --classes     the final read-class counts (CLS-04)
  --depth       plastome_depth.py's table (RPT-03): mean, median, minimum
  --junctions   NUPT junctions (NPT-01), rows counted
  --candidates  NUPT candidates (NPT-02), rows counted
  --isomers     isomer counts (ISO-02): IRb + IRa spanning reads per isomer
  --gff         Chloë's GFF3 (ANN-01): distinct gene names per type
  --trnascan    tRNAscan-SE's table (ANN-02): hits counted
Standard library only.
"""

import argparse
import sys
from typing import Optional

COLUMNS = ["sample", "platform", "status", "length", "layout", "lsc", "ir",
           "ssc", "ir_differences", "ir_source", "strand_marker",
           "ssc_marker", "filtered_reads", "plastid_reads",
           "nupt_like_reads", "low_identity_reads", "partial_reads",
           "unmapped_reads", "mean_depth", "median_depth", "min_depth",
           "nupt_junctions", "nupt_candidates",
           "isomer_a_spanning", "isomer_b_spanning", "genes", "cds",
           "trnas", "rrnas", "trnascan_trnas"]
CLASS_COLUMNS = {"plastid": "plastid_reads", "NUPT_like": "nupt_like_reads",
                 "low_identity": "low_identity_reads",
                 "partial": "partial_reads", "unmapped": "unmapped_reads"}
GFF_COLUMNS = {"gene": "genes", "CDS": "cds", "tRNA": "trnas",
               "rRNA": "rrnas"}


def table(path: str) -> list[dict[str, str]]:
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle
                if line.strip()]
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def sequence_length(path: str) -> int:
    with open(path) as handle:
        return sum(len(line.strip()) for line in handle
                   if not line.startswith(">"))


def from_layout(path: str) -> dict[str, str]:
    row = table(path)[0]
    return {"layout": "tripartite" if row.get("jlb") else "irless",
            "lsc": row["lsc"], "ir": row["ir"], "ssc": row["ssc"],
            "ir_differences": row["ir_differences"],
            "ir_source": row["ir_source"], "strand_marker": row["strand"],
            "ssc_marker": row["ssc_marker"]}


def from_nanoq(path: str) -> dict[str, str]:
    with open(path) as handle:
        for line in handle:
            if line.startswith("Number of reads:"):
                value = line.split(":", 1)[1].strip().replace(",", "")
                return {"filtered_reads": value}
    return {}


def from_classes(path: str) -> dict[str, str]:
    return {CLASS_COLUMNS[row["class"]]: row["reads"]
            for row in table(path) if row["class"] in CLASS_COLUMNS}


def from_isomers(path: str) -> dict[str, str]:
    found = {}
    for row in table(path):
        total = int(row["irb_spanning"]) + int(row["ira_spanning"])
        found[f"isomer_{row['isomer'].lower()}_spanning"] = str(total)
    return found


def from_gff(path: str) -> dict[str, str]:
    names: dict[str, set[str]] = {kind: set() for kind in GFF_COLUMNS}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] not in names:
                continue
            attributes = dict(item.split("=", 1)
                              for item in fields[8].split(";") if "=" in item)
            names[fields[2]].add(attributes.get("gene", ""))
    return {GFF_COLUMNS[kind]: str(len(found - {""}))
            for kind, found in names.items()}


def from_trnascan(path: str) -> dict[str, str]:
    with open(path) as handle:
        lines = handle.read().splitlines()
    rules = [k for k, line in enumerate(lines) if line.startswith("--------")]
    hits = lines[rules[0] + 1:] if rules else []
    return {"trnascan_trnas": str(sum(1 for line in hits if line.strip()))}


def rows_in(path: str) -> str:
    return str(len(table(path)))


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--platform", required=True)
    parser.add_argument("--plastome", required=True)
    for name in ("layout", "classes", "depth", "junctions", "candidates",
                 "isomers", "gff", "trnascan"):
        parser.add_argument(f"--{name}")
    parser.add_argument("--nanoq", nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    row = dict.fromkeys(COLUMNS, "")
    row.update(sample=args.sample, platform=args.platform, status="ok",
               length=str(sequence_length(args.plastome)))
    if args.layout:
        row.update(from_layout(args.layout))
    if args.nanoq:
        counts = [from_nanoq(path).get("filtered_reads")
                  for path in args.nanoq]
        if all(counts):
            row["filtered_reads"] = str(sum(int(n) for n in counts))
    if args.classes:
        row.update(from_classes(args.classes))
    if args.depth:
        row.update(table(args.depth)[0])
    if args.junctions:
        row["nupt_junctions"] = rows_in(args.junctions)
    if args.candidates:
        row["nupt_candidates"] = rows_in(args.candidates)
    if args.isomers:
        row.update(from_isomers(args.isomers))
    if args.gff:
        row.update(from_gff(args.gff))
    if args.trnascan:
        row.update(from_trnascan(args.trnascan))
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        out.write("\t".join(row[c] for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
