#!/usr/bin/env python3
"""GenBank file of a final plastome from Chloë's GFF3 (ANN-03, D23).

  gff_to_genbank.py --fasta PLASTOME.fa --gff CHLOE.gff --date DD-MMM-YYYY
                    --out OUT.gbk

LOCUS named after the sequence (first word of the FASTA header), its
length, circular, PLN and --date (GenBank's fixed columns); a source
feature; the GFF3 features of type
gene, CDS, tRNA, rRNA, intron and repeat_region. The lines sharing a type
and an ID are one feature, its parts in transcript order: joined in
ascending order (inside complement() on the minus strand), or, for a
trans-spliced feature (parts on both strands, or not monotonic in
transcript order), in transcript order with each minus part in
complement(). A part running past the end of the circle is split at the
origin. Features sorted by start, end, then type. Standard library only.
"""

import argparse
import re
import sys
from typing import NamedTuple, Optional

TYPES = ("gene", "CDS", "tRNA", "rRNA", "intron", "repeat_region")
AMINO_ACIDS = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly",
    "H": "His", "I": "Ile", "K": "Lys", "L": "Leu", "M": "Met", "N": "Asn",
    "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val",
    "W": "Trp", "Y": "Tyr", "fM": "fMet",
}
RRNAS = {"rrn16": "16S", "rrn23": "23S", "rrn4.5": "4.5S", "rrn5": "5S"}
INDENT = " " * 21
WIDTH = 79


class Part(NamedTuple):
    start: int   # 1-based, inclusive
    end: int     # may exceed the sequence length (past the origin)
    strand: str


class Feature(NamedTuple):
    kind: str
    gene: str
    name: str
    parts: list[Part]


def read_fasta(path: str) -> tuple[str, str]:
    name = ""
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    raise ValueError(f"{path}: more than one sequence")
                name = line[1:].split()[0]
            else:
                chunks.append(line.strip())
    if not name:
        raise ValueError(f"{path}: no sequence")
    return name, "".join(chunks)


def read_gff(path: str, seqid: str) -> list[Feature]:
    grouped: dict[tuple[str, str], Feature] = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] != seqid:
                raise ValueError(f"{path}: feature on '{fields[0]}', "
                                 f"the plastome is '{seqid}'")
            if fields[2] not in TYPES:
                continue
            attributes = dict(item.split("=", 1)
                              for item in fields[8].split(";") if "=" in item)
            key = (fields[2], attributes.get("ID", ""))
            part = Part(int(fields[3]), int(fields[4]), fields[6])
            if key in grouped:
                grouped[key].parts.append(part)
            else:
                grouped[key] = Feature(fields[2], attributes.get("gene", ""),
                                       attributes.get("name", ""), [part])
    return list(grouped.values())


def span(start: int, end: int, length: int) -> list[str]:
    if end <= length:
        return [f"{start}..{end}"]
    return [f"{start}..{length}", f"1..{end - length}"]


def trans_spliced(feature: Feature) -> bool:
    """Parts on both strands, or, in the GFF3's transcript order, not
    ascending (plus strand) or descending (minus strand)."""
    strands = {part.strand for part in feature.parts}
    if len(strands) > 1:
        return True
    starts = [part.start for part in feature.parts]
    if strands == {"-"}:
        starts.reverse()
    return starts != sorted(starts)


def location(feature: Feature, length: int) -> str:
    strands = {part.strand for part in feature.parts}
    if trans_spliced(feature):
        pieces = []
        for part in feature.parts:
            for piece in span(part.start, part.end, length):
                pieces.append(f"complement({piece})" if part.strand == "-"
                              else piece)
        return f"join({','.join(pieces)})"
    pieces = [piece for part in sorted(feature.parts)
              for piece in span(part.start, part.end, length)]
    text = pieces[0] if len(pieces) == 1 else f"join({','.join(pieces)})"
    return f"complement({text})" if strands == {"-"} else text


def product(feature: Feature) -> Optional[str]:
    if feature.kind == "tRNA":
        match = re.match(r"trn(fM|[A-Z])-", feature.gene)
        if match and match.group(1) in AMINO_ACIDS:
            return f"tRNA-{AMINO_ACIDS[match.group(1)]}"
    if feature.kind == "rRNA" and feature.gene in RRNAS:
        return f"{RRNAS[feature.gene]} ribosomal RNA"
    return None


def qualifiers(feature: Feature) -> list[str]:
    if feature.kind == "repeat_region":
        found = ['/rpt_type="inverted"'] if feature.gene.startswith("IR") \
            else []
        return found + [f'/note="{feature.gene}"']
    found = [f'/gene="{feature.gene}"']
    if trans_spliced(feature):
        found.append("/trans_splicing")
    number = re.search(r"\.intron\.(\d+)$", feature.name)
    if feature.kind == "intron" and number:
        found.append(f"/number={number.group(1)}")
    name = product(feature)
    if name:
        found.append(f'/product="{name}"')
    if feature.kind == "CDS":
        found.append("/transl_table=11")
    return found


def wrap_location(text: str) -> list[str]:
    """Location lines of at most WIDTH - 21 characters, cut after commas."""
    room = WIDTH - len(INDENT)
    rows = [""]
    for token in re.findall(r"[^,]+,?", text):
        if rows[-1] and len(rows[-1]) + len(token) > room:
            rows.append("")
        rows[-1] += token
    return rows


def feature_lines(kind: str, where: str, quals: list[str]) -> list[str]:
    rows = wrap_location(where)
    out = [f"     {kind:<16}{rows[0]}"]
    out += [INDENT + row for row in rows[1:]]
    out += [INDENT + qual for qual in quals]
    return out


def sort_key(feature: Feature) -> tuple[int, int, int, str]:
    return (min(p.start for p in feature.parts),
            max(p.end for p in feature.parts),
            TYPES.index(feature.kind), feature.gene)


def genbank(name: str, seq: str, found: list[Feature], date: str) -> str:
    n = len(seq)
    rows = [f"LOCUS       {name:<16} {n:>11} bp    DNA     circular PLN "
            f"{date}",
            f"DEFINITION  {name} plastome.",
            "FEATURES             Location/Qualifiers"]
    rows += feature_lines("source", f"1..{n}",
                          ['/mol_type="genomic DNA"',
                           '/organelle="plastid:chloroplast"'])
    for feature in sorted(found, key=sort_key):
        rows += feature_lines(feature.kind, location(feature, n),
                              qualifiers(feature))
    rows.append("ORIGIN")
    low = seq.lower()
    for i in range(0, n, 60):
        blocks = " ".join(low[j:j + 10] for j in range(i, min(i + 60, n), 10))
        rows.append(f"{i + 1:>9} {blocks}")
    rows.append("//")
    return "\n".join(rows) + "\n"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--date", required=True,
                        help="LOCUS date, DD-MMM-YYYY (01-JAN-2026)")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    if not re.fullmatch(r"\d\d-[A-Z]{3}-\d{4}", args.date):
        print(f"gff_to_genbank.py: --date '{args.date}' is not DD-MMM-YYYY",
              file=sys.stderr)
        return 1
    try:
        name, seq = read_fasta(args.fasta)
        found = read_gff(args.gff, name)
    except ValueError as error:
        print(f"gff_to_genbank.py: {error}", file=sys.stderr)
        return 1
    with open(args.out, "w") as out:
        out.write(genbank(name, seq, found, args.date))
    return 0


if __name__ == "__main__":
    sys.exit(main())
