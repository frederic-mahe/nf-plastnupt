#!/usr/bin/env python3
"""Build the shipped bait from the committed accession list (RCR-03, D19).

  build_baits.py [--accessions accessions.tsv]
                 [--plastomes plastomes.fasta.gz] [--markers markers.faa]

Fetches the GenBank records of assets/baits/accessions.tsv from NCBI
(E-utilities efetch), checks that each record's organism is the species
of the list, and writes, in list order:
- plastomes.fasta.gz: one record per accession, `>ACCESSION species`
  (gzip without a timestamp, so that a rebuild gives the same bytes);
- markers.faa: the psbA, ycf1 and ndhF translations of each record (the
  longest CDS of each gene, where annotated), `>ACCESSION|gene`.
Run by hand, from this directory; the tests read the committed files.
Standard library only.
"""

import argparse
import gzip
import sys
import time
import urllib.request
from pathlib import Path
from typing import NamedTuple, Optional, TextIO

MARKERS = ("psbA", "ycf1", "ndhF")
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&rettype=gbwithparts&retmode=text&id=")
HERE = Path(__file__).resolve().parent


class Record(NamedTuple):
    accession: str
    organism: str
    sequence: str
    proteins: dict[str, str]


def qualifiers(lines: list[str]) -> dict[str, str]:
    """The qualifiers of one feature (continuation lines joined)."""
    found: dict[str, str] = {}
    key = ""
    for line in lines:
        text = line[21:].rstrip()
        if text.startswith("/"):
            key, _, value = text[1:].partition("=")
            found[key] = value
        elif key:
            found[key] += text if key == "translation" else " " + text
    return {k: v.strip('"') for k, v in found.items()}


def parse_record(text: str) -> Record:
    accession = ""
    organism = ""
    sequence: list[str] = []
    features: list[tuple[str, list[str]]] = []
    section = ""
    for line in text.splitlines():
        if line.startswith("VERSION"):
            accession = line.split()[1]
        elif line.startswith("  ORGANISM"):
            organism = line[12:].strip()
        if line[:1].strip():
            section = line.split()[0]
            continue
        if section == "FEATURES":
            if line[5:6].strip():
                features.append((line[5:21].strip(), [line]))
            elif features:
                features[-1][1].append(line)
        elif section == "ORIGIN":
            sequence.extend(line.split()[1:])
    proteins: dict[str, str] = {}
    for kind, lines in features:
        if kind != "CDS":
            continue
        q = qualifiers(lines[1:])
        gene = q.get("gene", "")
        translation = q.get("translation", "")
        longest = proteins.get(gene, "")
        if gene in MARKERS and len(translation) > len(longest):
            proteins[gene] = translation
    ordered = {gene: proteins[gene] for gene in MARKERS if gene in proteins}
    return Record(accession, organism, "".join(sequence).upper(), ordered)


def parse_genbank(text: str) -> list[Record]:
    chunks = [chunk for chunk in text.split("\n//") if "LOCUS" in chunk]
    return [parse_record(chunk) for chunk in chunks]


def check_organism(record: Record, species: str) -> None:
    if record.organism != species:
        raise ValueError(f"{record.accession}: organism "
                         f"'{record.organism}', list says '{species}'")


def write_wrapped(handle: TextIO, header: str, sequence: str) -> None:
    handle.write(f">{header}\n")
    for i in range(0, len(sequence), 60):
        handle.write(sequence[i:i + 60] + "\n")


def fetch(accession: str) -> str:
    with urllib.request.urlopen(EFETCH + accession, timeout=120) as reply:
        return reply.read().decode()


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build plastomes.fasta.gz and markers.faa from the "
        "accessions list.")
    parser.add_argument("--accessions", default=str(HERE / "accessions.tsv"))
    parser.add_argument("--plastomes",
                        default=str(HERE / "plastomes.fasta.gz"))
    parser.add_argument("--markers", default=str(HERE / "markers.faa"))
    args = parser.parse_args(argv)

    with open(args.accessions) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle][1:]
    records = []
    for accession, species, *_ in rows:
        record = parse_genbank(fetch(accession))[0]
        if record.accession != accession:
            print(f"build_baits.py: asked {accession}, got "
                  f"{record.accession}", file=sys.stderr)
            return 1
        try:
            check_organism(record, species)
        except ValueError as error:
            print(f"build_baits.py: {error}", file=sys.stderr)
            return 1
        records.append((record, species))
        time.sleep(0.5)      # NCBI: at most 3 requests per second

    with open(args.plastomes, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0,
                           filename="") as packed:
            text = []
            for record, species in records:
                text.append(f">{record.accession} {species}\n")
                for i in range(0, len(record.sequence), 60):
                    text.append(record.sequence[i:i + 60] + "\n")
            packed.write("".join(text).encode())
    with open(args.markers, "w") as out:
        for record, _ in records:
            for gene, protein in record.proteins.items():
                write_wrapped(out, f"{record.accession}|{gene}", protein)
    return 0


if __name__ == "__main__":
    sys.exit(main())
