"""Tests for the shipped bait (RCR-03): assets/baits/build_baits.py and
the files it built from the committed accession list (D19).

The parsing tests run on a toy GenBank record; the file checks read the
committed assets (no network: the build itself is run by hand).
"""

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
BAITS = ROOT / "assets" / "baits"
SCRIPT = BAITS / "build_baits.py"
MARKERS = ("psbA", "ycf1", "ndhF")

sys.path.insert(0, str(BAITS))
import build_baits  # noqa: E402

TOY = """\
LOCUS       NC_000001               60 bp    DNA     circular PLN 01-JAN-2020
DEFINITION  Toyplant one chloroplast, complete genome.
ACCESSION   NC_000001
VERSION     NC_000001.1
SOURCE      chloroplast Toyplant one
  ORGANISM  Toyplant one
            Eukaryota; Viridiplantae.
FEATURES             Location/Qualifiers
     source          1..60
                     /organism="Toyplant one"
     gene            complement(1..9)
                     /gene="psbA"
     CDS             complement(1..9)
                     /gene="psbA"
                     /translation="MTA"
     CDS             20..40
                     /gene="rbcL"
                     /translation="MSPQTETKASVGF
                     KAGVK"
     CDS             join(41..45,50..55)
                     /gene="ycf1"
                     /translation="MIFKSF
                     LLGNLVSLCMKI"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
"""


def accessions() -> list[list[str]]:
    lines = (BAITS / "accessions.tsv").read_text().splitlines()
    return [line.split("\t") for line in lines]


def fasta_headers(text: str) -> list[str]:
    return [line[1:] for line in text.splitlines() if line.startswith(">")]


# ----------------------------------------------------------- the parser

def test_rcr03a_a_record_gives_accession_organism_and_sequence() -> None:
    records = build_baits.parse_genbank(TOY)
    assert len(records) == 1
    record = records[0]
    assert record.accession == "NC_000001.1"
    assert record.organism == "Toyplant one"
    assert record.sequence == "ACGT" * 15


def test_rcr03b_marker_translations_are_kept_others_dropped() -> None:
    record = build_baits.parse_genbank(TOY)[0]
    assert record.proteins == {"psbA": "MTA",
                               "ycf1": "MIFKSFLLGNLVSLCMKI"}


def test_rcr03c_two_records_in_one_text() -> None:
    second = TOY.replace("NC_000001", "NC_000002").replace(
        "Toyplant one", "Toyplant two")
    records = build_baits.parse_genbank(TOY + second)
    assert [r.accession for r in records] == ["NC_000001.1", "NC_000002.1"]


def test_rcr03d_an_organism_other_than_the_list_is_an_error() -> None:
    record = build_baits.parse_genbank(TOY)[0]
    build_baits.check_organism(record, "Toyplant one")
    with pytest.raises(ValueError, match="Toyplant two"):
        build_baits.check_organism(record, "Toyplant two")


def test_rcr03e_the_script_has_a_help() -> None:
    result = subprocess.run([sys.executable, str(SCRIPT), "--help"],
                            capture_output=True, text=True)
    assert result.returncode == 0
    assert "accessions" in result.stdout


# --------------------------------------------------- the committed files

def test_rcr03f_the_accession_list_has_its_columns_and_d19_rows() -> None:
    rows = accessions()
    assert rows[0] == ["accession", "species", "lineage", "ir"]
    names = [row[0] for row in rows[1:]]
    assert len(names) == 15
    assert len(set(names)) == 15
    # the lab's plants (D19) and no A. thaliana (the demo's species)
    for wanted in ("NC_008334.1", "NC_026678.1", "NC_035224.1"):
        assert wanted in names
    assert "NC_000932.1" not in names
    assert all(row[3] in ("yes", "no", "reduced") for row in rows[1:])


def test_rcr03g_plastomes_follow_the_list_one_record_each() -> None:
    with gzip.open(BAITS / "plastomes.fasta.gz", "rt") as handle:
        text = handle.read()
    expected = [f"{row[0]} {row[1]}" for row in accessions()[1:]]
    assert fasta_headers(text) == expected
    lengths = [len(chunk.split("\n", 1)[1].replace("\n", ""))
               for chunk in text.split(">")[1:]]
    assert all(100_000 <= n <= 200_000 for n in lengths)


def test_rcr03h_markers_are_named_accession_gene_from_the_list() -> None:
    text = (BAITS / "markers.faa").read_text()
    headers = fasta_headers(text)
    listed = [row[0] for row in accessions()[1:]]
    for header in headers:
        accession, gene = header.split("|")
        assert accession in listed
        assert gene in MARKERS
    # every plastome of the list has a psbA
    assert {h.split("|")[0] for h in headers if h.endswith("|psbA")} \
        == set(listed)
    # in list order, then marker order
    order = [(listed.index(h.split("|")[0]), MARKERS.index(h.split("|")[1]))
             for h in headers]
    assert order == sorted(order)
