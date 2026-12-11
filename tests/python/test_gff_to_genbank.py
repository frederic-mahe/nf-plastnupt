"""Tests for bin/gff_to_genbank.py (ANN-03, D23).

  gff_to_genbank.py --fasta PLASTOME.fa --gff CHLOE.gff --date DD-MMM-YYYY
                    --out OUT.gbk

The GenBank file of a final plastome, from the plastome and Chloë's GFF3.
The GFF3 lines below follow Chloë 0.1.18's output: the parts of a
multi-part feature share an ID and come in transcript order (descending
on the minus strand), a trans-spliced gene mixes strands.

Optional: with NFP_BIOPYTHON set to a python that has Biopython, the
output is also parsed by Bio.SeqIO (an independent reader).
"""

import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "gff_to_genbank.py"
N = 400
# Built in pieces: the coverage gate reads "MMM-YY..." as a spec ID.
DATE = "-".join(["10", "DEC", "2026"])
GFF_HEAD = "##gff-version 3\n##sequence-region\tS\t1\t400\n"


def sequence(n: int = N, seed: int = 3) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def line(kind: str, start: int, end: int, strand: str, fid: str,
         gene: str, name: str = "") -> str:
    name = name or gene
    return (f"S\t.\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t"
            f"locus_tag={fid};ID={fid};gene={gene};name={name}\n")


def run(tmp_path: Path, gff: str, seq: str = "",
        header: str = ">S length=400 topology=circular",
        date: str = DATE) -> tuple[subprocess.CompletedProcess, str]:
    seq = seq or sequence()
    (tmp_path / "in.fa").write_text(f"{header}\n{seq}\n")
    (tmp_path / "in.gff").write_text(GFF_HEAD + gff)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fa"),
         "--gff", str(tmp_path / "in.gff"), "--date", date,
         "--out", str(tmp_path / "out.gbk")],
        capture_output=True, text=True)
    text = ""
    if result.returncode == 0:
        text = (tmp_path / "out.gbk").read_text()
    return result, text


def features(text: str) -> list[tuple[str, str, list[str]]]:
    """(key, location, qualifier lines) of every feature but source."""
    body = text.split("FEATURES             Location/Qualifiers\n")[1]
    body = body.split("ORIGIN")[0]
    found: list[tuple[str, str, list[str]]] = []
    for row in body.splitlines():
        if row[5] != " ":
            found.append((row[5:21].strip(), row[21:], []))
        elif row[21] == "/":
            found[-1][2].append(row[21:])
        else:
            key, location, quals = found[-1]
            found[-1] = (key, location + row[21:], quals)
    return [f for f in found if f[0] != "source"]


# ------------------------------------------------------------------ ANN-03

def test_ann03a_header_and_source(tmp_path: Path) -> None:
    result, text = run(tmp_path, "")
    assert result.returncode == 0, result.stderr
    lines = text.splitlines()
    # GenBank's fixed columns: name 13-28, length 30-40, date 69-79
    assert lines[0] == ("LOCUS       S                        400 bp    "
                        f"DNA     circular PLN {DATE}")
    assert lines[1] == "DEFINITION  S plastome."
    assert "     source          1..400" in lines
    assert '                     /mol_type="genomic DNA"' in lines
    assert '                     /organelle="plastid:chloroplast"' in lines
    assert features(text) == []
    assert lines[-1] == "//"


def test_ann03b_sequence_lower_case_60_per_line(tmp_path: Path) -> None:
    seq = sequence()
    result, text = run(tmp_path, "", seq=seq)
    origin = text.split("ORIGIN\n")[1].splitlines()[:-1]
    assert origin[0] == ("        1 " + " ".join(
        seq[i:i + 10].lower() for i in range(0, 60, 10)))
    assert origin[1].startswith("       61 ")
    assert len(origin) == 7
    assert "".join("".join(row.split()[1:]) for row in origin) == \
        seq.lower()


def test_ann03c_simple_features_and_qualifiers(tmp_path: Path) -> None:
    gff = (line("gene", 10, 99, "-", "g1", "psbA")
           + line("CDS", 10, 99, "-", "c1", "psbA", "psbA.CDS")
           + line("gene", 120, 193, "+", "g2", "trnH-GUG")
           + line("tRNA", 120, 193, "+", "t2", "trnH-GUG", "trnH-GUG.tRNA")
           + line("gene", 200, 300, "+", "g3", "rrn16")
           + line("rRNA", 200, 300, "+", "r3", "rrn16", "rrn16.rRNA"))
    result, text = run(tmp_path, gff)
    assert result.returncode == 0, result.stderr
    assert features(text) == [
        ("gene", "complement(10..99)", ['/gene="psbA"']),
        ("CDS", "complement(10..99)", ['/gene="psbA"', "/transl_table=11"]),
        ("gene", "120..193", ['/gene="trnH-GUG"']),
        ("tRNA", "120..193", ['/gene="trnH-GUG"', '/product="tRNA-His"']),
        ("gene", "200..300", ['/gene="rrn16"']),
        ("rRNA", "200..300", ['/gene="rrn16"',
                              '/product="16S ribosomal RNA"']),
    ]


def test_ann03d_parts_joined_ascending_inside_complement(
        tmp_path: Path) -> None:
    # transcript order on the minus strand: the high part first
    gff = (line("tRNA", 300, 336, "-", "t1", "trnK-UUU", "trnK-UUU.tRNA")
           + line("tRNA", 10, 44, "-", "t1", "trnK-UUU", "trnK-UUU.tRNA")
           + line("intron", 45, 299, "-", "i1", "trnK-UUU",
                  "trnK-UUU.intron.1"))
    result, text = run(tmp_path, gff)
    assert features(text) == [
        ("tRNA", "complement(join(10..44,300..336))",
         ['/gene="trnK-UUU"', '/product="tRNA-Lys"']),
        ("intron", "complement(45..299)", ['/gene="trnK-UUU"', "/number=1"]),
    ]


def test_ann03e_trans_splicing_keeps_transcript_order(
        tmp_path: Path) -> None:
    gff = (line("CDS", 300, 330, "-", "c1", "rps12", "rps12.CDS")
           + line("CDS", 20, 50, "+", "c1", "rps12", "rps12.CDS")
           + line("CDS", 80, 99, "+", "c1", "rps12", "rps12.CDS"))
    result, text = run(tmp_path, gff)
    assert features(text) == [
        ("CDS", "join(complement(300..330),20..50,80..99)",
         ['/gene="rps12"', "/trans_splicing", "/transl_table=11"]),
    ]


def test_ann03e2_same_strand_out_of_order_is_trans_splicing(
        tmp_path: Path) -> None:
    # rps12's IR copy in Chloë's output: all minus, transcript order
    # 69611.. then 98562.. then 97999.. (not descending)
    gff = (line("CDS", 100, 130, "-", "c1", "rps12", "rps12.CDS")
           + line("CDS", 300, 330, "-", "c1", "rps12", "rps12.CDS")
           + line("CDS", 200, 220, "-", "c1", "rps12", "rps12.CDS"))
    result, text = run(tmp_path, gff)
    assert features(text) == [
        ("CDS", "join(complement(100..130),complement(300..330),"
                "complement(200..220))",
         ['/gene="rps12"', "/trans_splicing", "/transl_table=11"]),
    ]


def test_ann03f_a_part_past_the_end_is_split_at_the_origin(
        tmp_path: Path) -> None:
    gff = line("gene", 390, 410, "+", "g1", "ycf3")
    result, text = run(tmp_path, gff)
    assert features(text) == [("gene", "join(390..400,1..10)",
                               ['/gene="ycf3"'])]


def test_ann03g_repeat_regions_and_products(tmp_path: Path) -> None:
    gff = (line("repeat_region", 100, 150, "+", "r1", "IR-1")
           + line("tRNA", 200, 270, "+", "t1", "trnfM-CAU",
                  "trnfM-CAU.tRNA")
           + line("rRNA", 300, 320, "+", "r2", "rrn4.5", "rrn4.5.rRNA"))
    result, text = run(tmp_path, gff)
    assert features(text) == [
        ("repeat_region", "100..150", ['/rpt_type="inverted"',
                                       '/note="IR-1"']),
        ("tRNA", "200..270", ['/gene="trnfM-CAU"', '/product="tRNA-fMet"']),
        ("rRNA", "300..320", ['/gene="rrn4.5"',
                              '/product="4.5S ribosomal RNA"']),
    ]


def test_ann03h_sorted_by_start_end_then_type(tmp_path: Path) -> None:
    gff = (line("CDS", 50, 90, "+", "c1", "atpH", "atpH.CDS")
           + line("intron", 20, 40, "+", "i1", "atpF", "atpF.intron.1")
           + line("gene", 50, 90, "+", "g1", "atpH")
           + line("gene", 10, 60, "+", "g2", "atpF"))
    result, text = run(tmp_path, gff)
    assert [(k, loc) for k, loc, _ in features(text)] == [
        ("gene", "10..60"), ("intron", "20..40"),
        ("gene", "50..90"), ("CDS", "50..90")]


def test_ann03i_same_bytes_whatever_the_line_order(tmp_path: Path) -> None:
    rows = [line("gene", 10, 99, "-", "g1", "psbA"),
            line("CDS", 10, 99, "-", "c1", "psbA", "psbA.CDS"),
            line("repeat_region", 100, 150, "+", "r1", "IR-1"),
            line("gene", 120, 193, "+", "g2", "trnH-GUG")]
    first = run(tmp_path, "".join(rows))[1]
    second = run(tmp_path, "".join(reversed(rows)))[1]
    assert first == second


def test_ann03j_long_locations_wrap_at_commas(tmp_path: Path) -> None:
    parts = [(10 + 20 * k, 19 + 20 * k) for k in range(15)]
    gff = "".join(line("CDS", a, b, "+", "c1", "ndhB", "ndhB.CDS")
                  for a, b in parts)
    result, text = run(tmp_path, gff)
    assert all(len(row) <= 79 for row in text.splitlines())
    ((key, location, _),) = features(text)
    assert location == "join(" + ",".join(f"{a}..{b}" for a, b in parts) \
        + ")"


def test_ann03k_unknown_types_are_left_out(tmp_path: Path) -> None:
    gff = line("mRNA", 10, 99, "+", "m1", "psbA")
    result, text = run(tmp_path, gff)
    assert features(text) == []


def test_ann03l_a_gff_for_another_sequence_is_an_error(
        tmp_path: Path) -> None:
    result, _ = run(tmp_path, line("gene", 10, 99, "+", "g1", "psbA"),
                    header=">other")
    assert result.returncode != 0
    assert "S" in result.stderr


def test_ann03n_the_date_is_checked(tmp_path: Path) -> None:
    result, _ = run(tmp_path, "", date="2026-12-10")
    assert result.returncode != 0
    assert "DD-MMM-YYYY" in result.stderr


@pytest.mark.skipif(not os.environ.get("NFP_BIOPYTHON"),
                    reason="NFP_BIOPYTHON not set")
def test_ann03m_biopython_reads_it(tmp_path: Path) -> None:
    gff = (line("gene", 10, 99, "-", "g1", "psbA")
           + line("CDS", 300, 330, "-", "c1", "rps12", "rps12.CDS")
           + line("CDS", 20, 50, "+", "c1", "rps12", "rps12.CDS")
           + line("gene", 390, 410, "+", "g2", "ycf3"))
    result, _ = run(tmp_path, gff)
    check = subprocess.run(
        [os.environ["NFP_BIOPYTHON"], "-c",
         "import sys\nfrom Bio import SeqIO\n"
         "r = SeqIO.read(sys.argv[1], 'genbank')\n"
         "print(len(r.seq), r.annotations['topology'], len(r.features))",
         str(tmp_path / "out.gbk")],
        capture_output=True, text=True)
    assert check.returncode == 0, check.stderr
    assert check.stdout.split() == ["400", "circular", "4"]
