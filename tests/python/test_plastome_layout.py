"""Tests for bin/plastome_layout.py (LAY-01, LAY-02, LAY-04).

The script reads one assembler's graph (GFA), one connected component at a
time, and writes the candidate plastomes: a tripartite component (IR
segment R linked at both ends to two single-copy segments, depth ratio in
[1.5, 2.5]) as the circle LSC-IRb-SSC-IRa starting in the middle of the
LSC; a single circular segment as it is (its IR is found from the
sequence, LAY-03). Components outside the length bounds, or of any other
shape, are not candidates.

Interface:
  plastome_layout.py --gfa G --assembler NAME --min-length N --max-length N
                     --fasta OUT.fasta --table OUT.tsv
Table columns: component, segments, layout (tripartite, circular, none),
lsc, ir, ssc, length, candidate (yes, no). Candidates are named
NAME:component_K, K numbering components by their smallest segment name.
"""

import random
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "plastome_layout.py"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


LSC = random_seq(3000, 1)
IR = random_seq(1000, 2)
SSC = random_seq(1000, 3)
PLASTOME = LSC + IR + SSC + rc(IR)


def segment(name: str, seq: str, depth: int) -> str:
    return f"S\t{name}\t{seq}\tdp:i:{depth}\n"


def link(a: str, sa: str, b: str, sb: str) -> str:
    return f"L\t{a}\t{sa}\t{b}\t{sb}\t0M\n"


def tripartite(lsc: str = LSC, ssc: str = SSC, ir_depth: int = 200,
               sc_depth: int = 100, flipped_links: bool = False) -> str:
    """The plastid graph: path L+ R+ S+ R- back to L+."""
    links = [link("lsc", "+", "ir", "+"), link("ir", "+", "ssc", "+"),
             link("ssc", "+", "ir", "-"), link("ir", "-", "lsc", "+")]
    if flipped_links:
        # the same links, written from the other side
        links = [link("ir", "-", "lsc", "-"), link("ssc", "-", "ir", "-"),
                 link("ir", "+", "ssc", "-"), link("lsc", "-", "ir", "+")]
    return ("H\tVN:Z:1.0\n" + segment("lsc", lsc, sc_depth)
            + segment("ir", IR, ir_depth) + segment("ssc", ssc, sc_depth)
            + "".join(links))


def run(tmp_path: Path, gfa: str, *extra: str, min_length: str = "5000",
        max_length: str = "7000") -> tuple[subprocess.CompletedProcess,
                                           dict[str, str], list[list[str]]]:
    (tmp_path / "in.gfa").write_text(gfa)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--gfa", str(tmp_path / "in.gfa"),
         "--assembler", "flye", "--min-length", min_length,
         "--max-length", max_length, "--fasta", str(tmp_path / "out.fasta"),
         "--table", str(tmp_path / "out.tsv"), *extra],
        capture_output=True, text=True)
    records: dict[str, str] = {}
    table: list[list[str]] = []
    if result.returncode == 0:
        name = ""
        for line in (tmp_path / "out.fasta").read_text().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = ""
            else:
                records[name] += line
        table = [line.split("\t") for line in
                 (tmp_path / "out.tsv").read_text().splitlines()]
    return result, records, table


def rotate(seq: str, k: int) -> str:
    return seq[k:] + seq[:k]


# ------------------------------------------------------------------ LAY-01

def test_lay01a_tripartite_graph_gives_one_candidate(tmp_path: Path) -> None:
    result, records, table = run(tmp_path, tripartite())
    assert result.returncode == 0, result.stderr
    assert list(records) == ["flye:component_1"]
    assert table[0] == ["component", "segments", "layout", "lsc", "ir",
                        "ssc", "length", "candidate"]
    assert table[1] == ["flye:component_1", "ir,lsc,ssc", "tripartite",
                        "3000", "1000", "1000", "6000", "yes"]


def test_lay01b_the_circle_is_lsc_irb_ssc_ira(tmp_path: Path) -> None:
    _, records, _ = run(tmp_path, tripartite())
    assert records["flye:component_1"] == rotate(PLASTOME, 1500)


def test_lay01c_links_written_from_the_other_side_are_the_same(
        tmp_path: Path) -> None:
    _, records, _ = run(tmp_path, tripartite(flipped_links=True))
    assert records["flye:component_1"] == rotate(PLASTOME, 1500)


def test_lay01d_the_longer_single_copy_segment_is_the_lsc(
        tmp_path: Path) -> None:
    # the segment named "ssc" is now the longer one
    long_ssc = random_seq(3000, 4)
    short_lsc = random_seq(1000, 5)
    _, records, table = run(tmp_path, tripartite(lsc=short_lsc, ssc=long_ssc))
    assert table[1][3:6] == ["3000", "1000", "1000"]
    expected = long_ssc + rc(IR) + short_lsc + IR
    assert sorted([records["flye:component_1"],
                   rc(records["flye:component_1"])]) \
        == sorted([rotate(expected, 1500), rc(rotate(expected, 1500))])


@pytest.mark.parametrize("ir_depth,shape", [(150, "tripartite"),
                                            (250, "tripartite"),
                                            (149, "none"),
                                            (251, "none"),
                                            (100, "none")])
def test_lay01e_depth_ratio_bounds_are_inclusive(
        tmp_path: Path, ir_depth: int, shape: str) -> None:
    _, _, table = run(tmp_path, tripartite(ir_depth=ir_depth))
    assert table[1][2] == shape


def test_lay01f_ratio_uses_the_mean_single_copy_depth(tmp_path: Path) -> None:
    gfa = tripartite().replace("dp:i:100\nS\tir", "dp:i:80\nS\tir")
    gfa = gfa.replace("ssc\t" + SSC + "\tdp:i:100",
                      "ssc\t" + SSC + "\tdp:i:120")
    # mean single-copy depth 100, IR 200: ratio 2.0
    _, _, table = run(tmp_path, gfa)
    assert table[1][2] == "tripartite"


def test_lay01g_float_depth_tags_are_read(tmp_path: Path) -> None:
    gfa = tripartite().replace("dp:i:", "DP:f:")
    _, _, table = run(tmp_path, gfa)
    assert table[1][2] == "tripartite"


# ------------------------------------------------------------------ LAY-02

def test_lay02a_a_circular_segment_is_a_candidate_as_it_is(
        tmp_path: Path) -> None:
    gfa = segment("c1", PLASTOME, 100) + link("c1", "+", "c1", "+")
    _, records, table = run(tmp_path, gfa)
    assert records == {"flye:component_1": PLASTOME}
    assert table[1] == ["flye:component_1", "c1", "circular", "", "", "",
                        "6000", "yes"]


def test_lay02b_a_linear_segment_is_not_a_candidate(tmp_path: Path) -> None:
    _, records, table = run(tmp_path, segment("x", PLASTOME, 100))
    assert records == {}
    assert table[1][2:] == ["none", "", "", "", "6000", "no"]


def test_lay02c_length_bounds_are_inclusive(tmp_path: Path) -> None:
    _, _, table = run(tmp_path, tripartite(), min_length="6000",
                      max_length="6000")
    assert table[1][-1] == "yes"
    _, records, table = run(tmp_path, tripartite(), min_length="6001",
                            max_length="7000")
    assert table[1][-1] == "no"
    assert records == {}
    _, _, table = run(tmp_path, tripartite(), min_length="5000",
                      max_length="5999")
    assert table[1][-1] == "no"


def test_lay02d_other_components_are_listed_and_numbered(
        tmp_path: Path) -> None:
    # a nuclear contig "a_nuc" sorts before the plastid segments
    gfa = segment("a_nuc", random_seq(500, 9), 5) + tripartite()
    _, records, table = run(tmp_path, gfa)
    assert [row[0] for row in table[1:]] == ["flye:component_1",
                                             "flye:component_2"]
    assert table[1][1:3] == ["a_nuc", "none"]
    assert table[2][1:3] == ["ir,lsc,ssc", "tripartite"]
    assert list(records) == ["flye:component_2"]


def test_lay02e_output_does_not_depend_on_line_order(tmp_path: Path) -> None:
    gfa = segment("a_nuc", random_seq(500, 9), 5) + tripartite()
    run(tmp_path, gfa)
    first = ((tmp_path / "out.fasta").read_bytes(),
             (tmp_path / "out.tsv").read_bytes())
    lines = gfa.splitlines(keepends=True)
    random.Random(3).shuffle(lines)
    run(tmp_path, "".join(lines))
    assert ((tmp_path / "out.fasta").read_bytes(),
            (tmp_path / "out.tsv").read_bytes()) == first


def test_lay02f_an_empty_graph_gives_a_header_only(tmp_path: Path) -> None:
    result, records, table = run(tmp_path, "H\tVN:Z:1.0\n")
    assert result.returncode == 0, result.stderr
    assert records == {}
    assert len(table) == 1


# ------------------------------------------------------------------ LAY-04

def test_lay04a_the_start_is_the_middle_of_the_lsc(tmp_path: Path) -> None:
    lsc = random_seq(3001, 6)
    _, records, _ = run(tmp_path, tripartite(lsc=lsc))
    circle = lsc + IR + SSC + rc(IR)
    assert records["flye:component_1"] == rotate(circle, 1500)


def test_lay04b_fasta_lines_are_60_wide(tmp_path: Path) -> None:
    run(tmp_path, tripartite())
    lines = (tmp_path / "out.fasta").read_text().splitlines()
    assert all(len(line) <= 60 for line in lines[1:])
    assert len(lines[1]) == 60
