"""Tests for bin/orient_plastome.py (ORI-02..ORI-05, LAY-06; D07, D17).

The circle is written LSC-IRb-SSC-IRa from JLA (the first LSC base after
IRa). The strand puts the best psbA hit in the first half of the LSC; the
SSC is reversed when needed so that the best ycf1 hit lies in its half
next to IRa, else the best ndhF hit in its half next to IRb. An IR-less
plastome starts at the 3' end of psbA, read on the reverse strand.

Interface:
  orient_plastome.py --fasta IN.fasta --coords IN.tsv --hits DIAMOND.tsv
                     --sample S --ir-source graph|sequence|none
                     --differences SYNC.tsv --out OUT.fasta --layout OUT.tsv
--coords is the find_inverted_repeat.py table of the input; --hits the
DIAMOND outfmt 6 table (qstart > qend on the reverse strand), subjects
named ACCESSION|gene.

Each case below builds the canonical plastome P, transforms it (rotation,
reverse complement, the other isomer), moves the coordinates and the hits
with it, and expects P back.
"""

import random
import subprocess
import sys
from pathlib import Path
from typing import Callable

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "orient_plastome.py"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
N = 6000
LAYOUT_HEADER = ["sample", "length", "lsc", "ir", "ssc", "jlb", "jsb", "jsa",
                 "jla", "ir_source", "ir_differences", "strand",
                 "ssc_marker"]


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


LSC = random_seq(3000, 1)
IR = random_seq(1000, 2)
SSC = random_seq(1000, 3)
P = LSC + IR + SSC + rc(IR)
ISOMER_B = LSC + IR + rc(SSC) + rc(IR)
REGIONS = {"lsc": (0, 3000), "irb": (3000, 4000), "ssc": (4000, 5000),
           "ira": (5000, 6000)}
# canonical marker hits: interval, strand
MARKERS = {"psbA": ((100, 1000), "-"), "ycf1": ((4600, 4950), "+"),
           "ndhF": ((4050, 4400), "-")}

Interval = tuple[int, int]
Move = Callable[[Interval, str], tuple[Interval, str]]


def rotation(k: int) -> Move:
    def move(iv: Interval, strand: str) -> tuple[Interval, str]:
        return ((iv[0] - k) % N, (iv[0] - k) % N + iv[1] - iv[0]), strand
    return move


def reverse(iv: Interval, strand: str) -> tuple[Interval, str]:
    return (N - iv[1], N - iv[0]), "+" if strand == "-" else "-"


def isomer(iv: Interval, strand: str) -> tuple[Interval, str]:
    if 4000 <= iv[0] and iv[1] <= 5000:
        return (9000 - iv[1], 9000 - iv[0]), "+" if strand == "-" else "-"
    return iv, strand


def apply(seq: str, moves: list[str], k: int) -> str:
    for m in moves:
        if m == "isomer":
            seq = seq[:4000] + rc(seq[4000:5000]) + seq[5000:]
        elif m == "reverse":
            seq = rc(seq)
    return seq[k:] + seq[:k]


def move_all(moves: list[str], k: int) -> Move:
    steps = [{"isomer": isomer, "reverse": reverse}[m] for m in moves]
    steps.append(rotation(k))

    def move(iv: Interval, strand: str) -> tuple[Interval, str]:
        for step in steps:
            iv, strand = step(iv, strand)
        return iv, strand
    return move


def coords_row(move: Move) -> str:
    """The input's coordinates: IRb is the copy that follows the LSC."""
    lsc, _ = move(REGIONS["lsc"], "+")
    copies = [move(REGIONS[r], "+")[0] for r in ("irb", "ira")]
    after = [c for c in copies if c[0] == lsc[1] % N][0]
    other = [c for c in copies if c != after][0]
    return ("name\tlength\tlsc\tir\tssc\tirb_start\tirb_end\tira_start\t"
            "ira_end\tir_source\n"
            f"pt\t{N}\t3000\t1000\t1000\t{after[0] + 1}\t{after[1]}\t"
            f"{other[0] + 1}\t{other[1]}\tsequence\n")


def hit_line(gene: str, iv: Interval, strand: str, bits: float = 500.0,
             evalue: str = "1e-100") -> str:
    start, end = iv[0] + 1, iv[1]
    if strand == "-":
        start, end = end, start
    return (f"pt\tNC_008334.1|{gene}\t90.0\t{(iv[1] - iv[0]) // 3}\t0\t0\t"
            f"{start}\t{end}\t1\t{(iv[1] - iv[0]) // 3}\t{evalue}\t{bits}\n")


def hits_for(move: Move, genes: tuple[str, ...]) -> str:
    lines = []
    for gene in genes:
        iv, strand = MARKERS[gene]
        lines.append(hit_line(gene, *move(iv, strand)))
    return "".join(lines)


def run(tmp_path: Path, seq: str, coords: str, hits: str
        ) -> tuple[subprocess.CompletedProcess, str, str, list[list[str]]]:
    (tmp_path / "in.fasta").write_text(f">pt\n{seq}\n")
    (tmp_path / "coords.tsv").write_text(coords)
    (tmp_path / "hits.tsv").write_text(hits)
    (tmp_path / "diff.tsv").write_text(
        "position\ttype\tirb\tira\n1601\tsub\tA\tC\n1701\tdel\tG\t\n")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fasta"),
         "--coords", str(tmp_path / "coords.tsv"),
         "--hits", str(tmp_path / "hits.tsv"), "--sample", "S",
         "--ir-source", "graph",
         "--differences", str(tmp_path / "diff.tsv"),
         "--out", str(tmp_path / "out.fasta"),
         "--layout", str(tmp_path / "layout.tsv")],
        capture_output=True, text=True)
    header = ""
    out = ""
    layout: list[list[str]] = []
    if result.returncode == 0:
        lines = (tmp_path / "out.fasta").read_text().splitlines()
        header, out = lines[0], "".join(lines[1:])
        layout = [line.split("\t") for line in
                  (tmp_path / "layout.tsv").read_text().splitlines()]
    return result, header, out, layout


def case(tmp_path: Path, moves: list[str], k: int,
         genes: tuple[str, ...] = ("psbA", "ycf1", "ndhF")
         ) -> tuple[subprocess.CompletedProcess, str, str, list[list[str]]]:
    move = move_all(moves, k)
    return run(tmp_path, apply(P, moves, k), coords_row(move),
               hits_for(move, genes))


# ------------------------------------------------------------------ ORI-02

def test_ori02a_a_mid_lsc_start_is_moved_to_jla(tmp_path: Path) -> None:
    result, _, out, _ = case(tmp_path, [], 1500)
    assert result.returncode == 0, result.stderr
    assert out == P


def test_ori02b_the_reverse_strand_is_turned_over(tmp_path: Path) -> None:
    _, _, out, _ = case(tmp_path, ["reverse"], 1500)
    assert out == P


def test_ori02c_the_other_isomer_is_turned_by_ycf1(tmp_path: Path) -> None:
    _, _, out, _ = case(tmp_path, ["isomer"], 1500)
    assert out == P


def test_ori02d_reverse_strand_and_other_isomer(tmp_path: Path) -> None:
    _, _, out, _ = case(tmp_path, ["isomer", "reverse"], 4500)
    assert out == P


def test_ori02e_without_ycf1_ndhF_decides(tmp_path: Path) -> None:
    _, header, out, _ = case(tmp_path, ["isomer"], 1500,
                             genes=("psbA", "ndhF"))
    assert out == P
    assert header.endswith(" ssc=ndhF")


def test_ori02f_without_either_the_ssc_stays_with_a_warning(
        tmp_path: Path) -> None:
    result, header, out, _ = case(tmp_path, ["isomer"], 1500,
                                  genes=("psbA",))
    assert out == ISOMER_B
    assert header.endswith(" ssc=none")
    assert "S" in result.stderr and "warning" in result.stderr.lower()


def test_ori02g_the_best_hit_of_a_gene_decides(tmp_path: Path) -> None:
    move = move_all([], 1500)
    hits = hits_for(move, ("psbA", "ycf1"))
    # a weaker psbA hit in the second half of the LSC, a weaker ycf1 one
    # next to IRb
    hits += hit_line("psbA", *move((2500, 2900), "+"), bits=100.0)
    hits += hit_line("ycf1", *move((4050, 4300), "-"), bits=100.0)
    _, _, out, _ = run(tmp_path, apply(P, [], 1500), coords_row(move), hits)
    assert out == P


def test_ori02h_hit_order_does_not_matter(tmp_path: Path) -> None:
    move = move_all(["reverse"], 700)
    lines = hits_for(move, ("psbA", "ycf1", "ndhF")).splitlines(True)
    seq = apply(P, ["reverse"], 700)
    run(tmp_path, seq, coords_row(move), "".join(lines))
    first = (tmp_path / "out.fasta").read_bytes()
    run(tmp_path, seq, coords_row(move), "".join(reversed(lines)))
    assert (tmp_path / "out.fasta").read_bytes() == first


# ------------------------------------------------------------------ ORI-03

def test_ori03a_without_psba_the_strand_stays_with_a_warning(
        tmp_path: Path) -> None:
    result, header, out, _ = case(tmp_path, ["reverse"], 1500,
                                  genes=("ycf1",))
    # JLA in the input's direction, SSC turned by ycf1
    assert out == rc(LSC) + IR + SSC + rc(IR)
    assert " strand=none " in header
    assert "warning" in result.stderr.lower()


def test_ori03b_an_ir_less_plastome_starts_at_psba_3_end(
        tmp_path: Path) -> None:
    q = random_seq(5000, 11)
    coords = ("name\tlength\tlsc\tir\tssc\tirb_start\tirb_end\tira_start\t"
              "ira_end\tir_source\npt\t5000\t5000\t0\t0\t\t\t\t\tnone\n")
    psba = hit_line("psbA", (2000, 2900), "+")
    result, header, out, layout = run(tmp_path, q, coords, psba)
    assert result.returncode == 0, result.stderr
    reverse_q = rc(q)
    assert out == reverse_q[2100:] + reverse_q[:2100]
    assert header == ">S length=5000 layout=none topology=circular " \
        "strand=psbA ssc=none"
    assert layout[1][:5] == ["S", "5000", "5000", "0", "0"]
    assert layout[1][5:9] == ["", "", "", ""]


def test_ori03c_an_ir_less_plastome_without_psba_stays(
        tmp_path: Path) -> None:
    q = random_seq(5000, 12)
    coords = ("name\tlength\tlsc\tir\tssc\tirb_start\tirb_end\tira_start\t"
              "ira_end\tir_source\npt\t5000\t5000\t0\t0\t\t\t\t\tnone\n")
    _, _, out, _ = run(tmp_path, q, coords, "")
    assert out == q


# ------------------------------------------------------------------ ORI-04

def test_ori04a_length_and_circle_are_kept(tmp_path: Path) -> None:
    # starts inside the LSC, so that no IR copy crosses the sequence end
    for moves, k in ([], 2999), (["reverse"], 3001), (["isomer"], 1):
        _, _, out, _ = case(tmp_path, moves, k, genes=("ycf1",))
        assert len(out) == N
        # every input is a transform of P: the output, as a circle, is
        # P or its other isomer, on either strand
        doubled = out + out
        assert any(circle in doubled
                   for circle in (P, rc(P), ISOMER_B, rc(ISOMER_B)))


# ------------------------------------------------------------------ ORI-05

def test_ori05a_the_header_records_layout_and_markers(tmp_path: Path) -> None:
    _, header, _, _ = case(tmp_path, ["reverse"], 1500)
    assert header == (">S length=6000 layout=LSC:3000,IRb:1000,SSC:1000,"
                      "IRa:1000 topology=circular strand=psbA ssc=ycf1")


def test_ori05b_sequence_lines_are_60_wide(tmp_path: Path) -> None:
    case(tmp_path, [], 1500)
    lines = (tmp_path / "out.fasta").read_text().splitlines()[1:]
    assert all(len(line) == 60 for line in lines)


# ------------------------------------------------------------------ LAY-06

def test_lay06a_the_layout_table_of_the_final_plastome(
        tmp_path: Path) -> None:
    _, _, _, layout = case(tmp_path, ["isomer", "reverse"], 1500)
    assert layout == [LAYOUT_HEADER,
                      ["S", "6000", "3000", "1000", "1000", "3001", "4001",
                       "5001", "1", "graph", "2", "psbA", "ycf1"]]
