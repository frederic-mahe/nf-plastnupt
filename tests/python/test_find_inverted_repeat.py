"""Tests for bin/find_inverted_repeat.py (LAY-03, LAY-05).

The plastome is mapped to itself (minimap2 -c --cs -x asm5); the longest
reverse-strand alignment of at least --min-ir-length is the IR pair. The
longer of the two regions between the copies is the LSC. The circle is
rewritten LSC-IRb-SSC-IRa from the middle of the LSC (LAY-04), by
rotation only; with no IR, the sequence is IR-less and left as it is.

Interface:
  find_inverted_repeat.py --fasta IN.fasta --paf SELF.paf
                          --min-ir-length N --out OUT.fasta --coords OUT.tsv
Coordinates table (one row, positions 1-based on the output sequence):
name, length, lsc, ir, ssc, irb_start, irb_end, ira_start, ira_end,
ir_source (sequence, none).
"""

import random
import subprocess
import sys
from pathlib import Path

import find_inverted_repeat as fir

SCRIPT = (Path(__file__).resolve().parents[2] / "bin"
          / "find_inverted_repeat.py")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
HEADER = ["name", "length", "lsc", "ir", "ssc", "irb_start", "irb_end",
          "ira_start", "ira_end", "ir_source"]


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


LSC = random_seq(3000, 1)
IR = random_seq(1000, 2)
SSC = random_seq(1000, 3)
PLASTOME = LSC + IR + SSC + rc(IR)


def rotate(seq: str, k: int) -> str:
    return seq[k:] + seq[:k]


def hit(n: int, qs: int, qe: int, ts: int, te: int, strand: str = "-",
        matches: int = 0) -> str:
    block = qe - qs
    return (f"pt\t{n}\t{qs}\t{qe}\t{strand}\tpt\t{n}\t{ts}\t{te}\t"
            f"{matches or block}\t{block}\t60\ttp:A:P\tcs:Z::{block}\n")


def self_paf(n: int, first: tuple[int, int], second: tuple[int, int]) -> str:
    """The diagonal and the two symmetric hits of one IR pair."""
    return (hit(n, 0, n, 0, n, "+")
            + hit(n, second[0], second[1], first[0], first[1])
            + hit(n, first[0], first[1], second[0], second[1]))


def run(tmp_path: Path, seq: str, paf: str,
        min_ir: str = "1000") -> tuple[subprocess.CompletedProcess, str,
                                       list[list[str]]]:
    (tmp_path / "in.fasta").write_text(f">pt circular=true\n{seq}\n")
    (tmp_path / "self.paf").write_text(paf)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fasta"),
         "--paf", str(tmp_path / "self.paf"), "--min-ir-length", min_ir,
         "--out", str(tmp_path / "out.fasta"),
         "--coords", str(tmp_path / "coords.tsv")],
        capture_output=True, text=True)
    out = ""
    table: list[list[str]] = []
    if result.returncode == 0:
        lines = (tmp_path / "out.fasta").read_text().splitlines()
        assert lines[0] == ">pt"
        out = "".join(lines[1:])
        table = [line.split("\t") for line in
                 (tmp_path / "coords.tsv").read_text().splitlines()]
    return result, out, table


# ------------------------------------------------------------------ LAY-03

def test_lay03a_ir_inside_the_sequence(tmp_path: Path) -> None:
    seq = rotate(PLASTOME, 500)           # LSC split across the ends
    result, out, table = run(tmp_path, seq,
                             self_paf(6000, (2500, 3500), (4500, 5500)))
    assert result.returncode == 0, result.stderr
    assert out == rotate(PLASTOME, 1500)
    assert table == [HEADER, ["pt", "6000", "3000", "1000", "1000",
                              "1501", "2500", "3501", "4500", "sequence"]]


def test_lay03b_the_lsc_between_the_copies(tmp_path: Path) -> None:
    seq = rotate(PLASTOME, 4200)          # start inside the SSC
    _, out, table = run(tmp_path, seq,
                        self_paf(6000, (800, 1800), (4800, 5800)))
    assert out == rotate(PLASTOME, 1500)
    assert table[1][2:5] == ["3000", "1000", "1000"]


def test_lay03c_the_longest_reverse_hit_wins(tmp_path: Path) -> None:
    seq = rotate(PLASTOME, 500)
    paf = (self_paf(6000, (2500, 3500), (4500, 5500))
           + hit(6000, 100, 1200, 200, 1300, "+")      # a forward repeat
           + hit(6000, 10, 60, 1000, 1050))            # a short inverted one
    _, out, _ = run(tmp_path, seq, paf, min_ir="40")
    assert out == rotate(PLASTOME, 1500)


def test_lay03d_odd_lsc_start_rounds_down(tmp_path: Path) -> None:
    lsc = random_seq(3001, 6)
    plastome = lsc + IR + SSC + rc(IR)
    _, out, table = run(tmp_path, plastome,
                        self_paf(7001, (3001, 4001), (5001, 6001)))
    assert out == rotate(plastome, 1500)
    assert table[1][5] == "1502"


def test_lay03e_best_ir_helper_takes_the_longest_block() -> None:
    lines = [hit(6000, 4500, 5500, 2500, 3500).split("\t"),
             hit(6000, 10, 60, 1000, 1050).split("\t"),
             hit(6000, 0, 6000, 0, 6000, "+").split("\t")]
    assert fir.best_ir(lines, 1000) == ((2500, 3500), (4500, 5500))
    assert fir.best_ir(lines, 1001) is None


def test_lay03f_output_is_byte_identical_across_line_orders(
        tmp_path: Path) -> None:
    seq = rotate(PLASTOME, 500)
    lines = self_paf(6000, (2500, 3500), (4500, 5500)).splitlines(True)
    run(tmp_path, seq, "".join(lines))
    first = ((tmp_path / "out.fasta").read_bytes(),
             (tmp_path / "coords.tsv").read_bytes())
    run(tmp_path, seq, "".join(reversed(lines)))
    assert ((tmp_path / "out.fasta").read_bytes(),
            (tmp_path / "coords.tsv").read_bytes()) == first


def test_lay03g_several_records_are_an_error(tmp_path: Path) -> None:
    (tmp_path / "in.fasta").write_text(">a\nACGT\n>b\nACGT\n")
    (tmp_path / "self.paf").write_text("")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fasta"),
         "--paf", str(tmp_path / "self.paf"), "--min-ir-length", "10",
         "--out", str(tmp_path / "o.fa"), "--coords", str(tmp_path / "c")],
        capture_output=True, text=True)
    assert result.returncode != 0
    assert "one sequence" in result.stderr


# ------------------------------------------------------------------ LAY-05

def test_lay05a_no_inverted_hit_means_ir_less(tmp_path: Path) -> None:
    seq = random_seq(5000, 8)
    result, out, table = run(tmp_path, seq, hit(5000, 0, 5000, 0, 5000, "+"))
    assert result.returncode == 0, result.stderr
    assert out == seq
    assert table[1] == ["pt", "5000", "5000", "0", "0", "", "", "", "",
                        "none"]


def test_lay05b_an_inverted_hit_below_the_minimum_is_ignored(
        tmp_path: Path) -> None:
    seq = rotate(PLASTOME, 500)
    paf = self_paf(6000, (2500, 3500), (4500, 5500))
    _, out, table = run(tmp_path, seq, paf, min_ir="1001")
    assert out == seq
    assert table[1][-1] == "none"
    _, _, table = run(tmp_path, seq, paf, min_ir="1000")
    assert table[1][-1] == "sequence"
