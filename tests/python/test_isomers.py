"""Tests for bin/make_isomers.py and bin/count_isomers.py (ISO-01,
ISO-02).

make_isomers.py writes the final plastome (isomer A) and the same circle
with the SSC reversed (isomer B), each doubled. count_isomers.py reads
the long plastid reads' alignments to both: a read supports an isomer
when one alignment covers an IR copy whole plus --min-anchor bases on
each side (on either copy of the doubled sequence).

Interfaces:
  make_isomers.py --fasta FINAL.fasta --layout LAYOUT.tsv --out OUT.fasta
  count_isomers.py --paf READS.paf --layout LAYOUT.tsv --min-anchor N
                   --counts OUT.tsv --reads OUT.tsv
"""

import random
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
N = 6000
LAYOUT = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t6000\t3000\t1000\t1000\t3001\t4001\t5001\t1\tgraph\t0\tpsbA\t"
          "ycf1\n")
IR_LESS = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
           "ir_differences\tstrand\tssc_marker\n"
           "S\t5000\t5000\t0\t0\t\t\t\t\tnone\t0\tpsbA\tnone\n")


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


LSC = random_seq(3000, 1)
IR = random_seq(1000, 2)
SSC = random_seq(1000, 3)
P = LSC + IR + SSC + rc(IR)


def make(tmp_path: Path, seq: str, layout: str
         ) -> tuple[subprocess.CompletedProcess, dict[str, str]]:
    (tmp_path / "final.fasta").write_text(f">S length={len(seq)}\n{seq}\n")
    (tmp_path / "layout.tsv").write_text(layout)
    result = subprocess.run(
        [sys.executable, str(BIN / "make_isomers.py"),
         "--fasta", str(tmp_path / "final.fasta"),
         "--layout", str(tmp_path / "layout.tsv"),
         "--out", str(tmp_path / "isomers.fasta")],
        capture_output=True, text=True)
    records: dict[str, str] = {}
    if result.returncode == 0:
        for chunk in (tmp_path / "isomers.fasta").read_text().split(">")[1:]:
            name, _, seq_lines = chunk.partition("\n")
            records[name] = seq_lines.replace("\n", "")
    return result, records


def paf(read: str, target: str, ts: int, te: int) -> str:
    span = te - ts
    return (f"{read}\t{span}\t0\t{span}\t+\t{target}\t{2 * N}\t{ts}\t{te}\t"
            f"{span}\t{span}\t60\ttp:A:P\n")


def count(tmp_path: Path, hits: str, layout: str = LAYOUT,
          anchor: str = "1000") -> tuple[subprocess.CompletedProcess,
                                         list[list[str]], list[list[str]]]:
    (tmp_path / "reads.paf").write_text(hits)
    (tmp_path / "layout.tsv").write_text(layout)
    result = subprocess.run(
        [sys.executable, str(BIN / "count_isomers.py"),
         "--paf", str(tmp_path / "reads.paf"),
         "--layout", str(tmp_path / "layout.tsv"), "--min-anchor", anchor,
         "--counts", str(tmp_path / "counts.tsv"),
         "--reads", str(tmp_path / "reads.tsv")],
        capture_output=True, text=True)
    counts: list[list[str]] = []
    reads: list[list[str]] = []
    if result.returncode == 0:
        counts = [line.split("\t") for line in
                  (tmp_path / "counts.tsv").read_text().splitlines()]
        reads = [line.split("\t") for line in
                 (tmp_path / "reads.tsv").read_text().splitlines()]
    return result, counts, reads


# ------------------------------------------------------------------ ISO-01

def test_iso01a_two_isomers_each_doubled(tmp_path: Path) -> None:
    result, records = make(tmp_path, P, LAYOUT)
    assert result.returncode == 0, result.stderr
    b = LSC + IR + rc(SSC) + rc(IR)
    assert records == {"A": P + P, "B": b + b}


def test_iso01b_ir_less_gives_no_isomer(tmp_path: Path) -> None:
    result, records = make(tmp_path, random_seq(5000, 4), IR_LESS)
    assert result.returncode == 0, result.stderr
    assert records == {}


def test_iso01c_a_read_spanning_irb_with_anchors(tmp_path: Path) -> None:
    result, counts, reads = count(tmp_path, paf("r1", "A", 2000, 5000))
    assert result.returncode == 0, result.stderr
    assert counts == [["isomer", "irb_spanning", "ira_spanning"],
                      ["A", "1", "0"], ["B", "0", "0"]]
    assert reads == [["read", "isomer", "copy"], ["r1", "A", "IRb"]]


def test_iso01d_anchors_are_inclusive_and_settable(tmp_path: Path) -> None:
    _, counts, _ = count(tmp_path, paf("r", "A", 2001, 5000))
    assert counts[1][1] == "0"
    _, counts, _ = count(tmp_path, paf("r", "A", 2001, 5000), anchor="999")
    assert counts[1][1] == "1"


def test_iso01e_ira_on_the_second_copy_and_isomer_b(tmp_path: Path) -> None:
    hits = (paf("a", "B", 4000, 7000)                # IRa, first copy
            + paf("b", "B", 10000, 12000)            # IRa, no right anchor
            + paf("c", "B", 8000, 11000))            # IRb, second copy
    _, counts, reads = count(tmp_path, hits)
    assert counts[2] == ["B", "1", "1"]
    assert reads[1:] == [["a", "B", "IRa"], ["c", "B", "IRb"]]


def test_iso01f_a_read_is_counted_once_per_isomer_and_copy(
        tmp_path: Path) -> None:
    hits = paf("r", "A", 2000, 5000) + paf("r", "A", 8000, 11000)
    _, counts, _ = count(tmp_path, hits)
    assert counts[1] == ["A", "1", "0"]


# ------------------------------------------------------------------ ISO-02

def test_iso02a_no_spanning_read_gives_zero_counts(tmp_path: Path) -> None:
    result, counts, reads = count(tmp_path, paf("r", "A", 2500, 4500))
    assert result.returncode == 0, result.stderr
    assert counts[1:] == [["A", "0", "0"], ["B", "0", "0"]]
    assert reads == [["read", "isomer", "copy"]]


def test_iso02b_ir_less_gives_zero_counts(tmp_path: Path) -> None:
    result, counts, _ = count(tmp_path, "", layout=IR_LESS)
    assert result.returncode == 0, result.stderr
    assert counts[1:] == [["A", "0", "0"], ["B", "0", "0"]]
