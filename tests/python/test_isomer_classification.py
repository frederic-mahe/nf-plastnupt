"""Tests for classifying reads against both isomers (D21; CLS-01, CLS-02,
NPT-01).

Reads are mapped to isomers A and B, each doubled (make_isomers.py; PAF
targets A and B). classify_reads.py: the primary hit with the most
matches chooses the read's isomer; identity comes from it, and only the
hits on that isomer count as covered. nupt_junctions.py uses the same
hits, and translates a breakpoint on isomer B to isomer A: inside the SSC
the position is mirrored and the strand flipped. make_isomers.py also
takes the find_inverted_repeat.py coordinates table (--layout accepts
either), for the draft (CLS-04).
"""

import random
import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
N = 6000
LAYOUT = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t6000\t3000\t1000\t1000\t3001\t4001\t5001\t1\tgraph\t0\tpsbA\t"
          "ycf1\n")
CLASS_HEADER = ("read\tlength\tcovered_bp\tcovered_fraction\tmatches\t"
                "identity\tleft_uncovered\tright_uncovered\tclass\n")


def hit(read: str, length: int, qs: int, qe: int, target: str, ts: int,
        matches: int = 0, tp: str = "P", strand: str = "+") -> str:
    span = qe - qs
    matches = matches or span
    return (f"{read}\t{length}\t{qs}\t{qe}\t{strand}\t{target}\t{2 * N}\t"
            f"{ts}\t{ts + span}\t{matches}\t{span}\t60\ttp:A:{tp}\n")


def classify(tmp_path: Path, lines: str) -> dict[str, list[str]]:
    (tmp_path / "in.paf").write_text(lines)
    result = subprocess.run(
        [sys.executable, str(BIN / "classify_reads.py"),
         "--paf", str(tmp_path / "in.paf"), "--min-identity", "0.95",
         "--min-aligned-fraction", "0.9", "--nupt-min-flank", "500",
         "--nupt-min-plastid", "500", "--reads-in", "10",
         "--table", str(tmp_path / "t.tsv"),
         "--plastid-ids", str(tmp_path / "ids.txt"),
         "--counts", str(tmp_path / "counts.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    table = [line.split("\t") for line in
             (tmp_path / "t.tsv").read_text().splitlines()]
    return {row[0]: row for row in table[1:]}


def junctions(tmp_path: Path, classes: str, hits: str) -> list[list[str]]:
    (tmp_path / "classes.tsv").write_text(CLASS_HEADER + classes)
    (tmp_path / "final.paf").write_text(hits)
    (tmp_path / "layout.tsv").write_text(LAYOUT)
    (tmp_path / "depths.tsv").write_text("read\tside\tdepth\n")
    result = subprocess.run(
        [sys.executable, str(BIN / "nupt_junctions.py"),
         "--classes", str(tmp_path / "classes.tsv"),
         "--paf", str(tmp_path / "final.paf"),
         "--layout", str(tmp_path / "layout.tsv"),
         "--depths", str(tmp_path / "depths.tsv"), "--min-flank", "500",
         "--cluster-distance", "100",
         "--junctions", str(tmp_path / "j.tsv"),
         "--candidates", str(tmp_path / "c.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return [line.split("\t") for line in
            (tmp_path / "j.tsv").read_text().splitlines()][1:]


def nupt_row(read: str, length: int, left: int, right: int) -> str:
    covered = length - left - right
    return (f"{read}\t{length}\t{covered}\t{covered / length:.4f}\t"
            f"{covered}\t0.9600\t{left}\t{right}\tNUPT_like\n")


# ------------------------------------------------------------- CLS-02

def test_d21a_a_read_whole_on_isomer_b_is_plastid(tmp_path: Path) -> None:
    rows = classify(tmp_path,
                    hit("r", 10000, 0, 10000, "B", 100, matches=9900)
                    + hit("r", 10000, 0, 6000, "A", 100, matches=5950,
                          tp="S"))
    assert rows["r"][8] == "plastid"
    assert rows["r"][2] == "10000"


def test_d21b_hits_on_the_other_isomer_do_not_cover(tmp_path: Path) -> None:
    # primary on A covers 6 kb; the rest lies on B only
    rows = classify(tmp_path,
                    hit("r", 10000, 0, 6000, "A", 100, matches=5950)
                    + hit("r", 10000, 6000, 10000, "B", 3000, matches=3990,
                          tp="S"))
    assert rows["r"][2] == "6000"
    assert rows["r"][7] == "4000"
    assert rows["r"][8] == "NUPT_like"


def test_d21c_the_primary_with_most_matches_chooses_the_isomer(
        tmp_path: Path) -> None:
    rows = classify(tmp_path,
                    hit("r", 10000, 0, 5000, "A", 100, matches=4990)
                    + hit("r", 10000, 0, 10000, "B", 100, matches=9900))
    assert rows["r"][8] == "plastid"


# ------------------------------------------------------------- NPT-01

def test_d21d_a_breakpoint_in_the_ssc_of_isomer_b_is_mirrored(
        tmp_path: Path) -> None:
    # left flank 1,000 bp; the plastid part starts at B:4100 (0-based, in
    # the SSC, [4000, 5000)), i.e. A:4899 on the other strand
    found = junctions(tmp_path, nupt_row("r", 3000, 1000, 0),
                      hit("r", 3000, 1000, 1500, "B", 4100))
    assert [found[0][1], found[0][2], found[0][3]] == ["left", "4900", "-"]


def test_d21e_a_breakpoint_outside_the_ssc_of_b_is_kept(
        tmp_path: Path) -> None:
    # the second copy of the doubled B, folded: 7000 -> 1000
    found = junctions(tmp_path, nupt_row("r", 3000, 1000, 0),
                      hit("r", 3000, 1000, 3000, "B", N + 1000))
    assert [found[0][2], found[0][3]] == ["1001", "+"]


def test_d21f_only_the_chosen_isomer_hits_give_breakpoints(
        tmp_path: Path) -> None:
    # primary on A (most matches) from read base 1000; a supplementary on
    # B nearer the left end is ignored
    found = junctions(tmp_path, nupt_row("r", 5000, 1000, 0),
                      hit("r", 5000, 1000, 5000, "A", 200)
                      + hit("r", 5000, 600, 1000, "B", 300, tp="S"))
    assert [found[0][1], found[0][2]] == ["left", "201"]


# ------------------------------------------------------------- CLS-04

def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_d21g_isomers_of_the_draft_from_its_ir_coordinates(
        tmp_path: Path) -> None:
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(N))
    (tmp_path / "in.fasta").write_text(f">d\n{seq}\n")
    # find_inverted_repeat.py table: IRb 1001-2000, SSC 2001-3000, IRa
    # 3001-4000 (1-based, inclusive), the LSC around
    (tmp_path / "coords.tsv").write_text(
        "name\tlength\tlsc\tir\tssc\tirb_start\tirb_end\tira_start\t"
        "ira_end\tir_source\nd\t6000\t3000\t1000\t1000\t1001\t2000\t3001\t"
        "4000\tsequence\n")
    result = subprocess.run(
        [sys.executable, str(BIN / "make_isomers.py"),
         "--fasta", str(tmp_path / "in.fasta"),
         "--layout", str(tmp_path / "coords.tsv"),
         "--out", str(tmp_path / "out.fasta")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    records = {}
    name = ""
    for line in (tmp_path / "out.fasta").read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            records[name] = ""
        else:
            records[name] += line
    other = seq[:2000] + rc(seq[2000:3000]) + seq[3000:]
    assert records == {"A": seq + seq, "B": other + other}


def test_d21h_an_ir_less_draft_has_no_isomer(tmp_path: Path) -> None:
    (tmp_path / "in.fasta").write_text(">d\nACGTACGT\n")
    (tmp_path / "coords.tsv").write_text(
        "name\tlength\tlsc\tir\tssc\tirb_start\tirb_end\tira_start\t"
        "ira_end\tir_source\nd\t8\t8\t0\t0\t\t\t\t\tnone\n")
    result = subprocess.run(
        [sys.executable, str(BIN / "make_isomers.py"),
         "--fasta", str(tmp_path / "in.fasta"),
         "--layout", str(tmp_path / "coords.tsv"),
         "--out", str(tmp_path / "out.fasta")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "out.fasta").read_text() == ""
