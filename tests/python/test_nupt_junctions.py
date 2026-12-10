"""Tests for bin/nupt_junctions.py (NPT-01, NPT-02, NPT-04).

Each uncovered end of a NUPT_like read (at least --min-flank long) gives
a junction: the plastome position where the read's plastid part begins
(left end) or ends (right end), taken from the hit nearest that end and
folded from the doubled plastome. Junctions of the same strand and side
within --cluster-distance of each other (single linkage) form a candidate
insertion end.

Interface:
  nupt_junctions.py --classes CLASSES.tsv --paf FINAL.paf
                    --layout LAYOUT.tsv --depths DEPTHS.tsv --min-flank N
                    --cluster-distance N --junctions OUT.tsv
                    --candidates OUT.tsv
--classes: the classify_reads.py table; --layout: the LAY-06 table;
--depths: read, side, depth (bin/flank_depth.py).
"""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "nupt_junctions.py"
J_HEADER = ["read", "side", "breakpoint", "strand", "flank_length",
            "identity", "in_ir", "ir_position", "flank_depth"]
C_HEADER = ["id", "breakpoint", "strand", "side", "reads", "flank_length",
            "flank_depth", "in_ir"]
N = 6000
LAYOUT = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t6000\t3000\t1000\t1000\t3001\t4001\t5001\t1\tgraph\t0\tpsbA\t"
          "ycf1\n")


def class_row(read: str, length: int, left: int, right: int,
              cls: str = "NUPT_like", identity: str = "0.9600") -> str:
    covered = length - left - right
    return (f"{read}\t{length}\t{covered}\t{covered / length:.4f}\t"
            f"{covered}\t{identity}\t{left}\t{right}\t{cls}\n")


def paf(read: str, length: int, qs: int, qe: int, ts: int,
        strand: str = "+") -> str:
    span = qe - qs
    return (f"{read}\t{length}\t{qs}\t{qe}\t{strand}\tpt\t{2 * N}\t{ts}\t"
            f"{ts + span}\t{span}\t{span}\t60\ttp:A:P\n")


def run(tmp_path: Path, classes: str, hits: str, depths: str = "",
        distance: str = "100") -> tuple[subprocess.CompletedProcess,
                                        list[list[str]], list[list[str]]]:
    (tmp_path / "classes.tsv").write_text(
        "read\tlength\tcovered_bp\tcovered_fraction\tmatches\tidentity\t"
        "left_uncovered\tright_uncovered\tclass\n" + classes)
    (tmp_path / "final.paf").write_text(hits)
    (tmp_path / "layout.tsv").write_text(LAYOUT)
    (tmp_path / "depths.tsv").write_text("read\tside\tdepth\n" + depths)
    result = subprocess.run(
        [sys.executable, str(SCRIPT),
         "--classes", str(tmp_path / "classes.tsv"),
         "--paf", str(tmp_path / "final.paf"),
         "--layout", str(tmp_path / "layout.tsv"),
         "--depths", str(tmp_path / "depths.tsv"), "--min-flank", "500",
         "--cluster-distance", distance,
         "--junctions", str(tmp_path / "j.tsv"),
         "--candidates", str(tmp_path / "c.tsv")],
        capture_output=True, text=True)
    junctions: list[list[str]] = []
    candidates: list[list[str]] = []
    if result.returncode == 0:
        junctions = [line.split("\t") for line in
                     (tmp_path / "j.tsv").read_text().splitlines()]
        candidates = [line.split("\t") for line in
                      (tmp_path / "c.tsv").read_text().splitlines()]
    return result, junctions, candidates


# ------------------------------------------------------------------ NPT-01

def test_npt01a_left_flank_forward_hit(tmp_path: Path) -> None:
    result, junctions, _ = run(
        tmp_path, class_row("r1", 3000, 1000, 0),
        paf("r1", 3000, 1000, 3000, 999), "r1\tleft\t4.50\n")
    assert result.returncode == 0, result.stderr
    assert junctions == [J_HEADER, ["r1", "left", "1000", "+", "1000",
                                    "0.9600", "no", "", "4.50"]]


def test_npt01b_right_flank_reverse_hit_folded(tmp_path: Path) -> None:
    # aligned on the second copy of the doubled plastome
    _, junctions, _ = run(tmp_path, class_row("r2", 3000, 0, 800),
                          paf("r2", 3000, 0, 2200, 6500, "-"))
    # the read's plastid part ends at the hit's target start
    assert junctions[1][:5] == ["r2", "right", "501", "-", "800"]


def test_npt01c_left_flank_reverse_and_right_flank_forward(
        tmp_path: Path) -> None:
    _, junctions, _ = run(
        tmp_path,
        class_row("a", 3000, 700, 0) + class_row("b", 3000, 0, 600),
        paf("a", 3000, 700, 3000, 100, "-") + paf("b", 3000, 0, 2400, 100))
    rows = {row[0]: row for row in junctions[1:]}
    assert rows["a"][2:4] == ["2400", "-"]        # tend of the hit
    assert rows["b"][2:4] == ["2500", "+"]


def test_npt01d_both_ends_give_two_junctions(tmp_path: Path) -> None:
    """A whole insertion inside the read: two hits are not needed, one
    hit with both ends uncovered."""
    _, junctions, _ = run(tmp_path, class_row("ins", 5000, 1500, 1500),
                          paf("ins", 5000, 1500, 3500, 200))
    assert [(r[1], r[2]) for r in junctions[1:]] == [("left", "201"),
                                                     ("right", "2200")]


def test_npt01e_the_nearest_hit_to_each_end_is_used(tmp_path: Path) -> None:
    hits = (paf("r", 6000, 600, 2000, 100) + paf("r", 6000, 2000, 5400, 4000))
    _, junctions, _ = run(tmp_path, class_row("r", 6000, 600, 600), hits)
    assert [(r[1], r[2]) for r in junctions[1:]] == [("left", "101"),
                                                     ("right", "1400")]


def test_npt01f_short_ends_and_other_classes_give_nothing(
        tmp_path: Path) -> None:
    classes = (class_row("short", 3000, 499, 600)
               + class_row("pt", 3000, 0, 0, cls="plastid")
               + class_row("part", 3000, 900, 0, cls="partial"))
    hits = (paf("short", 3000, 499, 2400, 10) + paf("pt", 3000, 0, 3000, 10)
            + paf("part", 3000, 900, 3000, 10))
    _, junctions, _ = run(tmp_path, classes, hits)
    assert [(r[0], r[1]) for r in junctions[1:]] == [("short", "right")]


def test_npt01g_in_ir_and_the_irb_position(tmp_path: Path) -> None:
    classes = class_row("irb", 3000, 600, 0) + class_row("ira", 3000, 600, 0)
    hits = (paf("irb", 3000, 600, 3000, 3099)          # 3100, in IRb
            + paf("ira", 3000, 600, 3000, 5899))       # 5900, in IRa
    _, junctions, _ = run(tmp_path, classes, hits)
    rows = {row[0]: row for row in junctions[1:]}
    assert rows["irb"][6:8] == ["yes", "3100"]
    # IRa 5900 mirrors onto IRb 3001 + (6000 - 5900)
    assert rows["ira"][6:8] == ["yes", "3101"]


def test_npt01h_rows_are_sorted_by_breakpoint_then_read(
        tmp_path: Path) -> None:
    classes = "".join(class_row(r, 3000, 600, 0) for r in ("c", "b", "a"))
    hits = (paf("c", 3000, 600, 3000, 50) + paf("b", 3000, 600, 3000, 900)
            + paf("a", 3000, 600, 3000, 900))
    _, junctions, _ = run(tmp_path, classes, hits)
    assert [r[0] for r in junctions[1:]] == ["c", "a", "b"]


def test_npt01i_a_flank_without_depth_row_is_empty(tmp_path: Path) -> None:
    _, junctions, _ = run(tmp_path, class_row("r", 3000, 600, 0),
                          paf("r", 3000, 600, 3000, 10))
    assert junctions[1][-1] == ""


# ------------------------------------------------------------------ NPT-02

def test_npt02a_single_linkage_within_the_distance(tmp_path: Path) -> None:
    starts = {"r1": 1000, "r2": 1090, "r3": 1180, "r4": 1281}
    classes = "".join(class_row(r, 3000, 600, 0) for r in starts)
    hits = "".join(paf(r, 3000, 600, 3000, s - 1) for r, s in starts.items())
    depths = "r1\tleft\t2.00\nr2\tleft\t3.00\nr3\tleft\t5.00\n"
    _, _, candidates = run(tmp_path, classes, hits, depths)
    assert candidates == [C_HEADER,
                          ["NUPT_0001", "1090", "+", "left", "3", "600",
                           "3.00", "no"],
                          ["NUPT_0002", "1281", "+", "left", "1", "600",
                           "", "no"]]


def test_npt02b_strand_and_side_split_clusters(tmp_path: Path) -> None:
    classes = (class_row("f", 3000, 600, 0) + class_row("r", 3000, 600, 0)
               + class_row("s", 3000, 0, 600))
    # all three at position 1000 (the last two on the second copy)
    hits = (paf("f", 3000, 600, 3000, 999)
            + paf("r", 3000, 600, 3000, 4600, "-")
            + paf("s", 3000, 0, 2400, 4600))
    _, _, candidates = run(tmp_path, classes, hits)
    assert len(candidates) == 4


def test_npt02c_the_distance_is_a_parameter(tmp_path: Path) -> None:
    classes = class_row("a", 3000, 600, 0) + class_row("b", 3000, 600, 0)
    hits = paf("a", 3000, 600, 3000, 999) + paf("b", 3000, 600, 3000, 1049)
    _, _, candidates = run(tmp_path, classes, hits, distance="49")
    assert len(candidates) == 3
    _, _, candidates = run(tmp_path, classes, hits, distance="50")
    assert len(candidates) == 2
    _, _, candidates = run(tmp_path, classes, hits, distance="0")
    assert len(candidates) == 3


# ------------------------------------------------------------------ NPT-04

def test_npt04a_no_nupt_like_read_gives_headers_only(tmp_path: Path) -> None:
    result, junctions, candidates = run(
        tmp_path, class_row("pt", 3000, 0, 0, cls="plastid"),
        paf("pt", 3000, 0, 3000, 10))
    assert result.returncode == 0, result.stderr
    assert junctions == [J_HEADER]
    assert candidates == [C_HEADER]
