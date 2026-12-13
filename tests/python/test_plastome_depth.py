"""Tests for bin/plastome_depth.py (RPT-03, D24).

  plastome_depth.py --paf FINAL.paf --classes CLASSES.tsv
                    --layout LAYOUT.tsv --out DEPTH.tsv

Toy plastome of 20 bp: LSC 1-8, IRb 9-12, SSC 13-16, IRa 17-20
(1-based); the SSC is [12, 16) 0-based. Targets are doubled (40 bp).
"""

import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
LAYOUT = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t20\t8\t4\t4\t9\t13\t17\t1\tgraph\t0\tpsbA\tycf1\n")
CLASS_HEADER = ("read\tlength\tcovered_bp\tcovered_fraction\tmatches\t"
                "identity\tleft_uncovered\tright_uncovered\tclass\n")


def hit(read: str, target: str, start: int, end: int, matches: int = 0,
        primary: bool = True) -> str:
    length = end - start
    return "\t".join([read, str(length), "0", str(length), "+", target,
                      "40", str(start), str(end),
                      str(matches or length), str(length), "60",
                      "tp:A:P" if primary else "tp:A:S"]) + "\n"


def classes(**reads: str) -> str:
    return CLASS_HEADER + "".join(
        f"{read}\t20\t20\t1\t20\t1\t0\t0\t{kind}\n"
        for read, kind in reads.items())


def depth(tmp_path: Path, paf: str, table: str,
          layout: str = LAYOUT) -> list[str]:
    for name, text in (("final.paf", paf), ("classes.tsv", table),
                       ("layout.tsv", layout)):
        (tmp_path / name).write_text(text)
    result = subprocess.run(
        [sys.executable, str(BIN / "plastome_depth.py"),
         "--paf", str(tmp_path / "final.paf"),
         "--classes", str(tmp_path / "classes.tsv"),
         "--layout", str(tmp_path / "layout.tsv"),
         "--out", str(tmp_path / "depth.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "depth.tsv").read_text().splitlines()
    assert lines[0] == "mean_depth\tmedian_depth\tmin_depth"
    assert len(lines) == 2
    return lines[1].split("\t")


def test_rpt03a_one_read_over_the_whole_plastome(tmp_path: Path) -> None:
    assert depth(tmp_path, hit("r", "A", 0, 20),
                 classes(r="plastid")) == ["1.0", "1", "1"]


def test_rpt03b_doubled_coordinates_are_folded(tmp_path: Path) -> None:
    # [15, 25) on the doubled plastome is 15-19 and 0-4: 10 of 20 bp
    assert depth(tmp_path, hit("r", "A", 15, 25),
                 classes(r="plastid")) == ["0.5", "0", "0"]


def test_rpt03c_only_plastid_reads_count(tmp_path: Path) -> None:
    paf = (hit("p", "A", 0, 20) + hit("n", "A", 0, 20)
           + hit("l", "A", 0, 20) + hit("x", "A", 0, 20))
    table = classes(p="plastid", n="NUPT_like", l="low_identity",
                    x="partial")
    assert depth(tmp_path, paf, table) == ["1.0", "1", "1"]


def test_rpt03d_a_read_counts_once_per_position(tmp_path: Path) -> None:
    # a read longer than the plastome covers it twice on the doubled one
    paf = hit("r", "A", 0, 20) + hit("r", "A", 20, 40, primary=False)
    assert depth(tmp_path, paf, classes(r="plastid")) == ["1.0", "1", "1"]


def test_rpt03e_only_the_reads_isomer_counts(tmp_path: Path) -> None:
    # the primary hit with the most matches is on A: the B hit is ignored
    paf = (hit("r", "A", 0, 10, matches=10)
           + hit("r", "B", 10, 20, matches=8, primary=False))
    assert depth(tmp_path, paf, classes(r="plastid")) == ["0.5", "0", "0"]


def test_rpt03f_isomer_b_is_mirrored_inside_the_ssc(tmp_path: Path) -> None:
    # B [12, 14) is A [14, 16); with an A read over [0, 14) every
    # position is covered once
    paf = hit("a", "A", 0, 14) + hit("b", "B", 12, 14) \
        + hit("c", "A", 16, 20)
    table = classes(a="plastid", b="plastid", c="plastid")
    assert depth(tmp_path, paf, table) == ["1.0", "1", "1"]


def test_rpt03g_b_outside_the_ssc_is_unchanged(tmp_path: Path) -> None:
    # B [0, 12) and [16, 20) are A's; A covers 0-11 too: depth 2 there
    paf = hit("b", "B", 0, 12) + hit("c", "B", 16, 20) \
        + hit("a", "A", 0, 12) + hit("d", "A", 12, 16)
    table = classes(a="plastid", b="plastid", c="plastid", d="plastid")
    assert depth(tmp_path, paf, table) == ["1.6", "2", "1"]


def test_rpt03h_median_is_the_lower_middle_value(tmp_path: Path) -> None:
    paf = hit("r", "A", 0, 20) + hit("s", "A", 0, 10)
    table = classes(r="plastid", s="plastid")
    assert depth(tmp_path, paf, table) == ["1.5", "1", "1"]


def test_rpt03i_no_plastid_read_gives_zero_depth(tmp_path: Path) -> None:
    assert depth(tmp_path, "", CLASS_HEADER) == ["0.0", "0", "0"]


def test_rpt03j_an_irless_plastome(tmp_path: Path) -> None:
    irless = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\t"
              "ir_source\tir_differences\tstrand\tssc_marker\n"
              "S\t20\t20\t0\t0\t\t\t\t\tnone\t\tpsbA\t\n")
    paf = hit("r", "S", 5, 25)
    assert depth(tmp_path, paf, classes(r="plastid"),
                 irless) == ["1.0", "1", "1"]
