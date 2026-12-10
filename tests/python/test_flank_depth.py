"""Tests for bin/flank_depth.py (NPT-03, D10).

The filtered reads that are not plastid are mapped to the flanks; each
flank's depth is the bases aligned to it (target span) by reads other
than its own, divided by its length. A mitochondrial flank shows tens of
times the depth of a nuclear one.

Interface:
  flank_depth.py --flanks FLANKS.fasta --paf READS_ON_FLANKS.paf
                 --out DEPTHS.tsv
Output: read, side, depth (two decimals), one row per flank, sorted.
"""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "flank_depth.py"


def paf(query: str, flank: str, flen: int, ts: int, te: int) -> str:
    span = te - ts
    return (f"{query}\t5000\t0\t{span}\t+\t{flank}\t{flen}\t{ts}\t{te}\t"
            f"{span}\t{span}\t60\ttp:A:P\n")


def run(tmp_path: Path, flanks: dict[str, int], hits: str
        ) -> tuple[subprocess.CompletedProcess, list[list[str]]]:
    (tmp_path / "flanks.fasta").write_text(
        "".join(f">{name}\n{'A' * n}\n" for name, n in flanks.items()))
    (tmp_path / "f.paf").write_text(hits)
    result = subprocess.run(
        [sys.executable, str(SCRIPT),
         "--flanks", str(tmp_path / "flanks.fasta"),
         "--paf", str(tmp_path / "f.paf"), "--out", str(tmp_path / "d.tsv")],
        capture_output=True, text=True)
    rows: list[list[str]] = []
    if result.returncode == 0:
        rows = [line.split("\t") for line in
                (tmp_path / "d.tsv").read_text().splitlines()]
    return result, rows


def test_npt03e_depth_is_aligned_bases_over_length(tmp_path: Path) -> None:
    hits = (paf("x", "r:left", 1000, 0, 1000) + paf("y", "r:left", 1000,
                                                    0, 500))
    result, rows = run(tmp_path, {"r:left": 1000}, hits)
    assert result.returncode == 0, result.stderr
    assert rows == [["read", "side", "depth"], ["r", "left", "1.50"]]


def test_npt03f_the_flank_s_own_read_does_not_count(tmp_path: Path) -> None:
    hits = paf("r", "r:left", 1000, 0, 1000) + paf("x", "r:left", 1000,
                                                   0, 1000)
    _, rows = run(tmp_path, {"r:left": 1000}, hits)
    assert rows[1][2] == "1.00"


def test_npt03g_a_flank_without_hits_has_depth_zero(tmp_path: Path) -> None:
    _, rows = run(tmp_path, {"b:right": 800, "a:left": 600}, "")
    assert rows[1:] == [["a", "left", "0.00"], ["b", "right", "0.00"]]


def test_npt03h_a_read_name_with_colons_keeps_them(tmp_path: Path) -> None:
    hits = paf("x", "run:12:r:right", 500, 0, 500)
    _, rows = run(tmp_path, {"run:12:r:right": 500}, hits)
    assert rows[1] == ["run:12:r", "right", "1.00"]
