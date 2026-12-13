"""Tests for bin/filter_bait_hits.py (RCR-02).

A read is recruited when one of its hits on the bait plastomes covers
enough of the read ((qend - qstart) / qlen) at enough identity (matches /
block length). The output is the sorted, unique list of recruited read
IDs, plus a count table (reads in, reads hit, reads kept).

Written for nf-plastnupt; the rule is nf-mitonumt's bait-hit filter, with other
defaults (D14: 0.5 aligned, 0.7 identity) and IDs as output.
"""

import random
import subprocess
import sys
from pathlib import Path

import filter_bait_hits as fbh

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "filter_bait_hits.py"


def paf(read: str, qlen: int, qs: int, qe: int, matches: int,
        block: int, bait: str = "NC_008334.1") -> str:
    return (f"{read}\t{qlen}\t{qs}\t{qe}\t+\t{bait}\t160129\t100\t"
            f"{100 + qe - qs}\t{matches}\t{block}\t60\ttp:A:P\n")


def run(tmp_path: Path, lines: str, *extra: str,
        reads_in: str = "100") -> tuple[subprocess.CompletedProcess,
                                        list[str], list[list[str]]]:
    (tmp_path / "in.paf").write_text(lines)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--paf", str(tmp_path / "in.paf"),
         "--ids", str(tmp_path / "ids.txt"),
         "--counts", str(tmp_path / "counts.tsv"),
         "--reads-in", reads_in, *extra],
        capture_output=True, text=True)
    ids: list[str] = []
    counts: list[list[str]] = []
    if result.returncode == 0:
        ids = (tmp_path / "ids.txt").read_text().splitlines()
        counts = [line.split("\t") for line in
                  (tmp_path / "counts.tsv").read_text().splitlines()]
    return result, ids, counts


def test_rcr02a_a_mostly_aligned_related_read_is_kept(tmp_path: Path) -> None:
    result, ids, _ = run(tmp_path, paf("pt", 5000, 0, 4000, 3200, 4000))
    assert result.returncode == 0, result.stderr
    assert ids == ["pt"]


def test_rcr02b_a_short_plastid_segment_is_dropped(tmp_path: Path) -> None:
    """A nuclear read with a 1 kb NUPT: 20% of it aligns."""
    _, ids, _ = run(tmp_path, paf("nupt", 5000, 2000, 3000, 950, 1000))
    assert ids == []


def test_rcr02c_a_too_divergent_hit_is_dropped(tmp_path: Path) -> None:
    _, ids, _ = run(tmp_path, paf("far", 5000, 0, 5000, 3000, 5000))
    assert ids == []


def test_rcr02d_defaults_are_half_the_read_at_0_7_inclusive(
        tmp_path: Path) -> None:
    edge = paf("edge", 1000, 0, 500, 350, 500)       # 0.5 aligned, 0.7 id
    _, ids, _ = run(tmp_path, edge)
    assert ids == ["edge"]
    _, ids, _ = run(tmp_path, paf("below", 1000, 0, 499, 350, 499))
    assert ids == []
    _, ids, _ = run(tmp_path, paf("below", 1000, 0, 500, 349, 500))
    assert ids == []


def test_rcr02e_the_cut_offs_are_settable(tmp_path: Path) -> None:
    line = paf("r", 1000, 0, 800, 720, 800)          # 0.8 aligned, 0.9 id
    _, ids, _ = run(tmp_path, line, "--min-aligned-fraction", "0.81")
    assert ids == []
    _, ids, _ = run(tmp_path, line, "--min-identity", "0.91")
    assert ids == []
    _, ids, _ = run(tmp_path, line, "--min-aligned-fraction", "0.8",
                    "--min-identity", "0.9")
    assert ids == ["r"]


def test_rcr02f_ids_are_sorted_and_unique(tmp_path: Path) -> None:
    lines = (paf("b", 1000, 0, 900, 880, 900)
             + paf("a", 1000, 0, 200, 190, 200)
             + paf("a", 1000, 0, 950, 900, 960)
             + paf("b", 1000, 0, 900, 880, 900, bait="NC_035224.1"))
    _, ids, _ = run(tmp_path, lines)
    assert ids == ["a", "b"]


def test_rcr02g_output_does_not_depend_on_line_order(tmp_path: Path) -> None:
    lines = [paf(f"r{i:03d}", 1000, 0, 100 * (i % 10 + 1), 90 * (i % 10 + 1),
                 100 * (i % 10 + 1)) for i in range(60)]
    run(tmp_path, "".join(lines))
    first = (tmp_path / "ids.txt").read_bytes()
    first_counts = (tmp_path / "counts.tsv").read_bytes()
    random.Random(7).shuffle(lines)
    run(tmp_path, "".join(lines))
    assert (tmp_path / "ids.txt").read_bytes() == first
    assert (tmp_path / "counts.tsv").read_bytes() == first_counts


def test_rcr02h_counts_reads_in_hit_and_kept(tmp_path: Path) -> None:
    lines = (paf("kept", 1000, 0, 900, 880, 900)
             + paf("hit_only", 1000, 0, 100, 100, 100)
             + paf("hit_only", 1000, 300, 400, 100, 100))
    _, _, counts = run(tmp_path, lines, reads_in="250")
    assert counts == [["reads_in", "reads_hit", "reads_kept"],
                      ["250", "2", "1"]]


def test_rcr02i_an_empty_paf_gives_empty_outputs(tmp_path: Path) -> None:
    result, ids, counts = run(tmp_path, "", reads_in="10")
    assert result.returncode == 0, result.stderr
    assert ids == []
    assert counts[1] == ["10", "0", "0"]


def test_rcr02j_a_malformed_line_is_an_error(tmp_path: Path) -> None:
    result, _, _ = run(tmp_path, "r\t1000\t0\n")
    assert result.returncode != 0
    assert "line 1" in result.stderr


def test_rcr02k_passes_helper() -> None:
    fields = paf("r", 100, 0, 90, 85, 90).split("\t")
    assert fbh.passes(fields, 0.5, 0.7)
    assert not fbh.passes(paf("r", 100, 0, 40, 40, 40).split("\t"), 0.5, 0.7)
