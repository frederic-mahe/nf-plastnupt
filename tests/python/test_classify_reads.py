"""Tests for bin/classify_reads.py (CLS-02, CLS-03, CLS-04).

Per read: identity from the primary hit with the most matches (matches /
block length); covered = read bases under any hit. Classes, in order:
NUPT_like (an uncovered read end of at least --nupt-min-flank and at least
--nupt-min-plastid covered bases), plastid (identity and covered fraction
pass), low_identity (fraction passes, identity fails), partial.

Interface:
  classify_reads.py --paf IN.paf --min-identity X --min-aligned-fraction F
                    --nupt-min-flank N --nupt-min-plastid N --reads-in N
                    --table OUT.tsv --plastid-ids OUT.txt --counts OUT.tsv
"""

import random
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "classify_reads.py"
HEADER = ["read", "length", "covered_bp", "covered_fraction", "matches",
          "identity", "left_uncovered", "right_uncovered", "class"]


def paf(read: str, length: int, qs: int, qe: int, matches: int,
        block: int = 0, tp: str = "P", strand: str = "+") -> str:
    block = block or qe - qs
    return (f"{read}\t{length}\t{qs}\t{qe}\t{strand}\tpt\t12000\t100\t"
            f"{100 + block}\t{matches}\t{block}\t60\ttp:A:{tp}\n")


def run(tmp_path: Path, lines: str, *extra: str, reads_in: str = "100",
        identity: str = "0.95") -> tuple[subprocess.CompletedProcess,
                                         dict[str, list[str]], list[str],
                                         list[list[str]]]:
    (tmp_path / "in.paf").write_text(lines)
    options = {"--min-aligned-fraction": "0.9", "--nupt-min-flank": "500",
               "--nupt-min-plastid": "500"}
    args = list(extra)
    for key, value in options.items():
        if key not in args:
            args += [key, value]
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--paf", str(tmp_path / "in.paf"),
         "--min-identity", identity, "--reads-in", reads_in,
         "--table", str(tmp_path / "t.tsv"),
         "--plastid-ids", str(tmp_path / "ids.txt"),
         "--counts", str(tmp_path / "counts.tsv"), *args],
        capture_output=True, text=True)
    rows: dict[str, list[str]] = {}
    ids: list[str] = []
    counts: list[list[str]] = []
    if result.returncode == 0:
        table = [line.split("\t") for line in
                 (tmp_path / "t.tsv").read_text().splitlines()]
        assert table[0] == HEADER
        rows = {row[0]: row for row in table[1:]}
        ids = (tmp_path / "ids.txt").read_text().splitlines()
        counts = [line.split("\t") for line in
                  (tmp_path / "counts.tsv").read_text().splitlines()]
    return result, rows, ids, counts


# ------------------------------------------------------------------ CLS-02

def test_cls02a_a_whole_close_read_is_plastid(tmp_path: Path) -> None:
    result, rows, ids, _ = run(tmp_path, paf("pt", 5000, 0, 5000, 4900))
    assert result.returncode == 0, result.stderr
    assert rows["pt"] == ["pt", "5000", "5000", "1.0000", "4900", "0.9800",
                          "0", "0", "plastid"]
    assert ids == ["pt"]


def test_cls02b_an_uncovered_left_end_is_nupt_like(tmp_path: Path) -> None:
    _, rows, ids, _ = run(tmp_path, paf("n", 5000, 2000, 5000, 2990))
    assert rows["n"][6:] == ["2000", "0", "NUPT_like"]
    assert ids == []


def test_cls02c_an_uncovered_right_end_is_nupt_like(tmp_path: Path) -> None:
    _, rows, _, _ = run(tmp_path, paf("n", 5000, 0, 3000, 2990))
    assert rows["n"][6:] == ["0", "2000", "NUPT_like"]


def test_cls02d_nupt_like_wins_over_plastid(tmp_path: Path) -> None:
    """95% covered at high identity, but 500 bp of the end are not plastid."""
    _, rows, _, _ = run(tmp_path, paf("n", 10000, 500, 10000, 9400))
    assert rows["n"][-1] == "NUPT_like"


def test_cls02e_flank_and_plastid_minimums_are_inclusive(
        tmp_path: Path) -> None:
    _, rows, _, _ = run(tmp_path, paf("a", 1000, 499, 1000, 501)
                        + paf("b", 1000, 500, 1000, 500)
                        + paf("c", 999, 500, 999, 499))
    assert rows["a"][-1] != "NUPT_like"           # flank 499
    assert rows["b"][-1] == "NUPT_like"           # 500 + 500
    assert rows["c"][-1] != "NUPT_like"           # 499 covered


def test_cls02f_a_supplementary_hit_covers_the_end(tmp_path: Path) -> None:
    """An isomer-B read: two pieces of plastome, nothing foreign."""
    lines = (paf("iso", 8000, 0, 5000, 4950)
             + paf("iso", 8000, 5000, 8000, 2970, strand="-"))
    _, rows, _, _ = run(tmp_path, lines)
    assert rows["iso"][2] == "8000"
    assert rows["iso"][-1] == "plastid"


def test_cls02g_identity_comes_from_the_primary_with_most_matches(
        tmp_path: Path) -> None:
    lines = (paf("r", 5000, 0, 1000, 800)
             + paf("r", 5000, 0, 5000, 4900)
             + paf("r", 5000, 0, 5000, 4990, tp="S"))
    _, rows, _, _ = run(tmp_path, lines)
    assert rows["r"][4:6] == ["4900", "0.9800"]


def test_cls02h_low_identity_and_partial(tmp_path: Path) -> None:
    lines = (paf("old", 5000, 0, 5000, 4500)       # 0.90, whole
             + paf("bit", 5000, 0, 4000, 3990)     # 0.80 covered, no flank
             )
    _, rows, _, _ = run(tmp_path, lines, "--nupt-min-flank", "1001")
    assert rows["old"][-1] == "low_identity"
    assert rows["bit"][-1] == "partial"


def test_cls02i_the_cut_offs_are_inclusive(tmp_path: Path) -> None:
    # exactly 0.95 identity, exactly 0.9 covered, ends below the flank
    _, rows, _, _ = run(tmp_path, paf("e", 1000, 50, 950, 855))
    assert rows["e"][-1] == "plastid"
    _, rows, _, _ = run(tmp_path, paf("e", 1000, 50, 950, 854))
    assert rows["e"][-1] == "low_identity"


def test_cls02j_the_platform_identity_is_a_parameter(tmp_path: Path) -> None:
    _, rows, _, _ = run(tmp_path, paf("r", 1000, 0, 1000, 860),
                        identity="0.85")
    assert rows["r"][-1] == "plastid"


# ------------------------------------------------------------------ CLS-03

def test_cls03a_rows_are_sorted_and_order_does_not_matter(
        tmp_path: Path) -> None:
    lines = [paf(f"r{i:03d}", 5000, (i % 7) * 100, 5000, 4000 + i)
             for i in range(50)]
    lines += [paf(f"r{i:03d}", 5000, 0, 300, 290) for i in range(0, 50, 3)]
    run(tmp_path, "".join(lines))
    first = [(tmp_path / name).read_bytes()
             for name in ("t.tsv", "ids.txt", "counts.tsv")]
    reads = [line.split("\t")[0] for line in
             (tmp_path / "t.tsv").read_text().splitlines()[1:]]
    assert reads == sorted(reads)
    random.Random(5).shuffle(lines)
    run(tmp_path, "".join(lines))
    assert [(tmp_path / name).read_bytes()
            for name in ("t.tsv", "ids.txt", "counts.tsv")] == first


# ------------------------------------------------------------------ CLS-04

def test_cls04a_counts_per_class_and_unmapped(tmp_path: Path) -> None:
    lines = (paf("p1", 5000, 0, 5000, 4900) + paf("p2", 5000, 0, 5000, 4900)
             + paf("n", 5000, 2000, 5000, 2990)
             + paf("l", 5000, 0, 5000, 4000))
    _, _, _, counts = run(tmp_path, lines, reads_in="10")
    assert counts == [["class", "reads"], ["plastid", "2"],
                      ["NUPT_like", "1"], ["low_identity", "1"],
                      ["partial", "0"], ["unmapped", "6"]]


def test_cls04b_more_classified_than_read_is_an_error(tmp_path: Path) -> None:
    result, _, _, _ = run(tmp_path, paf("a", 100, 0, 100, 99)
                          + paf("b", 100, 0, 100, 99), reads_in="1")
    assert result.returncode != 0
    assert "reads-in" in result.stderr
