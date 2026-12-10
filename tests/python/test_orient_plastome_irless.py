"""Tests for bin/orient_plastome.py on an IR-less plastome that skipped
the IR step (POL-03, ORI-03, LAY-06).

An IR-less plastome does not go through sync_ir.py (POL-03), so it has
no coordinates table and no differences table: --coords and
--differences are optional. Without --coords the plastome is IR-less;
without --differences the layout table records 0 differences.
"""

import random
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "orient_plastome.py"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def run(tmp_path: Path, seq: str, hits: str
        ) -> tuple[subprocess.CompletedProcess, str, str, list[list[str]]]:
    (tmp_path / "in.fasta").write_text(f">pt\n{seq}\n")
    (tmp_path / "hits.tsv").write_text(hits)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fasta"),
         "--hits", str(tmp_path / "hits.tsv"), "--sample", "S",
         "--ir-source", "none",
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


def test_pol03a_without_coords_the_plastome_is_ir_less(
        tmp_path: Path) -> None:
    q = random_seq(5000, 21)
    psba = "q\tACC|psbA\t90.0\t300\t0\t0\t2001\t2900\t1\t300\t1e-50\t500\n"
    result, header, out, layout = run(tmp_path, q, psba)
    assert result.returncode == 0, result.stderr
    reverse_q = rc(q)
    assert out == reverse_q[2100:] + reverse_q[:2100]
    assert header == ">S length=5000 layout=none topology=circular " \
        "strand=psbA ssc=none"
    assert layout[1][:9] == ["S", "5000", "5000", "0", "0", "", "", "", ""]


def test_pol03b_without_differences_the_count_is_zero(
        tmp_path: Path) -> None:
    q = random_seq(5000, 22)
    result, _, out, layout = run(tmp_path, q, "")
    assert result.returncode == 0, result.stderr
    assert out == q
    row = dict(zip(layout[0], layout[1]))
    assert row["ir_source"] == "none"
    assert row["ir_differences"] == "0"
