"""Tests for bin/double_sequence.py (CLS-01): the plastome written twice, end
to end, so reads across the circle junction align over their length.

Adapted from nf-mitonumt's tests (its commit 7135892): the IDs only."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "double_sequence.py"


def run(tmp_path: Path, text: str) -> subprocess.CompletedProcess:
    (tmp_path / "in.fa").write_text(text)
    return subprocess.run([sys.executable, str(SCRIPT),
                           str(tmp_path / "in.fa")],
                          capture_output=True, text=True)


def sequences(fasta: str) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    for line in fasta.splitlines():
        if line.startswith(">"):
            name = line[1:]
            records[name] = ""
        else:
            records[name] += line
    return records


def test_cls01a_each_record_is_doubled_under_its_name(tmp_path: Path) -> None:
    result = run(tmp_path, ">draft circular=true depth=40\nACGT\nTTGA\n")
    assert result.returncode == 0, result.stderr
    assert result.stdout == ">draft\nACGTTTGAACGTTTGA\n"


def test_cls01b_lines_are_60_wide(tmp_path: Path) -> None:
    result = run(tmp_path, ">d\n" + "A" * 50 + "\n")
    assert result.stdout.splitlines() == [">d", "A" * 60, "A" * 40]


def test_cls01c_a_junction_read_is_a_substring_of_the_doubled_copy(
        tmp_path: Path) -> None:
    circle = "ATGCGTACGTTAGCCATGACGATCAGT"
    junction_read = circle[-8:] + circle[:9]
    assert junction_read not in circle
    result = run(tmp_path, f">c\n{circle}\n")
    assert junction_read in sequences(result.stdout)["c"]


def test_cls01d_several_records_are_each_doubled(tmp_path: Path) -> None:
    result = run(tmp_path, ">a\nAC\n>b\nGGT\n")
    assert sequences(result.stdout) == {"a": "ACAC", "b": "GGTGGT"}


def test_cls01e_empty_or_malformed_input_is_an_error(tmp_path: Path) -> None:
    for text in ("", "ACGT\n", ">a\n", ">\nACGT\n"):
        result = run(tmp_path, text)
        assert result.returncode == 1, text
        assert result.stderr.startswith("ERROR:"), text


def test_cls01f_output_is_byte_identical_across_runs(tmp_path: Path) -> None:
    text = ">d x\n" + "ACGTTGCA" * 40 + "\n"
    assert run(tmp_path, text).stdout == run(tmp_path, text).stdout
