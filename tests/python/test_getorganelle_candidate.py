"""Tests for bin/getorganelle_candidate.py (SRP-06, SRP-07).

  getorganelle_candidate.py --dir DIR --min-length N --max-length N
                            --candidate OUT.fasta --partial OUT.fasta

GetOrganelle's first complete path is the candidate when its length lies
within the bounds; otherwise every path it wrote is the partial result.
Exactly one of the two outputs is written.
"""

import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
PREFIX = "embplant_pt.K105"


def path_file(directory: Path, kind: str, graph: str,
              *records: tuple[str, str]) -> None:
    text = "".join(f">{name}\n{seq}\n" for name, seq in records)
    (directory / f"{PREFIX}.{kind}.{graph}.path_sequence.fasta").write_text(
        text)


def choose(tmp_path: Path, low: int = 10,
           high: int = 30) -> tuple[str | None, str | None]:
    out = tmp_path / "out"
    out.mkdir()
    result = subprocess.run(
        [sys.executable, str(BIN / "getorganelle_candidate.py"),
         "--dir", str(tmp_path / "go"), "--min-length", str(low),
         "--max-length", str(high),
         "--candidate", str(out / "candidate.fasta"),
         "--partial", str(out / "partial.fasta")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    found = []
    for name in ("candidate.fasta", "partial.fasta"):
        path = out / name
        found.append(path.read_text() if path.exists() else None)
    return found[0], found[1]


def setup(tmp_path: Path) -> Path:
    directory = tmp_path / "go"
    directory.mkdir()
    return directory


def test_srp06a_the_first_complete_path_is_the_candidate(
        tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "complete", "graph1.2", ("p2", "C" * 20))
    path_file(go, "complete", "graph1.1", ("p1", "A" * 20))
    candidate, partial = choose(tmp_path)
    assert candidate == ">getorganelle:graph1.1\n" + "A" * 20 + "\n"
    assert partial is None


def test_srp06b_only_the_first_record_of_the_path(tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "complete", "graph1.1", ("p1", "ACGT" * 5),
              ("p1b", "T" * 20))
    candidate, partial = choose(tmp_path)
    assert candidate == ">getorganelle:graph1.1\n" + "ACGT" * 5 + "\n"


def test_srp06c_wrapped_sequences_are_joined(tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "complete", "graph1.1", ("p1", "A" * 10 + "\n" + "C" * 10))
    candidate, partial = choose(tmp_path)
    assert candidate == ">getorganelle:graph1.1\n" + "A" * 10 + "C" * 10 \
        + "\n"


def test_srp07a_scaffolds_only_are_the_partial_result(tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "scaffolds", "graph1.1", ("s1", "A" * 12), ("s2", "C" * 8))
    candidate, partial = choose(tmp_path)
    assert candidate is None
    assert partial == (">getorganelle:scaffolds.graph1.1:s1\n" + "A" * 12
                       + "\n>getorganelle:scaffolds.graph1.1:s2\n" + "C" * 8
                       + "\n")


def test_srp07b_a_complete_path_out_of_bounds_is_partial(
        tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "complete", "graph1.1", ("p1", "A" * 40))
    path_file(go, "complete", "graph1.2", ("p2", "C" * 40))
    candidate, partial = choose(tmp_path)
    assert candidate is None
    assert partial == (">getorganelle:complete.graph1.1:p1\n" + "A" * 40
                       + "\n>getorganelle:complete.graph1.2:p2\n" + "C" * 40
                       + "\n")


def test_srp07c_the_bounds_are_inclusive(tmp_path: Path) -> None:
    go = setup(tmp_path)
    path_file(go, "complete", "graph1.1", ("p1", "A" * 30))
    candidate, partial = choose(tmp_path)
    assert candidate is not None and partial is None
    go2 = tmp_path / "b"
    go2.mkdir()
    (go2 / "go").mkdir()
    path_file(go2 / "go", "complete", "graph1.1", ("p1", "A" * 10))
    candidate, partial = choose(go2)
    assert candidate is not None and partial is None


def test_srp07d_nothing_assembled_gives_an_empty_partial(
        tmp_path: Path) -> None:
    setup(tmp_path)
    candidate, partial = choose(tmp_path)
    assert candidate is None
    assert partial == ""
