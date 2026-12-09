"""Tests for bin/extract_flanks.py (NPT-03).

The uncovered ends of the NUPT_like reads (at least --min-flank long) are
written as FASTA records READ:left and READ:right, sorted by name; their
depth is measured by bin/flank_depth.py (test_flank_depth.py).

Interface:
  extract_flanks.py --reads READS.fastq[.gz] --classes CLASSES.tsv
                    --min-flank N --out FLANKS.fasta
"""

import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "extract_flanks.py"
HEADER = ("read\tlength\tcovered_bp\tcovered_fraction\tmatches\tidentity\t"
          "left_uncovered\tright_uncovered\tclass\n")


def class_row(read: str, length: int, left: int, right: int,
              cls: str = "NUPT_like") -> str:
    covered = length - left - right
    return (f"{read}\t{length}\t{covered}\t{covered / length:.4f}\t"
            f"{covered}\t0.9600\t{left}\t{right}\t{cls}\n")


def fastq(records: dict[str, str]) -> str:
    return "".join(f"@{name} runid=x\n{seq}\n+\n{'I' * len(seq)}\n"
                   for name, seq in records.items())


def run(tmp_path: Path, reads: str, classes: str, gz: bool = False
        ) -> tuple[subprocess.CompletedProcess, list[tuple[str, str]]]:
    path = tmp_path / ("reads.fastq.gz" if gz else "reads.fastq")
    if gz:
        with gzip.open(path, "wt") as handle:
            handle.write(reads)
    else:
        path.write_text(reads)
    (tmp_path / "classes.tsv").write_text(HEADER + classes)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--reads", str(path),
         "--classes", str(tmp_path / "classes.tsv"), "--min-flank", "500",
         "--out", str(tmp_path / "flanks.fasta")],
        capture_output=True, text=True)
    records: list[tuple[str, str]] = []
    if result.returncode == 0:
        for chunk in (tmp_path / "flanks.fasta").read_text().split(">")[1:]:
            name, _, seq = chunk.partition("\n")
            records.append((name, seq.replace("\n", "")))
    return result, records


SEQ = "A" * 600 + "C" * 1800 + "G" * 700


def test_npt03a_left_and_right_flanks_are_cut(tmp_path: Path) -> None:
    result, records = run(tmp_path, fastq({"r": SEQ}),
                          class_row("r", 3100, 600, 700))
    assert result.returncode == 0, result.stderr
    assert records == [("r:left", "A" * 600), ("r:right", "G" * 700)]


def test_npt03b_short_ends_and_other_classes_are_skipped(
        tmp_path: Path) -> None:
    reads = fastq({"short": SEQ, "pt": SEQ, "z": SEQ})
    classes = (class_row("short", 3100, 499, 0)
               + class_row("pt", 3100, 600, 700, cls="plastid")
               + class_row("z", 3100, 600, 0))
    _, records = run(tmp_path, reads, classes)
    assert [name for name, _ in records] == ["z:left"]


def test_npt03c_gzipped_reads_and_sorted_names(tmp_path: Path) -> None:
    reads = fastq({"b": SEQ, "a": SEQ})
    classes = class_row("b", 3100, 600, 0) + class_row("a", 3100, 0, 700)
    _, records = run(tmp_path, reads, classes, gz=True)
    assert [name for name, _ in records] == ["a:right", "b:left"]


def test_npt03d_a_read_length_mismatch_is_an_error(tmp_path: Path) -> None:
    result, _ = run(tmp_path, fastq({"r": SEQ}),
                    class_row("r", 3000, 600, 700))
    assert result.returncode != 0
    assert "read r: length 3100, table says 3000" in result.stderr
