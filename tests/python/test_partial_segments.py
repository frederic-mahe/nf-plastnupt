"""Tests for bin/partial_segments.py (ASM-03, D08).

With no candidate plastome, the sample fails and its partial result holds
the graph segments of every assembler:

  partial_segments.py --gfa ASSEMBLER=GRAPH.gfa [--gfa ...]
                      --fasta OUT.fasta --table OUT.tsv

Segments are written in the order of the --gfa arguments, then by segment
name, named ASSEMBLER:SEGMENT. The table has one row per segment:
segment, length, depth (the dp/DP tag, one decimal; empty without one) and
links (the number of distinct links touching the segment).
"""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "partial_segments.py"

GRAPH = ("S\tedge_2\tACGTACGTAC\tdp:i:30\n"
         "S\tedge_1\tGGGCCC\tdp:i:12\n"
         "S\tedge_3\t*\n"
         "L\tedge_1\t+\tedge_2\t+\t0M\n"
         "L\tedge_2\t-\tedge_1\t-\t0M\n"
         "L\tedge_2\t+\tedge_2\t-\t0M\n")
OTHER = "S\tutg1\tTTTT\tDP:f:7.34\n"


def run(tmp_path: Path, graphs: list[tuple[str, str]]
        ) -> tuple[subprocess.CompletedProcess, str, list[list[str]]]:
    args = []
    for i, (assembler, text) in enumerate(graphs):
        path = tmp_path / f"g{i}.gfa"
        path.write_text(text)
        args += ["--gfa", f"{assembler}={path}"]
    result = subprocess.run(
        [sys.executable, str(SCRIPT), *args,
         "--fasta", str(tmp_path / "out.fasta"),
         "--table", str(tmp_path / "out.tsv")],
        capture_output=True, text=True)
    fasta = ""
    table: list[list[str]] = []
    if result.returncode == 0:
        fasta = (tmp_path / "out.fasta").read_text()
        table = [line.split("\t") for line in
                 (tmp_path / "out.tsv").read_text().splitlines()]
    return result, fasta, table


def test_asm03a_segments_of_every_assembler_named_assembler_segment(
        tmp_path: Path) -> None:
    result, fasta, _ = run(tmp_path, [("flye", GRAPH), ("other", OTHER)])
    assert result.returncode == 0, result.stderr
    names = [line[1:] for line in fasta.splitlines() if line.startswith(">")]
    assert names == ["flye:edge_1", "flye:edge_2", "other:utg1"]
    assert ">flye:edge_1\nGGGCCC\n" in fasta


def test_asm03b_a_segment_without_sequence_is_left_out_of_the_fasta(
        tmp_path: Path) -> None:
    result, fasta, table = run(tmp_path, [("flye", GRAPH)])
    assert result.returncode == 0, result.stderr
    assert "edge_3" not in fasta
    assert ["flye:edge_3", "0", "", "0"] in table


def test_asm03c_the_table_gives_length_depth_and_links(
        tmp_path: Path) -> None:
    result, _, table = run(tmp_path, [("flye", GRAPH), ("other", OTHER)])
    assert result.returncode == 0, result.stderr
    assert table[0] == ["segment", "length", "depth", "links"]
    # edge_1-edge_2 written from both sides is one link; edge_2's
    # end-to-end self link is another
    assert table[1:] == [["flye:edge_1", "6", "12.0", "1"],
                         ["flye:edge_2", "10", "30.0", "2"],
                         ["flye:edge_3", "0", "", "0"],
                         ["other:utg1", "4", "7.3", "0"]]


def test_asm03d_an_empty_graph_gives_a_header_only(tmp_path: Path) -> None:
    result, fasta, table = run(tmp_path, [("flye", "")])
    assert result.returncode == 0, result.stderr
    assert fasta == ""
    assert table == [["segment", "length", "depth", "links"]]
