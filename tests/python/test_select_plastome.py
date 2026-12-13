"""Tests for bin/select_plastome.py (ASM-02, D06).

Among the candidate plastomes of a sample, keep one: a tripartite layout
first, then an IR-less one, then the higher bait coverage (the largest
fraction of one bait plastome covered by the candidate's alignments),
then the length closer to --plastome-size, then assembler order, then
name.

Interface:
  select_plastome.py --candidates IN.tsv --fasta IN.fasta --paf BAIT.paf
                     --plastome-size N --assemblers a,b
                     --out OUT.fasta --table OUT.tsv
Candidates table: name, assembler, layout (tripartite, irless), length.
Output table: name, assembler, layout, length, bait, bait_coverage (four
decimals), selected (yes, no); rows sorted by name.
"""

import subprocess
import sys
from pathlib import Path
from typing import Optional

import select_plastome as sp

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "select_plastome.py"
HEADER = ["name", "assembler", "layout", "length", "bait", "bait_coverage",
          "selected"]


def paf(query: str, qlen: int, target: str, tlen: int, ts: int,
        te: int) -> str:
    span = te - ts
    return (f"{query}\t{qlen}\t0\t{span}\t+\t{target}\t{tlen}\t{ts}\t{te}\t"
            f"{span}\t{span}\t60\ttp:A:P\n")


def run(tmp_path: Path, candidates: list[tuple[str, str, str, int]],
        hits: str, size: str = "1000", assemblers: str = "flye,oatk"
        ) -> tuple[subprocess.CompletedProcess, Optional[str],
                   list[list[str]]]:
    rows = ["name\tassembler\tlayout\tlength"]
    fasta = []
    for name, assembler, layout, length in candidates:
        rows.append(f"{name}\t{assembler}\t{layout}\t{length}")
        fasta.append(f">{name}\n{'A' * length}\n")
    (tmp_path / "c.tsv").write_text("\n".join(rows) + "\n")
    (tmp_path / "c.fasta").write_text("".join(fasta))
    (tmp_path / "b.paf").write_text(hits)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--candidates", str(tmp_path / "c.tsv"),
         "--fasta", str(tmp_path / "c.fasta"),
         "--paf", str(tmp_path / "b.paf"), "--plastome-size", size,
         "--assemblers", assemblers, "--out", str(tmp_path / "out.fasta"),
         "--table", str(tmp_path / "out.tsv")],
        capture_output=True, text=True)
    chosen = None
    table: list[list[str]] = []
    if result.returncode == 0:
        chosen = (tmp_path / "out.fasta").read_text().splitlines()[0][1:]
        table = [line.split("\t") for line in
                 (tmp_path / "out.tsv").read_text().splitlines()]
    return result, chosen, table


def test_asm02a_tripartite_beats_ir_less_whatever_the_coverage(
        tmp_path: Path) -> None:
    hits = (paf("flye:component_1", 1000, "B", 1000, 0, 500)
            + paf("oatk:component_1", 1000, "B", 1000, 0, 1000))
    result, chosen, _ = run(tmp_path, [
        ("flye:component_1", "flye", "tripartite", 1000),
        ("oatk:component_1", "oatk", "irless", 1000)], hits)
    assert result.returncode == 0, result.stderr
    assert chosen == "flye:component_1"


def test_asm02b_then_the_higher_bait_coverage(tmp_path: Path) -> None:
    hits = (paf("flye:component_1", 1000, "B", 1000, 0, 600)
            + paf("oatk:component_1", 1000, "B", 1000, 0, 900))
    _, chosen, table = run(tmp_path, [
        ("flye:component_1", "flye", "tripartite", 1000),
        ("oatk:component_1", "oatk", "tripartite", 1000)], hits)
    assert chosen == "oatk:component_1"
    assert table == [HEADER,
                     ["flye:component_1", "flye", "tripartite", "1000", "B",
                      "0.6000", "no"],
                     ["oatk:component_1", "oatk", "tripartite", "1000", "B",
                      "0.9000", "yes"]]


def test_asm02c_coverage_is_a_union_on_the_best_bait(tmp_path: Path) -> None:
    hits = (paf("c", 1000, "B1", 2000, 0, 800)
            + paf("c", 1000, "B1", 2000, 400, 1200)     # union 1200 / 2000
            + paf("c", 1000, "B2", 1000, 0, 500))       # 0.5
    _, _, table = run(tmp_path, [("c", "flye", "tripartite", 1000)], hits)
    assert table[1][4:6] == ["B1", "0.6000"]


def test_asm02d_then_the_length_closer_to_plastome_size(
        tmp_path: Path) -> None:
    hits = (paf("a", 900, "B", 1000, 0, 500)
            + paf("b", 1050, "B", 1000, 0, 500))
    _, chosen, _ = run(tmp_path, [("a", "flye", "tripartite", 900),
                                  ("b", "flye", "tripartite", 1050)], hits)
    assert chosen == "b"


def test_asm02e_then_assembler_order_then_name(tmp_path: Path) -> None:
    hits = (paf("z_flye", 1000, "B", 1000, 0, 500)
            + paf("a_oatk", 1000, "B", 1000, 0, 500)
            + paf("y_flye", 1000, "B", 1000, 0, 500))
    _, chosen, _ = run(tmp_path, [("a_oatk", "oatk", "tripartite", 1000),
                                  ("z_flye", "flye", "tripartite", 1000),
                                  ("y_flye", "flye", "tripartite", 1000)],
                       hits)
    assert chosen == "y_flye"
    _, chosen, _ = run(tmp_path, [("a_oatk", "oatk", "tripartite", 1000),
                                  ("z_flye", "flye", "tripartite", 1000)],
                       hits, assemblers="oatk,flye")
    assert chosen == "a_oatk"


def test_asm02f_a_candidate_without_bait_hit_has_zero_coverage(
        tmp_path: Path) -> None:
    _, chosen, table = run(tmp_path, [("c", "flye", "tripartite", 1000)], "")
    assert chosen == "c"
    assert table[1][4:] == ["", "0.0000", "yes"]


def test_asm02g_the_selected_sequence_is_written_whole(
        tmp_path: Path) -> None:
    run(tmp_path, [("a", "flye", "tripartite", 130),
                   ("b", "flye", "irless", 70)], "")
    text = (tmp_path / "out.fasta").read_text().splitlines()
    assert text[0] == ">a"
    assert "".join(text[1:]) == "A" * 130


def test_asm02h_no_candidate_is_an_error(tmp_path: Path) -> None:
    result, _, _ = run(tmp_path, [], "")
    assert result.returncode != 0
    assert "no candidate" in result.stderr


def test_asm02i_rank_key_helper() -> None:
    assert sp.layout_rank("tripartite") < sp.layout_rank("irless")
