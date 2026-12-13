"""Tests for bin/sync_ir.py (POL-03, D16).

After polishing, the IR pair is found again from the self-alignment
(the LAY-03 rule); IRb is the copy that follows the LSC. IRa is replaced
by the reverse complement of IRb, and the differences between the copies
are listed from the cs tag of the alignment whose target is IRb (cs ops
run along IRb; query bases are on IRb's strand).

Interface:
  sync_ir.py --fasta IN.fasta --paf SELF.paf --min-ir-length N
             --out OUT.fasta --coords OUT.tsv --differences OUT.tsv
Differences: position (1-based on the sequence, on IRb), type (sub, ins,
del), irb, ira. Coordinates: the find_inverted_repeat.py table, on the
output sequence. Without an IR, the sequence goes on unchanged, with a
warning, and the coordinates say ir_source none.
"""

import random
import subprocess
import sys
from pathlib import Path

import sync_ir

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "sync_ir.py"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rc(seq: str) -> str:
    return seq.translate(str.maketrans(COMP))[::-1]


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


LSC = random_seq(3000, 1)
IR = random_seq(1000, 2)
SSC = random_seq(1000, 3)


def polished(ira_on_irb_strand: str) -> str:
    """Mid-LSC start (LAY-04): LSC half, IRb, SSC, IRa, LSC half."""
    return LSC[1500:] + IR + SSC + rc(ira_on_irb_strand) + LSC[:1500]


def hit(n: int, qs: int, qe: int, ts: int, te: int, cs: str,
        strand: str = "-") -> str:
    block = max(qe - qs, te - ts)
    return (f"pt\t{n}\t{qs}\t{qe}\t{strand}\tpt\t{n}\t{ts}\t{te}\t"
            f"{block - 1}\t{block}\t60\ttp:A:P\tcs:Z:{cs}\n")


def self_paf(n: int, ira_len: int, cs: str) -> str:
    irb = (1500, 2500)
    ira = (3500, 3500 + ira_len)
    return (hit(n, 0, n, 0, n, f":{n}", "+")
            # target IRa: its cs runs along IRa, not used
            + hit(n, irb[0], irb[1], ira[0], ira[1], ":1")
            + hit(n, ira[0], ira[1], irb[0], irb[1], cs))


def run(tmp_path: Path, seq: str, paf: str
        ) -> tuple[subprocess.CompletedProcess, str, list[list[str]],
                   list[list[str]]]:
    (tmp_path / "in.fasta").write_text(f">pt\n{seq}\n")
    (tmp_path / "self.paf").write_text(paf)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "in.fasta"),
         "--paf", str(tmp_path / "self.paf"), "--min-ir-length", "900",
         "--out", str(tmp_path / "out.fasta"),
         "--coords", str(tmp_path / "coords.tsv"),
         "--differences", str(tmp_path / "diff.tsv")],
        capture_output=True, text=True)
    out = ""
    coords: list[list[str]] = []
    diffs: list[list[str]] = []
    if result.returncode == 0:
        out = "".join((tmp_path / "out.fasta").read_text().splitlines()[1:])
        coords = [line.split("\t") for line in
                  (tmp_path / "coords.tsv").read_text().splitlines()]
        diffs = [line.split("\t") for line in
                 (tmp_path / "diff.tsv").read_text().splitlines()]
    return result, out, coords, diffs


def test_pol03a_identical_copies_are_left_as_they_are(tmp_path: Path) -> None:
    seq = polished(IR)
    result, out, coords, diffs = run(tmp_path, seq,
                                     self_paf(6000, 1000, ":1000"))
    assert result.returncode == 0, result.stderr
    assert out == seq
    assert diffs == [["position", "type", "irb", "ira"]]
    assert coords[1] == ["pt", "6000", "3000", "1000", "1000", "1501",
                         "2500", "3501", "4500", "sequence"]


def test_pol03b_a_substitution_in_ira_is_undone_and_listed(
        tmp_path: Path) -> None:
    base = IR[100]
    other = "A" if base != "A" else "C"
    seq = polished(IR[:100] + other + IR[101:])
    cs = f":100*{base.lower()}{other.lower()}:899"
    _, out, _, diffs = run(tmp_path, seq, self_paf(6000, 1000, cs))
    assert out == polished(IR)
    assert diffs[1:] == [["1601", "sub", base, other]]


def test_pol03c_a_base_missing_from_ira_is_restored(tmp_path: Path) -> None:
    seq = polished(IR[:200] + IR[201:])
    cs = f":200-{IR[200].lower()}:799"
    _, out, coords, diffs = run(tmp_path, seq, self_paf(5999, 999, cs))
    assert out == polished(IR)
    assert len(out) == 6000
    assert coords[1][1] == "6000"
    assert diffs[1:] == [["1701", "del", IR[200], ""]]


def test_pol03d_an_extra_base_in_ira_is_removed(tmp_path: Path) -> None:
    seq = polished(IR[:300] + "G" + IR[300:])
    cs = ":300+g:700"
    _, out, _, diffs = run(tmp_path, seq, self_paf(6001, 1001, cs))
    assert out == polished(IR)
    assert diffs[1:] == [["1801", "ins", "", "G"]]


def test_pol03e_no_ir_found_again_goes_on_unchanged_with_a_warning(
        tmp_path: Path) -> None:
    seq = random_seq(5000, 9)
    result, out, coords, diffs = run(tmp_path, seq,
                                     hit(5000, 0, 5000, 0, 5000, ":5000",
                                         "+"))
    assert result.returncode == 0, result.stderr
    assert out == seq
    assert "IR not found" in result.stderr
    assert coords[1][-1] == "none"
    assert len(diffs) == 1


def test_pol03f_the_mirror_alignment_alone_gives_the_same_differences(
        tmp_path: Path) -> None:
    """minimap2 may report only the alignment whose target is IRa: its cs
    runs along IRa and is read backwards."""
    base = IR[100]
    other = "A" if base != "A" else "C"
    seq = polished(IR[:100] + other + IR[101:])
    comp = {"a": "t", "c": "g", "g": "c", "t": "a"}
    mirror = f":899*{comp[other.lower()]}{comp[base.lower()]}:100"
    paf = (hit(6000, 0, 6000, 0, 6000, ":6000", "+")
           + hit(6000, 1500, 2500, 3500, 4500, mirror))
    _, out, _, diffs = run(tmp_path, seq, paf)
    assert out == polished(IR)
    assert diffs[1:] == [["1601", "sub", base, other]]


def test_pol03g_invert_cs_swaps_insertions_and_deletions() -> None:
    assert sync_ir.invert_cs(":10+ac:5-g:3*ag") == "*ct:3+c:5-gt:10"
