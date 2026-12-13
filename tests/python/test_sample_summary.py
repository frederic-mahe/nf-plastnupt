"""Tests for bin/sample_summary.py and bin/run_summary.py (RPT-01, RPT-02,
D24).

  sample_summary.py --sample ID --platform P --plastome FASTA
                    [--layout T] [--nanoq T] [--classes T] [--depth T]
                    [--junctions T] [--candidates T] [--isomers T] [--gff T]
                    [--trnascan T]
                    --out OUT.tsv
  run_summary.py --samples SAMPLES.tsv [--summary T ...] --out OUT.tsv
"""

import subprocess
import sys
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
COLUMNS = ["sample", "platform", "status", "length", "layout", "lsc", "ir",
           "ssc", "ir_differences", "ir_source", "strand_marker",
           "ssc_marker", "filtered_reads", "plastid_reads",
           "nupt_like_reads", "low_identity_reads", "partial_reads",
           "unmapped_reads", "mean_depth", "median_depth", "min_depth",
           "nupt_junctions", "nupt_candidates",
           "isomer_a_spanning", "isomer_b_spanning", "genes", "cds",
           "trnas", "rrnas", "trnascan_trnas"]

LAYOUT = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t12\t6\t2\t2\t7\t9\t11\t1\tgraph\t1\tpsbA\tycf1\n")
IRLESS = ("sample\tlength\tlsc\tir\tssc\tjlb\tjsb\tjsa\tjla\tir_source\t"
          "ir_differences\tstrand\tssc_marker\n"
          "S\t12\t12\t0\t0\t\t\t\t\tnone\t\tpsbA\t\n")
NANOQ = ("Nanoq Read Summary\n====================\n\n"
         "Number of reads:      1,234\nNumber of bases:      5678\n")
CLASSES = ("class\treads\nplastid\t50\nNUPT_like\t4\nlow_identity\t3\n"
           "partial\t2\nunmapped\t1\n")
JUNCTIONS = ("read\tside\tbreakpoint\tstrand\tflank_length\tidentity\tin_ir\t"
             "ir_position\tflank_depth\nr1\tleft\t5\t+\t900\t0.97\tno\t\t\n"
             "r2\tright\t8\t-\t800\t0.96\tyes\t8\t\n")
CANDIDATES = ("id\tbreakpoint\tstrand\tside\treads\tflank_length\tflank_depth"
              "\tin_ir\nNUPT_0001\t5\t+\tleft\t1\t900\t\tno\n")
DEPTH = "mean_depth\tmedian_depth\tmin_depth\n41.7\t40\t3\n"
ISOMERS = "isomer\tirb_spanning\tira_spanning\nA\t4\t1\nB\t1\t3\n"
GFF = ("##gff-version 3\n"
       "S\t.\tgene\t1\t4\t.\t+\t.\tID=g1;gene=psbA\n"
       "S\t.\tCDS\t1\t4\t.\t+\t.\tID=c1;gene=psbA\n"
       "S\t.\tgene\t5\t6\t.\t+\t.\tID=g2;gene=rps12\n"
       "S\t.\tgene\t9\t10\t.\t-\t.\tID=g3;gene=rps12\n"
       "S\t.\tCDS\t5\t6\t.\t+\t.\tID=c2;gene=rps12\n"
       "S\t.\tgene\t7\t8\t.\t+\t.\tID=g4;gene=trnH-GUG\n"
       "S\t.\ttRNA\t7\t8\t.\t+\t.\tID=t4;gene=trnH-GUG\n"
       "S\t.\tgene\t11\t12\t.\t+\t.\tID=g5;gene=rrn16\n"
       "S\t.\trRNA\t11\t12\t.\t+\t.\tID=r5;gene=rrn16\n"
       "S\t.\trepeat_region\t7\t8\t.\t+\t.\tID=x;gene=IR-1\n")
TRNASCAN = ("Sequence\t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf\t\t\n"
            "Name    \ttRNA #\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\t"
            "Note\n--------\t------\t-----\t------\t----\t-----\t-----\t----\t"
            "------\t------\n"
            "S\t1\t7\t8\tHis\tGTG\t0\t0\t60.1\t\n"
            "S\t2\t9\t10\tLys\tTTT\t0\t0\t50.2\t\n")


def summary(tmp_path: Path, **inputs: str) -> dict[str, str]:
    (tmp_path / "p.fa").write_text(">S length=12\nACGTACGTACGT\n")
    args = [sys.executable, str(BIN / "sample_summary.py"), "--sample", "S",
            "--platform", "ont", "--plastome", str(tmp_path / "p.fa"),
            "--out", str(tmp_path / "s.tsv")]
    for name, text in inputs.items():
        (tmp_path / name).write_text(text)
        args += [f"--{name}", str(tmp_path / name)]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [line.split("\t") for line in
            (tmp_path / "s.tsv").read_text().splitlines()]
    assert rows[0] == COLUMNS
    assert len(rows) == 2
    return dict(zip(rows[0], rows[1]))


# ------------------------------------------------------------------ RPT-01

def test_rpt01a_every_column_from_a_long_path_sample(tmp_path: Path) -> None:
    row = summary(tmp_path, layout=LAYOUT, nanoq=NANOQ, classes=CLASSES,
                  depth=DEPTH, junctions=JUNCTIONS, candidates=CANDIDATES,
                  isomers=ISOMERS, gff=GFF, trnascan=TRNASCAN)
    assert row == {
        "sample": "S", "platform": "ont", "status": "ok", "length": "12",
        "layout": "tripartite", "lsc": "6", "ir": "2", "ssc": "2",
        "ir_differences": "1", "ir_source": "graph",
        "strand_marker": "psbA", "ssc_marker": "ycf1",
        "filtered_reads": "1234", "plastid_reads": "50",
        "nupt_like_reads": "4", "low_identity_reads": "3",
        "partial_reads": "2", "unmapped_reads": "1",
        "mean_depth": "41.7", "median_depth": "40", "min_depth": "3",
        "nupt_junctions": "2", "nupt_candidates": "1",
        "isomer_a_spanning": "5", "isomer_b_spanning": "4",
        "genes": "4", "cds": "2", "trnas": "1", "rrnas": "1",
        "trnascan_trnas": "2"}


def test_rpt01b_a_short_path_sample_has_empty_columns(
        tmp_path: Path) -> None:
    row = summary(tmp_path)
    assert row["length"] == "12"
    assert row["status"] == "ok"
    assert all(row[c] == "" for c in COLUMNS[4:])


def test_rpt01c_an_irless_layout(tmp_path: Path) -> None:
    row = summary(tmp_path, layout=IRLESS)
    assert (row["layout"], row["lsc"], row["ir"], row["ssc"],
            row["ir_differences"], row["ssc_marker"]) == \
        ("irless", "12", "0", "0", "", "")


def test_rpt01d_empty_reports_count_zero(tmp_path: Path) -> None:
    row = summary(tmp_path, junctions=JUNCTIONS.splitlines(True)[0],
                  candidates=CANDIDATES.splitlines(True)[0],
                  trnascan=TRNASCAN.split("S\t1")[0])
    assert (row["nupt_junctions"], row["nupt_candidates"],
            row["trnascan_trnas"]) == ("0", "0", "0")


# ------------------------------------------------------------------ RPT-02

def gather(tmp_path: Path, samples: str, *summaries: str) -> list[str]:
    (tmp_path / "samples.tsv").write_text(samples)
    args = [sys.executable, str(BIN / "run_summary.py"),
            "--samples", str(tmp_path / "samples.tsv"),
            "--out", str(tmp_path / "run.tsv")]
    for k, text in enumerate(summaries):
        (tmp_path / f"{k}.tsv").write_text(text)
        args += ["--summary", str(tmp_path / f"{k}.tsv")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return (tmp_path / "run.tsv").read_text().splitlines()


def one_row(sample: str, platform: str) -> str:
    cells = [sample, platform, "ok"] + ["7"] * (len(COLUMNS) - 3)
    return "\t".join(COLUMNS) + "\n" + "\t".join(cells) + "\n"


def test_rpt02a_rows_sorted_failed_samples_included(tmp_path: Path) -> None:
    lines = gather(tmp_path, "b\tont\na\tillumina\nc\tpacbio_hifi\n",
                   one_row("c", "pacbio_hifi"), one_row("a", "illumina"))
    assert lines[0] == "\t".join(COLUMNS)
    assert [line.split("\t")[:3] for line in lines[1:]] == [
        ["a", "illumina", "ok"], ["b", "ont", "failed"],
        ["c", "pacbio_hifi", "ok"]]
    failed = lines[2].split("\t")
    assert len(failed) == len(COLUMNS)
    assert failed[3:] == [""] * (len(COLUMNS) - 3)


def test_rpt02b_same_bytes_whatever_the_order(tmp_path: Path) -> None:
    first = gather(tmp_path, "a\tont\nb\tont\n", one_row("a", "ont"),
                   one_row("b", "ont"))
    second = gather(tmp_path, "b\tont\na\tont\n", one_row("b", "ont"),
                    one_row("a", "ont"))
    assert first == second


def test_rpt02c_no_summary_at_all(tmp_path: Path) -> None:
    lines = gather(tmp_path, "a\tont\n")
    assert len(lines) == 2
    assert lines[1].split("\t")[:3] == ["a", "ont", "failed"]


def test_rpt02d_a_summary_for_an_unknown_sample_is_an_error(
        tmp_path: Path) -> None:
    (tmp_path / "samples.tsv").write_text("a\tont\n")
    (tmp_path / "x.tsv").write_text(one_row("z", "ont"))
    result = subprocess.run(
        [sys.executable, str(BIN / "run_summary.py"),
         "--samples", str(tmp_path / "samples.tsv"),
         "--summary", str(tmp_path / "x.tsv"),
         "--out", str(tmp_path / "run.tsv")],
        capture_output=True, text=True)
    assert result.returncode != 0
    assert "'z'" in result.stderr


# ------------------------------------------------------------------ SRP-12

def test_srp12a_both_read_files_are_counted(tmp_path: Path) -> None:
    (tmp_path / "p.fa").write_text(">S\nACGTACGTACGT\n")
    (tmp_path / "r1.txt").write_text(NANOQ)
    (tmp_path / "r2.txt").write_text(NANOQ.replace("1,234", "1,230"))
    result = subprocess.run(
        [sys.executable, str(BIN / "sample_summary.py"), "--sample", "S",
         "--platform", "illumina", "--plastome", str(tmp_path / "p.fa"),
         "--nanoq", str(tmp_path / "r1.txt"), str(tmp_path / "r2.txt"),
         "--out", str(tmp_path / "s.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    header, row = (tmp_path / "s.tsv").read_text().splitlines()
    assert dict(zip(header.split("\t"), row.split("\t")))[
        "filtered_reads"] == "2464"
