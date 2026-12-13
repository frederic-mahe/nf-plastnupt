"""Tests for bin/collect_versions.py (PRV-01).

software_versions.yml lists every tool that ran, with its version,
grouped by process.
"""

import subprocess
import sys
from pathlib import Path

import collect_versions as cv

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "collect_versions.py"


def test_prv01a_versions_are_extracted_from_raw_output() -> None:
    assert cv.extract_version("2.9.7-b1800") == "2.9.7"
    assert cv.extract_version("Python 3.12.12") == "3.12.12"
    assert cv.extract_version("medaka 2.2.2") == "2.2.2"
    assert cv.extract_version("v1.8.3") == "1.8.3"
    assert cv.extract_version("1.4") == "1.4"


def test_prv01b_nothing_recognisable_is_na_not_dropped() -> None:
    assert cv.extract_version("") == "n/a"
    assert cv.extract_version("n/a") == "n/a"
    assert cv.extract_version("bash: flye: command not found") == "n/a"


def test_prv01c_grouped_by_process_short_name() -> None:
    lines = [
        "MITONUMT:ASSEMBLE:FLYE_ASSEMBLE\tflye\t2.9.7-b1800\n",
        "MITONUMT:ASSEMBLE:FLYE_ASSEMBLE\tflye\t2.9.7-b1800\n",
        "MITONUMT:POLISH:MEDAKA_CONSENSUS\tmedaka\tmedaka 2.2.2\n",
        "MITONUMT:POLISH:MINIMAP2_RACON1\tminimap2\t2.31-r1302\n",
    ]
    grouped = cv.collect(lines)
    assert grouped == {
        "FLYE_ASSEMBLE": {"flye": "2.9.7"},
        "MEDAKA_CONSENSUS": {"medaka": "2.2.2"},
        "MINIMAP2_RACON1": {"minimap2": "2.31"},
    }


def test_prv01d_yaml_is_sorted_and_deterministic() -> None:
    grouped = {"ZED": {"b": "1.0", "a": "2.0"}, "ALPHA": {"x": "n/a"}}
    workflow = {"nf-mitonumt": "0.1.0dev", "nextflow": "26.04.4"}
    text = cv.to_yaml(grouped, workflow)
    assert text == (
        "ALPHA:\n"
        "  x: n/a\n"
        "ZED:\n"
        "  a: 2.0\n"
        "  b: 1.0\n"
        "Workflow:\n"
        "  nextflow: 26.04.4\n"
        "  nf-mitonumt: 0.1.0dev\n")


def test_prv01e_two_versions_of_one_tool_in_one_process_are_both_kept(
        ) -> None:
    lines = ["P\tt\t1.0\n", "P\tt\t1.1\n"]
    assert cv.collect(lines) == {"P": {"t": "1.0, 1.1"}}


def test_prv01f_malformed_lines_are_skipped() -> None:
    lines = ["\n", "only-a-name\n", "\tflye\t1.0\n", "P\t\t1.0\n"]
    assert cv.collect(lines) == {}


def test_prv01g_cli_reads_files_and_workflow_entries(tmp_path: Path) -> None:
    (tmp_path / "v1.tsv").write_text("A:B:FLYE_ASSEMBLE\tflye\t2.9.7\n")
    (tmp_path / "v2.tsv").write_text("A:B:RAVEN_ASSEMBLE\traven\t1.8.3\n")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--workflow", "nextflow=26.04.4",
         "--workflow", "nf-mitonumt=0.1.0dev",
         str(tmp_path / "v2.tsv"), str(tmp_path / "v1.tsv")],
        capture_output=True, text=True, check=True)
    assert proc.stdout == (
        "FLYE_ASSEMBLE:\n  flye: 2.9.7\n"
        "RAVEN_ASSEMBLE:\n  raven: 1.8.3\n"
        "Workflow:\n  nextflow: 26.04.4\n  nf-mitonumt: 0.1.0dev\n")
