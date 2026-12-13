#!/usr/bin/env python3
"""Validate and normalise an nf-plastnupt samplesheet (SS-01..SS-07).

Adapted from nf-mitonumt's parser (its commit 689fcbf): no column for the
translation table, plastids use table 11 (D04).

Input: a CSV or TSV file (the separator is detected from the header line)
with the columns

    sample, biosample, platform, reads_1   required
    reads_2                                optional

Output (stdout): one TSV row per sample, in input order, with the columns

    sample, biosample, platform, reads_1, reads_2,
    sr_reads_1, sr_reads_2, sr_platform

Paths are absolute (relative ones resolve against the samplesheet's
directory). A sample given as one long-read row plus one short-read row
(a long+short sample, SS-05) becomes a single row: the long reads in
reads_1, the short reads in sr_reads_1/sr_reads_2, and the long-read
platform in `platform`.

Every problem is reported, not only the first one: main.nf runs this script
at startup and folds its errors into one "Parameter validation failed"
report (WF-03). Errors go to stderr as `ERROR: ...` lines (exit status 1),
warnings as `WARNING: ...` lines (exit status 0).

Standard library only: main.nf runs it on the launch host, before any
process (and so any container) exists.
"""

import argparse
import csv
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

REQUIRED_COLUMNS = ["sample", "biosample", "platform", "reads_1"]
OPTIONAL_COLUMNS = ["reads_2"]

LONG_READ_PLATFORMS = ["ont", "pacbio_clr", "pacbio_hifi"]
SHORT_READ_PLATFORMS = ["illumina"]
PLATFORMS = LONG_READ_PLATFORMS + SHORT_READ_PLATFORMS

# The sample name becomes a file-name prefix and a directory name (SS-03).
SAMPLE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")

OUTPUT_COLUMNS = ["sample", "biosample", "platform", "reads_1", "reads_2",
                  "sr_reads_1", "sr_reads_2", "sr_platform"]


@dataclass
class InputRow:
    """One validated samplesheet line."""

    line: int
    sample: str
    biosample: str
    platform: str
    reads_1: str
    reads_2: str


@dataclass
class Sample:
    """One normalised sample (one output row)."""

    sample: str
    biosample: str
    platform: str
    reads_1: str
    reads_2: str
    sr_reads_1: str = ""
    sr_reads_2: str = ""
    sr_platform: str = ""

    @property
    def long_and_short(self) -> bool:
        return self.sr_reads_1 != ""


@dataclass
class Result:
    rows: list[Sample] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def resolve_reads(text: str, base: Path) -> Path:
    """Absolute, normalised path; relative ones resolve against *base*.

    normpath, not resolve(): `..` is folded but symlinks are kept, so a
    path the user gave through a link is reported the way they wrote it.
    """
    path = Path(text)
    return Path(os.path.normpath(path if path.is_absolute() else base / path))


def read_table(path: Path, errors: list[str]) -> list[tuple[int, list[str]]]:
    """Return (line number, cells) for the header and every non-blank line.

    The separator is a tab when the header line holds one, else a comma
    (SS-01). A UTF-8 byte-order mark (spreadsheet exports) is dropped.
    """
    try:
        text = path.read_text(encoding="utf-8-sig")
    except OSError as exc:
        errors.append(f"cannot read the samplesheet '{path}': "
                      f"{exc.strerror}")
        return []
    except UnicodeDecodeError:
        errors.append(f"the samplesheet '{path}' is not UTF-8 text")
        return []
    lines = text.splitlines()
    if not lines or not lines[0].strip():
        errors.append(f"the samplesheet '{path}' is empty (no header line)")
        return []
    delimiter = "\t" if "\t" in lines[0] else ","
    table = []
    for number, cells in enumerate(csv.reader(lines, delimiter=delimiter),
                                   start=1):
        if not any(cell.strip() for cell in cells):
            continue
        table.append((number, [cell.strip() for cell in cells]))
    return table


def check_header(header: list[str], errors: list[str]) -> bool:
    ok = True
    seen: set[str] = set()
    for name in header:
        if name in seen:
            errors.append(f"line 1: duplicated column '{name}'")
            ok = False
        seen.add(name)
        if name not in REQUIRED_COLUMNS + OPTIONAL_COLUMNS:
            errors.append(
                f"line 1: unknown column '{name}' (allowed: "
                f"{', '.join(REQUIRED_COLUMNS + OPTIONAL_COLUMNS)})")
            ok = False
    for name in REQUIRED_COLUMNS:
        if name not in seen:
            errors.append(f"line 1: missing required column '{name}'")
            ok = False
    return ok


def check_row(number: int, record: dict[str, str], base: Path,
              errors: list[str]) -> Optional[InputRow]:
    """Validate one line; append its errors and return it when valid."""
    before = len(errors)
    where = f"line {number}"

    sample = record["sample"]
    if not SAMPLE_RE.fullmatch(sample):
        errors.append(
            f"{where}: sample '{sample}' must match "
            f"^[A-Za-z0-9][A-Za-z0-9_.-]*$ (it becomes a file name)")

    platform = record["platform"]
    if platform not in PLATFORMS:
        errors.append(f"{where}: platform '{platform}' is not one of "
                      f"{', '.join(PLATFORMS)}")

    reads_1 = ""
    if not record["reads_1"]:
        errors.append(f"{where}: reads_1 is empty")
    else:
        path = resolve_reads(record["reads_1"], base)
        if not path.is_file():
            errors.append(f"{where}: reads_1 file '{record['reads_1']}' "
                          f"does not exist (looked for {path})")
        reads_1 = str(path)

    reads_2 = ""
    if record["reads_2"]:
        if platform in LONG_READ_PLATFORMS:
            errors.append(f"{where}: reads_2 is only allowed for paired "
                          f"short reads, not for platform '{platform}'")
        else:
            path = resolve_reads(record["reads_2"], base)
            if not path.is_file():
                errors.append(f"{where}: reads_2 file "
                              f"'{record['reads_2']}' does not exist "
                              f"(looked for {path})")
            reads_2 = str(path)

    if len(errors) > before:
        return None
    return InputRow(number, sample, record["biosample"], platform,
                    reads_1, reads_2)


def combine(name: str, rows: list[InputRow], force_combine: bool,
            result: Result) -> Optional[Sample]:
    """Turn the rows of one sample into one Sample (SS-05, SS-06)."""
    longs = [r for r in rows if r.platform in LONG_READ_PLATFORMS]
    shorts = [r for r in rows if r.platform in SHORT_READ_PLATFORMS]
    lines = ", ".join(str(r.line) for r in rows)
    if len(longs) > 1:
        result.errors.append(
            f"sample '{name}' has more than one long-read row (lines "
            f"{lines}); a sample takes at most one long-read and one "
            f"short-read row")
        return None
    if len(shorts) > 1:
        result.errors.append(
            f"sample '{name}' has more than one short-read row (lines "
            f"{lines}); a sample takes at most one long-read and one "
            f"short-read row")
        return None
    if len(rows) == 1:
        row = rows[0]
        return Sample(row.sample, row.biosample, row.platform, row.reads_1,
                      row.reads_2)

    long_row, short_row = longs[0], shorts[0]
    same = long_row.biosample == short_row.biosample
    if not same or not long_row.biosample:
        detail = (f"'{long_row.biosample}' and '{short_row.biosample}'"
                  if long_row.biosample or short_row.biosample
                  else "both empty")
        message = (f"sample '{name}' combines long and short reads from "
                   f"rows whose biosample differs or is empty ({detail})")
        if not force_combine:
            result.errors.append(
                message + "; a long+short sample needs reads of one "
                "individual. Set --force_combine to combine them anyway")
            return None
        result.warnings.append(message + "; combined because "
                               "--force_combine is set")
    return Sample(name, long_row.biosample or short_row.biosample,
                  long_row.platform, long_row.reads_1, "",
                  sr_reads_1=short_row.reads_1, sr_reads_2=short_row.reads_2,
                  sr_platform=short_row.platform)


def parse_samplesheet(path: Path, force_combine: bool) -> Result:
    result = Result()
    table = read_table(path, result.errors)
    if not table:
        return result
    _, header = table[0]
    if not check_header(header, result.errors):
        return result
    if len(table) == 1:
        result.errors.append(f"the samplesheet '{path}' has no sample rows")
        return result

    base = path.resolve().parent
    groups: dict[str, list[InputRow]] = {}
    for number, cells in table[1:]:
        if len(cells) != len(header):
            result.errors.append(
                f"line {number}: {len(cells)} cells for {len(header)} "
                f"columns")
            continue
        record = {name: "" for name in OPTIONAL_COLUMNS}
        record.update(zip(header, cells))
        row = check_row(number, record, base, result.errors)
        if row is not None:
            groups.setdefault(row.sample, []).append(row)

    for name, rows in groups.items():   # dicts keep insertion order
        sample = combine(name, rows, force_combine, result)
        if sample is not None:
            result.rows.append(sample)
    if result.errors:
        result.rows = []
    return result


def render(rows: list[Sample]) -> str:
    lines = ["\t".join(OUTPUT_COLUMNS)]
    for row in rows:
        lines.append("\t".join([row.sample, row.biosample, row.platform,
                                row.reads_1, row.reads_2, row.sr_reads_1,
                                row.sr_reads_2, row.sr_platform]))
    return "\n".join(lines) + "\n"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("samplesheet", type=Path)
    parser.add_argument("--force-combine", action="store_true",
                        help="combine long and short rows even when their "
                        "biosample differs")
    args = parser.parse_args(argv)
    result = parse_samplesheet(args.samplesheet, args.force_combine)
    for message in result.errors:
        print(f"ERROR: {message}", file=sys.stderr)
    for message in result.warnings:
        print(f"WARNING: {message}", file=sys.stderr)
    if result.errors:
        return 1
    sys.stdout.write(render(result.rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
