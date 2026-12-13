#!/usr/bin/env python3
"""The run summary: one row per samplesheet sample (RPT-02, D24).

  run_summary.py --samples SAMPLES.tsv [--summary SAMPLE.tsv ...]
                 --out OUT.tsv

SAMPLES.tsv: sample<TAB>platform, one line per sample of the samplesheet.
Each --summary is a sample_summary.py table (header and one row). The
rows are written sorted by sample; a sample without a summary (it failed)
gets status "failed", its platform and every other column empty. The
header is sample_summary.py's. Standard library only.
"""

import argparse
import sys
from typing import Optional

from sample_summary import COLUMNS


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", required=True)
    parser.add_argument("--summary", action="append", default=[])
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    platforms: dict[str, str] = {}
    with open(args.samples) as handle:
        for line in handle:
            if line.strip():
                sample, platform = line.rstrip("\n").split("\t")[:2]
                platforms.setdefault(sample, platform)
    rows: dict[str, list[str]] = {}
    for path in args.summary:
        with open(path) as handle:
            lines = handle.read().splitlines()
        if lines[0].split("\t") != COLUMNS:
            print(f"run_summary.py: {path}: not a sample summary",
                  file=sys.stderr)
            return 1
        for line in lines[1:]:
            cells = line.split("\t")
            if cells[0] not in platforms:
                print(f"run_summary.py: {path}: sample '{cells[0]}' is not "
                      f"in {args.samples}", file=sys.stderr)
                return 1
            rows[cells[0]] = cells
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for sample in sorted(platforms):
            cells = rows.get(sample) or (
                [sample, platforms[sample], "failed"]
                + [""] * (len(COLUMNS) - 3))
            out.write("\t".join(cells) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
