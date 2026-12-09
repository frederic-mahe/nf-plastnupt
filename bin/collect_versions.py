#!/usr/bin/env python3
"""Collect per-process tool versions into software_versions.yml (PRV-01).

Every module writes a `versions.tsv` with one line per tool it ran:

    <task.process><TAB><tool><TAB><raw version output>

The raw text is whatever the tool prints for its version (`2.9.7-b1800`,
`medaka 2.2.2`, `Python 3.12.12`); the first MAJOR.MINOR[.PATCH...] token
is kept. A tool that printed nothing recognisable is recorded as `n/a`
rather than dropped: a missing line would read as "not used", which is a
different claim. Under -stub-run every tool is `n/a`.

Output: YAML, grouped by process (the last component of task.process, so
MITONUMT:ASSEMBLE:FLYE_ASSEMBLE becomes FLYE_ASSEMBLE), processes and
tools sorted, then a `Workflow` block (nf-mitonumt, Nextflow) from the
--workflow options. Standard library only.

Adapted from nf-pore2taxa's bin/collect_versions.py.
"""

import argparse
import re
import sys
from typing import Iterable, Optional

_VERSION_RE = re.compile(r"\d+\.\d+(?:\.\d+)*")

UNKNOWN = "n/a"


def extract_version(raw: str) -> str:
    """Return the first MAJOR.MINOR[.PATCH...] token, or "n/a"."""
    match = _VERSION_RE.search(raw)
    return match.group(0) if match else UNKNOWN


def collect(lines: Iterable[str]) -> dict[str, dict[str, str]]:
    """Group `process<TAB>tool<TAB>raw` lines by short process name.

    Lines repeat (one per task of a process) and collapse. Two different
    versions of one tool in one process are both kept, comma-separated: it
    should not happen, and hiding it would be worse than showing it.
    """
    found: dict[str, dict[str, set[str]]] = {}
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 3:
            continue
        process, tool, raw = (f.strip() for f in fields)
        if not process or not tool:
            continue
        short = process.split(":")[-1]
        found.setdefault(short, {}).setdefault(tool, set()).add(
            extract_version(raw))
    return {process: {tool: ", ".join(sorted(versions))
                      for tool, versions in tools.items()}
            for process, tools in found.items()}


def to_yaml(grouped: dict[str, dict[str, str]],
            workflow: dict[str, str]) -> str:
    out = []
    for process in sorted(grouped):
        out.append(f"{process}:\n")
        for tool in sorted(grouped[process]):
            out.append(f"  {tool}: {grouped[process][tool]}\n")
    if workflow:
        out.append("Workflow:\n")
        for name in sorted(workflow):
            out.append(f"  {name}: {workflow[name]}\n")
    return "".join(out)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("files", nargs="*",
                        help="versions.tsv fragments (default: stdin)")
    parser.add_argument("--workflow", action="append", default=[],
                        metavar="NAME=VERSION",
                        help="an entry of the Workflow block")
    args = parser.parse_args(argv)
    lines: list[str] = []
    if args.files:
        for path in args.files:
            with open(path, encoding="utf-8") as handle:
                lines.extend(handle.readlines())
    else:
        lines = sys.stdin.readlines()
    workflow = dict(entry.split("=", 1) for entry in args.workflow
                    if "=" in entry)
    sys.stdout.write(to_yaml(collect(lines), workflow))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
