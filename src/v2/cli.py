"""Deprecated: the old v2 CLI entry point.

Use the unified interface instead:
    python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked.csv

This module is a thin shim that forwards to it, so old commands keep
working. It prints a deprecation warning to stderr on every run
except --version.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from src.cli import VERSION as CLI_VERSION
from src.cli import main as unified_main
from src.ranker import VERSION

if __name__ == "__main__":
    argv = sys.argv[1:]
    if "--version" in argv:
        print(f"antibody-triage-ranker {VERSION} (deprecated, use python3 -m src.cli rank; "
              f"unified CLI {CLI_VERSION})")
        raise SystemExit(0)
    print("warning: python3 -m src.v2.cli is deprecated, use python3 -m src.cli rank",
          file=sys.stderr)
    fasta = None
    output = None
    rest: list[str] = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg in ("-o", "--output") and i + 1 < len(argv):
            output = argv[i + 1]
            i += 2
        elif arg.startswith("--output="):
            output = arg.split("=", 1)[1]
            i += 1
        elif arg.startswith("-"):
            rest.append(arg)
            if arg in ("--top", "--cards", "--max-mb", "--deepsp", "--config") and i + 1 < len(argv):
                rest.append(argv[i + 1])
                i += 2
            else:
                i += 1
        else:
            fasta = arg
            i += 1
    if not fasta or not output:
        print("error: fasta and -o/--output are required", file=sys.stderr)
        raise SystemExit(2)
    raise SystemExit(unified_main(["rank", fasta, "-o", output, *rest]))
