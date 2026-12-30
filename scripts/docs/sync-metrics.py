#!/usr/bin/env python3
"""Render or verify the README.md benchmark table from docs/benchmarks.json."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "docs/benchmarks.json"
README = ROOT / "README.md"
START = "<!-- metrics:start -->"
END = "<!-- metrics:end -->"


def render_table(data: dict) -> str:
    lines = ["| Benchmark | Result |", "| --- | --- |"]
    for row in data["results"]:
        lines.append(f"| **{row['metric']}** | {row['result']} |")
    return "\n".join(lines)


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "--check"
    data = json.loads(DATA.read_text(encoding="utf-8"))
    text = README.read_text(encoding="utf-8")
    i = text.index(START) + len(START)
    j = text.index(END, i)
    expected = f"\n{render_table(data)}\n"
    if mode == "--write":
        README.write_text(text[:i] + expected + text[j:], encoding="utf-8")
        return 0
    if mode == "--check":
        if text[i:j] != expected:
            print("README.md benchmark table is out of sync with docs/benchmarks.json; run scripts/docs/sync-metrics.py --write", file=sys.stderr)
            return 1
        return 0
    print(f"usage: {sys.argv[0]} [--check|--write]", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
