#!/usr/bin/env python3
"""Licence texts of every crate linked into the release binary, for the release archive.

third-party-licenses.py <rust-target> [out-file]     (stdout when omitted)

Reads `cargo metadata --locked` for the `cram` build of `tralala-cli` on one target and copies the
licence files each crate ships in its registry source. Build dependencies, dev dependencies and
proc macros are left out: they run in the compiler and are not in the binary. The output depends
only on Cargo.lock and the target. A crate without a licence file gets the MIT text with the
authors its Cargo.toml names; any other licence without a text is an error.
"""

import json
import subprocess
import sys
from pathlib import Path

NAMES = ("LICENSE", "LICENCE", "COPYING", "COPYRIGHT", "NOTICE", "UNLICENSE")
MIT = """MIT License

Copyright (c) {authors}

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""


def linked_crates(target: str) -> list[dict]:
    """Third-party packages linked into `tralala`, by name and version."""
    cmd = ["cargo", "metadata", "--locked", "--format-version", "1"]
    cmd += ["--features", "tralala-cli/cram", "--filter-platform", target]
    meta = json.loads(subprocess.run(cmd, check=True, stdout=subprocess.PIPE).stdout)
    packages = {p["id"]: p for p in meta["packages"]}
    nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
    todo = [i for i, p in packages.items() if p["name"] == "tralala-cli"]
    seen: set[str] = set()
    while todo:
        crate = todo.pop()
        if crate in seen or any("proc-macro" in t["kind"] for t in packages[crate]["targets"]):
            continue
        seen.add(crate)
        for dep in nodes[crate]["deps"]:
            if any(kind["kind"] is None for kind in dep["dep_kinds"]):
                todo.append(dep["pkg"])
    crates = [packages[i] for i in seen if packages[i]["source"] is not None]
    return sorted(crates, key=lambda p: (p["name"], p["version"]))


def licence_texts(crate: dict) -> list[str]:
    root = Path(crate["manifest_path"]).parent
    files = sorted(f for f in root.iterdir() if f.is_file() and f.name.upper().startswith(NAMES))
    if files:
        return [f.read_text(encoding="utf-8").replace("\r\n", "\n").strip("\n") for f in files]
    if "MIT" not in (crate["license"] or ""):
        sys.exit(f"ERROR: [licenses] {crate['name']} ships no licence file")
    authors = ", ".join(a.split(" <")[0] for a in crate["authors"])
    return [MIT.format(authors=authors or f"the {crate['name']} authors").strip("\n")]


def render(crates: list[dict]) -> str:
    out = [
        "The tralala binary contains the crates below. Each one's licence follows; a text shared",
        "by several crates is printed once. The Rust standard library's notices are in",
        "COPYRIGHT-rust-std.html.",
        "",
    ]
    users: dict[str, list[str]] = {}
    for crate in crates:
        name = f"{crate['name']} {crate['version']}"
        out.append(f"{name}: {crate['license']} ({crate['repository'] or 'crates.io'})")
        for text in licence_texts(crate):
            users.setdefault(text, []).append(name)
    for text, names in users.items():
        out += ["", "=" * 80, ", ".join(names), "=" * 80, "", text]
    return "\n".join(out) + "\n"


def main() -> None:
    if len(sys.argv) not in (2, 3):
        sys.exit(f"usage: {sys.argv[0]} <rust-target> [out-file]")
    text = render(linked_crates(sys.argv[1]))
    if len(sys.argv) == 3:
        Path(sys.argv[2]).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
