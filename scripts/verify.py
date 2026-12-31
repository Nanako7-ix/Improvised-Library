#!/usr/bin/env python3
"""Compile and run examples/tests against the actual Markdown snippets."""
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
GROUPS = {
    "number_theory": ("exgcd", "miller rabin", "factorization", "divisors"),
}


def extract(markdown, heading):
    sections = re.findall(r"^#### ([^\n]+)\n(.*?)(?=^#{1,4} |\Z)",
                          markdown, flags=re.M | re.S)
    matches = [section for title, section in sections if title == heading]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one section: {heading}")
    blocks = re.findall(r"^```cpp[ \t]*\n(.*?)^```[ \t]*$", matches[0],
                        flags=re.M | re.S)
    if len(blocks) != 1:
        raise ValueError(f"Expected exactly one C++ block: {heading}")
    return blocks[0]


def main():
    markdown = (ROOT / "main.md").read_text(encoding="utf-8")
    compiler = shlex.split(os.environ.get("CXX", "g++"))
    flags = ["-std=c++23", "-O2", "-Wall", "-Wextra",
             "-fsanitize=undefined", "-fno-sanitize-recover=all"]
    with tempfile.TemporaryDirectory(prefix="improvised-library-") as tmp:
        build = Path(tmp)
        for group, headings in GROUPS.items():
            header = "#pragma once\n#include <bits/stdc++.h>\n"
            header += ("using i64 = std::int64_t;\n"
                       "using u32 = std::uint32_t;\n"
                       "using i128 = __int128;\n"
                       "using u128 = unsigned __int128;\n"
                       "using u64 = std::uint64_t;\n")
            header += "\n".join(extract(markdown, heading) for heading in headings)
            (build / f"{group}.hpp").write_text(header, encoding="utf-8")
            for directory in ("examples", "tests"):
                source = ROOT / directory / f"{group}.cpp"
                binary = build / f"{directory}-{group}"
                print(f"==> {source.relative_to(ROOT)}", flush=True)
                subprocess.run(compiler + flags + ["-I", str(build), str(source),
                               "-o", str(binary)], cwd=ROOT, check=True, timeout=120)
                subprocess.run([str(binary)], cwd=ROOT, check=True, timeout=120)


if __name__ == "__main__":
    main()
