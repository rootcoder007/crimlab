#!/usr/bin/env python3
"""Fail on a NEW cast of a floating-point expression to an integer type.

Every fuzz crash this project has had is one shape: a `double` is checked at one
end and then `static_cast<int>`/`<long>`-ed, so a large argument is undefined
behaviour, and UBSan aborts the process — which is what fails the fuzz job.

This is a tripwire, not a proof. A cast is reported when the twenty lines before
it show no bound of any kind (INT_MAX, LONG_MAX, numeric_limits, sat<>, a
comparison against a size, a parser bound other than HUGE_VAL, or fmin/min).
The few sites whose bound lives further away are listed in KNOWN with the reason;
anything not on that list fails.

Usage: python3 dev/castcheck.py     exit 1 when a new unbounded cast appears.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLI = ROOT / "cli"

CAST = re.compile(r"static_cast<(int|long)>\(")
FLOATY = re.compile(r"\[0\]|num1\(|\*")
SAFE = re.compile(r"INT_MAX|LONG_MAX|numeric_limits|sat<int>|sat<long>"
                  r"|(?:>|<|>=|<=)\s*static_cast<double>\("
                  r"|std::fmin\(|std::min\(")
PARSE = re.compile(r"cknum[d]?\(")

# file, a distinctive piece of the line, why it is bounded
KNOWN = [
    ("jfat.inc", "static_cast<int>(dp[0])", "dp parsed with cknumd 0..6"),
    ("jops.inc", "static_cast<int>(ns[0])", "ns parsed with cknumd 4..1e4"),
    ("jops.inc", "static_cast<long>(ln[0])", "ln parsed with cknumd 1..24"),
    ("jops.inc", "std::ceil(static_cast<double>(k) / m)", "k <= kmax and m >= 1, set above"),
    ("jshp.inc", "static_cast<int>(info[0])", "info[0] * info[1] <= 1e9, checked above"),
    ("jshp.inc", "static_cast<int>(info[1])", "info[0] * info[1] <= 1e9, checked above"),
    ("jw6b.inc", "static_cast<int>(std::fmin(q[0], 1e9))", "fmin caps it at 1e9"),
]

bad = []
for path in sorted(CLI.glob("*.inc")):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    for i, line in enumerate(lines):
        if not CAST.search(line):
            continue
        if ".n()" in line or "size()" in line or "begin()" in line:
            continue  # a count, not a parsed value
        arg = line[line.index("static_cast<"):][:80]
        if not FLOATY.search(arg):
            continue
        window = lines[max(0, i - 20): i + 1]
        joined = "\n".join(window)
        if SAFE.search(joined):
            continue
        parses = [ln for ln in window if PARSE.search(ln)]
        if parses and not any("HUGE_VAL" in ln for ln in parses):
            continue  # the parser itself bounds it
        if any(path.name == f and k in line for f, k, _ in KNOWN):
            continue
        bad.append((path.name, i + 1, line.strip()))

if bad:
    print(f"{len(bad)} unbounded cast(s) of a floating value:")
    for f, n, text in bad:
        print(f"  {f}:{n}  {text[:100]}")
    print("\nBound the double before the cast, or add the site to KNOWN with a reason.")
    sys.exit(1)
print(f"castcheck: no new unbounded cast ({len(KNOWN)} known sites)")
