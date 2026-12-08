# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# After dev/rdmath.py, in the CRAN copy of man/: the PDF and text branch of
# each inline equation, \eqn{L} or \eqn{L}{A}, becomes
#   \ifelse{latex}{\out{\eqn{L}{}}}{\out{T}}
# where \eqn{L}{} is what Rd2latex writes for it and T what Rd2txt writes,
# both taken from R itself. The pages render exactly as before (dev/rdeqn.R
# compares the LaTeX, text and HTML of every page and stops the build
# otherwise).
#
# Why: R CMD check --as-cran sends every \eqn of every page through KaTeX
# in V8, one call each, to see that the browser can draw it. The CRAN copy
# already carries each equation drawn by KaTeX as MathML (dev/rdmath.py,
# which stops on any KaTeX error), so that pass repeated work done at
# build time: some 75 s of the check for 17,000 equations. Display
# equations (\deqn) keep their form: R draws them as an indented block in
# text, which \out cannot.
#
#   python3 dev/rdeqn.py man WORK
import json, os, re, shutil, subprocess, sys

man, work = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))


def spans(s):
    """(start, end, i, j) of every \\eqn with its arguments; s[i:j] is L."""
    for m in re.finditer(r"\\eqn\{", s):
        if s[max(0, m.start() - 1)] == "\\":
            continue
        i = m.end(); j = i; d = 1
        while d:
            if s[j] == "\\": j += 2; continue
            d += s[j] == "{"; d -= s[j] == "}"; j += 1
        b = j
        if b < len(s) and s[b] == "{":  # the ASCII argument
            k = b + 1; d = 1
            while d:
                if s[k] == "\\": k += 2; continue
                d += s[k] == "{"; d -= s[k] == "}"; k += 1
            b = k
        yield m.start(), b, i, j - 1


def esc(x):
    return x.replace("\\", "\\\\").replace("%", "\\%").replace("{", "\\{").replace("}", "\\}")


old = os.path.join(work, "old"); syn = os.path.join(work, "syn")
for d in (old, syn):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
pages = sorted(f for f in os.listdir(man) if f.endswith(".Rd"))
found = {}
for f in pages:
    s = open(os.path.join(man, f), encoding="utf-8").read()
    shutil.copy(os.path.join(man, f), os.path.join(old, f))
    sp = list(spans(s))
    if not sp:
        continue
    found[f] = sp
    body = "".join(f"\n\nQQ{k}QQ {s[a:b]} QQ{k}QQ" for k, (a, b, _, _) in enumerate(sp))
    open(os.path.join(syn, f), "w", encoding="utf-8").write(
        "\\name{q}\\alias{q}\\title{q}\\description{" + body + "\n}\n")

# the text R writes for each equation
subprocess.run(["Rscript", os.path.join(here, "rdeqn.R"), "txt", syn, os.path.join(work, "txt.json")], check=True)
txt = json.load(open(os.path.join(work, "txt.json"), encoding="utf-8"))

n = 0
for f, sp in found.items():
    p = os.path.join(man, f)
    s = open(p, encoding="utf-8").read()
    t = txt[f]
    if len(t) != len(sp):
        sys.exit(f"rdeqn: {f}: {len(sp)} equations, R wrote {len(t)}")
    out, last = [], 0
    for (a, b, i, j), tx in zip(sp, t):
        lat = "\\eqn{" + s[i:j] + "}{}"
        out += [s[last:a], "\\ifelse{latex}{\\out{", esc(lat), "}}{\\out{", esc(tx), "}}"]
        last = b; n += 1
    out.append(s[last:])
    open(p, "w", encoding="utf-8").write("".join(out))

# every page renders as it did: a page that does not (text wrapped another
# way in a table, a sentence's two spaces) keeps its \eqn; then all must
bad = os.path.join(work, "bad.txt")
if subprocess.run(["Rscript", os.path.join(here, "rdeqn.R"), "cmp", old, man]).returncode:
    for f in open(bad, encoding="utf-8").read().split():
        shutil.copy(os.path.join(old, f), os.path.join(man, f))
        n -= len(found[f])
    subprocess.run(["Rscript", os.path.join(here, "rdeqn.R"), "cmp", old, man], check=True)
shutil.rmtree(old); shutil.rmtree(syn)
print(f"rdeqn: {n} inline equations written for LaTeX and text, every page unchanged")
