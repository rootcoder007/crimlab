# SPDX-License-Identifier: GPL-3.0-or-later
# The HTML of every equation of the help pages written in, as MathML, in the
# copy of man/ that dev/cran_build.sh puts in the CRAN tarball (never in the
# repository): \eqn{x} becomes \ifelse{html}{\out{<math>...</math>}}{\eqn{x}},
# so the PDF and the text keep the \eqn exactly as it was.
#
# Why: R's HTML (the help pages, and CRAN's one-page reference manual)
# leaves each equation as LaTeX for KaTeX to draw in the browser, one at a
# time over a live list of the page's elements. With crimlab's 18,000
# equations the one-page manual took minutes to open; with the MathML
# written in, the browser draws it at once, as it draws text.
#
#   python3 dev/rdmath.py man EQ.json KATEX_DIR
# EQ.json: [file, LaTeX, display] for every equation, in the order of the
# pages, as R reads them (dev/cran_build.sh writes it); KATEX_DIR holds
# node_modules/katex at the version CRAN's pages load. Exit 1 if an
# equation fails to convert or the equations of a page do not match R's.
import json, os, re, subprocess, sys

man, eqfile, kx = sys.argv[1], sys.argv[2], sys.argv[3]
eqs = json.load(open(eqfile, encoding="utf-8"))

def spans(s):
    """(start, end) of every \\eqn and \\deqn, with both arguments."""
    for m in re.finditer(r"\\(eqn|deqn)\{", s):
        if s[max(0, m.start() - 1)] == "\\":
            continue
        j = m.end(); d = 1
        while d and j < len(s):
            if s[j] == "\\": j += 2; continue
            d += s[j] == "{"; d -= s[j] == "}"; j += 1
        if j < len(s) and s[j] == "{":
            k = j + 1; d = 1
            while d and k < len(s):
                if s[k] == "\\": k += 2; continue
                d += s[k] == "{"; d -= s[k] == "}"; k += 1
            j = k
        yield m.start(), j, m.group(1)

js = r"""
const katex = require(process.argv[1] + "/node_modules/katex");
const macros = { "\\R": "\\textsf{R}", "\\mbox": "\\text", "\\code": "\\texttt" };
let s = ""; process.stdin.on("data", d => s += d).on("end", () => {
  process.stdout.write(JSON.stringify(JSON.parse(s).map(([f, t, d]) => {
    try { return katex.renderToString(t, { displayMode: d, output: "mathml",
            throwOnError: true, macros: { ...macros } }); }
    catch (e) { return null; } })));
});
"""
ml = json.loads(subprocess.run(["node", "-e", js, kx], input=json.dumps(eqs),
                               capture_output=True, text=True, check=True).stdout)
if any(m is None for m in ml):
    bad = [e[0] + ": " + e[1][:60] for e, m in zip(eqs, ml) if m is None]
    sys.exit("rdmath: KaTeX could not convert:\n  " + "\n  ".join(bad))

def norm(t):
    t = re.sub(r"\\%", "%", t)
    return re.sub(r"\s+", "", t)

by = {}
for (f, t, d), m in zip(eqs, ml):
    by.setdefault((f, norm(t), d), []).append(m)
n = 0
for f in sorted(os.listdir(man)):
    if not f.endswith(".Rd"):
        continue
    p = os.path.join(man, f)
    s = open(p, encoding="utf-8").read()
    out, last = [], 0
    for a, b, k in spans(s):
        i = s.index("{", a) + 1; j = i; dd = 1
        while dd:
            if s[j] == "\\": j += 2; continue
            dd += s[j] == "{"; dd -= s[j] == "}"; j += 1
        key = (f, norm(s[i:j - 1]), k == "deqn")
        if not by.get(key):
            sys.exit(f"rdmath: {f}: an equation R does not read the same: {s[i:j - 1][:60]}")
        m = by[key].pop(0)
        # the TeX source KaTeX keeps in an <annotation> is never shown, and
        # the page holds it already for the PDF and the text
        m = re.sub(r'<annotation encoding="application/x-tex">.*?</annotation>',
                   "", m, flags=re.S).replace("<semantics>", "").replace("</semantics>", "")
        m = m.replace("\\", "\\\\").replace("%", "\\%").replace("{", "\\{").replace("}", "\\}")
        out += [s[last:a], "\\ifelse{html}{\\out{", m, "}}{", s[a:b], "}"]
        last = b; n += 1
    out.append(s[last:])
    open(p, "w", encoding="utf-8").write("".join(out))
left = sum(len(v) for v in by.values())
if left:
    sys.exit(f"rdmath: {left} equations R reads were not found in the files")
print(f"rdmath: {n} equations written in as MathML")
