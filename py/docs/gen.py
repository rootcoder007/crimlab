# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Writes _gen/ for the manual: nothing in it is typed by hand.

- families.rst and fam/*.rst: the groups of the reference index of
  _pkgdown.yml (the R manual's), each listing its functions that the
  Python package has; the rest in "Other functions". Every public
  function gets its own page (autosummary).
- notation.md (inst/doc-src/notation.md), changelog.md (NEWS.md).
- proofs.rst: the theorems of the Lean proofs, counted from the table
  cli/thm.inc.
- calls.rst: each function as R, Python, the command line, Go, Rust,
  Java and JavaScript call it (the table of cli/jrun.cpp).
"""
import os
import re
import shutil

import crimlab

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.normpath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "_gen")


def rd(p):
    with open(os.path.join(TOP, p), encoding="utf-8") as f:
        return f.read()


def wr(p, s):
    p = os.path.join(OUT, p)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    old = None
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            old = f.read()
    if old != s:  # unchanged files keep their time: no rebuild
        with open(p, "w", encoding="utf-8") as f:
            f.write(s)


def groups():
    """The reference groups of _pkgdown.yml: (title, desc, names)."""
    out, on, cur, key = [], False, None, None
    for line in rd("_pkgdown.yml").splitlines():
        if not on:
            on = line.startswith("reference:")
            continue
        if line and not line.startswith(" "):
            break
        m = re.match(r"  - title: (.*)", line)
        if m:
            cur = [m.group(1).strip(), "", []]
            out.append(cur)
            key = None
            continue
        m = re.match(r"    (desc|contents):\s*(.*)", line)
        if m:
            key = m.group(1)
            if key == "desc":
                cur[1] = m.group(2)
            continue
        if key == "desc" and line.startswith("      "):
            cur[1] += " " + line.strip()
        elif key == "contents":
            m = re.match(r"\s+- (\S+)", line)
            if m:
                cur[2].append(m.group(1))
    return out


def topics():
    """Each alias of man/*.Rd -> the \\name of its page (pkgdown lists pages)."""
    out = {}
    for f in sorted(os.listdir(os.path.join(TOP, "man"))):
        if f.endswith(".Rd"):
            t = rd(os.path.join("man", f))
            m = re.search(r"\\name\{([^}]+)\}", t)
            for a in re.findall(r"\\alias\{([^}]+)\}", t):
                out.setdefault(a, m.group(1) if m else a)
    return out


def slug(t):
    return re.sub(r"[^a-z0-9]+", "-", t.lower()).strip("-")


def table():
    """The table of cli/jrun.cpp: name -> argument names."""
    t = rd("cli/jrun.cpp")
    t = t[t.index("const Ent ents[] = {"):]
    t = t[:t.index("\n};")]
    return {m.group(1): m.group(2).split() for m in
            re.finditer(r'^\s*\{"([^"]+)", "([^"]*)"', t, re.M)}


def ttl(s):
    return s + "\n" + "=" * len(s) + "\n\n"


def main():
    pub = sorted(n for n in crimlab.__all__ if callable(getattr(crimlab, n)))
    have, done = set(pub), set()
    top = topics()
    fam = []
    for t, d, names in groups():
        ns = [n for n in pub if n not in done and (n in names or top.get(n) in names)]
        # in the order of the R index
        ns.sort(key=lambda n: names.index(n if n in names else top[n]))
        if not ns:
            continue
        done.update(ns)
        fam.append((t, d, ns))
    rest = [n for n in pub if n not in done]
    if rest:
        fam.append(("Other functions", "Functions of the Python package that the R "
                    "reference index does not group (helpers of the Python package).",
                    rest))
    toc = ["fam/" + slug(t) for t, _, _ in fam]
    wr("families.rst", ttl("Functions by family") +
       "The groups of the R manual's reference index, in its order.\n\n"
       ".. toctree::\n   :maxdepth: 1\n\n" + "".join(f"   {p}\n" for p in toc))
    for t, d, ns in fam:
        wr(f"fam/{slug(t)}.rst", ttl(t) + d.replace("`", "``") + "\n\n"
           ".. currentmodule:: crimlab\n\n.. autosummary::\n   :toctree: ../api\n"
           "   :nosignatures:\n\n" + "".join(f"   {n}\n" for n in ns))
    shutil.copyfile(os.path.join(TOP, "inst", "doc-src", "notation.md"),
                    os.path.join(OUT, "notation.md"))
    wr("changelog.md", "# Changelog\n\n" +
       re.sub(r"^#", "##", rd("NEWS.md"), flags=re.M))
    # proofs
    rows = re.findall(r'\{"([^"]+)", "([^"]+)", "([^"]+)"\}', rd("cli/thm.inc"))
    fns = sorted({r[0] for r in rows})
    mods = sorted({r[1] for r in rows})
    s = ttl("Mathematics and proofs")
    s += (f"{len(rows)} theorems in {len(mods)} Lean modules (``inst/lean``) state "
          f"properties of the formulas of {len(fns)} functions; the table below is "
          "``cli/thm.inc``, the one the packages read (``crimlab.proof()``). A theorem "
          "is about the mathematics a function implements, checked by Lean, not about "
          "its floating-point code; the tests compare the code with the formulas.\n\n")
    s += ".. list-table::\n   :header-rows: 1\n\n   * - function\n     - module\n     - theorems\n"
    for f in fns:
        th = [r for r in rows if r[0] == f]
        s += (f"   * - ``{f}``\n     - {', '.join(sorted({r[1] for r in th}))}\n"
              f"     - {', '.join('``' + r[2] + '``' for r in th)}\n")
    wr("proofs.rst", s)
    # calls in every language
    tb = table()
    s = ttl("Calls in every language")
    s += ("Each function under its R name: in R and Python a function of the package; "
          "on the command line ``crimlab FN --ARG VALUE``; in Go, Rust, Java and "
          "JavaScript a call with the named arguments as one JSON object (Go names "
          "start with a capital, a Java keyword takes ``_``). ``crimlab help FN`` and "
          "the doc comments of every binding hold the R help page.\n\n")
    s += (".. list-table::\n   :header-rows: 1\n\n   * - R\n     - Python\n     - command line\n"
          "     - Go\n     - Rust\n     - Java\n     - JavaScript\n")
    kw = {"default", "native", "new", "switch", "case", "char", "int", "long", "short",
          "byte", "float", "double", "class", "const", "final", "static", "this", "super",
          "throw", "try", "catch", "goto", "package", "import", "public", "private",
          "protected", "return", "void", "volatile", "while", "for", "if", "else", "do",
          "enum", "assert", "boolean", "break", "continue", "extends", "finally",
          "implements", "instanceof", "interface", "strictfp", "synchronized", "throws",
          "transient", "abstract", "true", "false", "null", "var", "record", "yield"}
    for n in sorted(tb):
        py = f":func:`crimlab.{n}`" if n in have else "(none)"
        j = n + "_" if n in kw else n
        s += (f"   * - ``{n}()``\n     - {py}\n     - ``crimlab {n}``\n"
              f"     - ``crimlab.{n[0].upper() + n[1:]}(json)``\n"
              f"     - ``crimlab::{n}(json)``\n     - ``Fns.{j}(json)``\n"
              f"     - ``crimlab.{n}(args)``\n")
    wr("calls.rst", s)
    return len(pub)


if __name__ == "__main__":
    print(main(), "public functions")
