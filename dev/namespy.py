"""Name gate for the Python binding: python3 dev/namespy.py [NAME ...].

Names come from the arguments, else from the export() lines of NAMESPACE.
Each is checked against Python's keywords and builtins, the standard
library's module names, the public names of numpy, scipy.stats,
scipy.optimize, pandas, scikit-learn (its estimators and public functions)
and statsmodels.api where they can be imported (run it with a Python that
has them, e.g. a uv virtual environment), and the project names of PyPI's
simple index (PEP 691 JSON). The index is cached in the file named by
PYPI_CACHE (default ~/.cache/crimlab-pypi-simple.json; never in the
repository) and fetched when that file is missing or older than a week.
Standard library only. Prints one line per clash, each library that could
not be imported, and exits 1 when a name is a keyword, a builtin or a
standard-library module (the binding would shadow it).
"""
import builtins
import importlib
import json
import keyword
import os
import re
import sys
import time
import urllib.request


def exports(path="NAMESPACE"):
    pat = re.compile(r"^export\((.*)\)$")
    with open(path) as f:
        return sorted({m.group(1).strip('"') for m in map(pat.match, f) if m})


def public(mod):
    m = importlib.import_module(mod)
    return {n for n in getattr(m, "__all__", dir(m)) if not n.startswith("_")}


def sklearn_names():
    from sklearn.utils.discovery import all_estimators, all_functions
    return {n for n, _ in all_estimators()} | {n for n, _ in all_functions()}


def pypi(path):
    fresh = os.path.exists(path) and time.time() - os.path.getmtime(path) < 7 * 86400
    if not fresh:
        req = urllib.request.Request(
            "https://pypi.org/simple/",
            headers={"Accept": "application/vnd.pypi.simple.v1+json",
                     "User-Agent": "names-gate"})
        with urllib.request.urlopen(req, timeout=300) as r, open(path, "wb") as f:
            f.write(r.read())
    with open(path) as f:
        js = json.load(f)
    return {re.sub(r"[-_.]+", "-", p["name"]).lower() for p in js["projects"]}


def main(argv):
    names = argv or exports()
    bad, hard, missing = [], [], []
    for n in names:
        if keyword.iskeyword(n) or keyword.issoftkeyword(n):
            hard.append(f"{n}: a Python keyword")
        if hasattr(builtins, n):
            hard.append(f"{n}: a Python builtin")
        if n in sys.stdlib_module_names:
            hard.append(f"{n}: a standard-library module")
    libs = {m: (lambda m=m: public(m)) for m in
            ("numpy", "scipy.stats", "scipy.optimize", "pandas",
             "statsmodels.api")}
    libs["sklearn"] = sklearn_names
    for lib, get in libs.items():
        try:
            pub = get()
        except Exception as e:  # not installed or broken: say so
            missing.append(f"({lib} not checked: {type(e).__name__})")
            continue
        bad += [f"{n}: a public name of {lib}" for n in names if n in pub]
    cache = os.environ.get("PYPI_CACHE",
                           os.path.expanduser("~/.cache/crimlab-pypi-simple.json"))
    try:
        proj = pypi(cache)
        bad += [f"{n}: a PyPI project name" for n in names if n.lower() in proj]
    except Exception as e:
        missing.append(f"(PyPI not checked: {type(e).__name__})")
    print(f"names checked: {len(names)}")
    for line in hard + bad + missing:
        print(line)
    return 1 if hard else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
