# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Parity with R through clab_jrun(): every case of cli/test.tsv (the
values of the R package, dev/clref.R) gives R's result in Python, or stops
with R's message. Outside the repository (an sdist) there is no table."""

import json
import keyword
import math
from pathlib import Path

import pytest

import crimlab
from crimlab import _j, _cbk, _evt, _fml, _fra, _frb, _jdg2, _lrn, _mdl, _otp, _plc, _pq, _rsk, _svyr, _ops

# the modules of the functions that reach the kernels through clab_jrun()
MODS = (_j, _cbk, _evt, _fml, _fra, _frb, _jdg2, _lrn, _mdl, _otp, _plc, _pq,
        _rsk, _svyr, _ops)
# the functions of those modules that Python computes itself
NATIVE = {"opsreg", "opsdel", "opswr"}
# the functions of those modules on the bridge
NJ = 682

TSV = Path(__file__).resolve().parents[2] / "cli" / "test.tsv"
# cli/tol.tsv: the functions with bounds other than 1e-12 relative
# (relative, absolute: a number within either passes)
# (relative, absolute: a number within either passes); rows function:key
# bound the numbers under that key, those with a fifth field only in the
# cases whose arguments hold its text (and before a row without one)
TOL = {}
KTOL = {}
if TSV.with_name("tol.tsv").is_file():
    for ln in TSV.with_name("tol.tsv").read_text(encoding="utf-8").splitlines():
        if ln and not ln.startswith("#"):
            p = ln.split("\t")
            if ":" in p[0]:
                KTOL.setdefault(p[0], []).append((p[4] if len(p) > 4 else "", float(p[1]), float(p[2])))
            else:
                TOL[p[0]] = (float(p[1]), float(p[2]))


def kbound(f, a):
    """The bounds of the numbers under key k of the case f(a), or d."""
    def b(k, d):
        rs = KTOL.get(f"{f}:{k}", [])
        for t, r, ab in rs:
            if t and t in a:
                return r, ab
        for t, r, ab in rs:
            if not t:
                return r, ab
        return d
    return b
CASES = []
if TSV.is_file():
    for ln in TSV.read_text(encoding="utf-8").splitlines():
        if ln and not ln.startswith("#"):
            f, a, w = ln.split("\t")
            # the functions with their own entry points have tests/ref.py
            if any(hasattr(m, f) for m in MODS):
                CASES.append((f, a, w))
# cli/testf.tsv: the cases that read the files of cli/vp, run in cli/
FCASES = []
if TSV.with_name("testf.tsv").is_file():
    for ln in TSV.with_name("testf.tsv").read_text(encoding="utf-8").splitlines():
        if ln and not ln.startswith("#"):
            FCASES.append(tuple(ln.split("\t")))


def nodup(pairs):
    keys = [k for k, _ in pairs]
    if len(set(keys)) < len(keys):
        pytest.skip("a name given twice: a dict cannot hold it (R and JSON can)")
    return dict(pairs)


def kw(a):
    json.loads(a, object_pairs_hook=nodup)
    return {(k + "_" if keyword.iskeyword(k) else k): v for k, v in json.loads(a).items()}


def num(x):
    return float(x) if isinstance(x, str) and x in ("NaN", "Inf", "-Inf") else x


def same(py, r, where, rel=1e-12, ab=0.0, kb=None):
    r = num(r)
    if isinstance(r, dict):
        assert isinstance(py, dict) and list(py) == list(r), (where, py)
        for k in r:
            same(py[k], r[k], f"{where}${k}", *(kb(k, (rel, ab)) if kb else (rel, ab)), kb)
    elif isinstance(r, list):
        assert isinstance(py, list) and len(py) == len(r), (where, py)
        for i, (a, b) in enumerate(zip(py, r)):
            same(a, b, f"{where}[{i}]", rel, ab, kb)
    elif isinstance(r, bool) or r is None or isinstance(r, str):
        assert py == r and type(py) is type(r), (where, py, r)
    elif math.isnan(r):
        assert isinstance(py, float) and math.isnan(py), (where, py)
    else:
        assert isinstance(py, (int, float)) and not isinstance(py, bool), (where, py)
        tol = rel if r == 0 else rel * max(abs(py), abs(r))
        assert py == r or abs(py - r) <= max(tol, ab), (where, py, r)


@pytest.mark.parametrize("f,a,w", [c for c in CASES if not c[2].startswith("!")], ids=lambda x: x[:20])
def test_result_matches_r(f, a, w):
    if f == "smlci" and json.loads(a).get("x", 0) is None:
        pytest.skip("smlci(x = NA): None is an argument left out in Python")
    same(getattr(crimlab, f)(**kw(a)), json.loads(w), f, *TOL.get(f, (1e-12, 0.0)), kbound(f, a))


@pytest.mark.parametrize("f,a,w", FCASES, ids=lambda x: x[:20])
def test_file_result_matches_r(f, a, w, monkeypatch):
    monkeypatch.chdir(TSV.parent)
    same(getattr(crimlab, f)(**kw(a)), json.loads(w), f, *TOL.get(f, (1e-12, 0.0)), kbound(f, a))


@pytest.mark.parametrize("f,a,w", [c for c in CASES if c[2].startswith("!")], ids=lambda x: x[:20])
def test_error_matches_r(f, a, w):
    with pytest.raises((ValueError, TypeError)) as e:
        getattr(crimlab, f)(**kw(a))
    # a refusal of several lines has its line breaks as \\n in the case
    assert str(e.value) == w[1:].replace("\\n", "\n")


def test_every_function_of_the_package_has_cases():
    if not CASES:
        pytest.skip("no cli/test.tsv outside the repository")
    fns = {f for m in MODS for f in dir(m)
           if callable(getattr(m, f)) and getattr(m, f).__module__ == m.__name__
           and not f.startswith("_") and f not in NATIVE}
    # cli/testf.tsv holds the cases of the functions that read files (mtord)
    nf = {c[0] for c in FCASES if any(hasattr(m, c[0]) for m in MODS)}
    assert fns == {c[0] for c in CASES} | nf
    assert fns <= set(crimlab.__all__)
    assert len(fns) == NJ
