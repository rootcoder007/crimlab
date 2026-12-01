# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Kept forests: the model of rfor(keep=True) and rfcls(keep=True), read
back from JSON exactly, and rfprd() from it; the plots of the explanations,
of enpath and smdbal(type="hist") through plotsvg()."""

import json
import random

import pytest

import crimlab


def data(n=60, seed=3):
    r = random.Random(seed)
    x = [[round(r.gauss(0, 1), 3) for _ in range(3)] for _ in range(n)]
    y = [a[0] + 2 * (a[2] > 0) + r.gauss(0, 0.3) for a in x]
    return x, y


def test_rfor_model_round_trips_to_the_last_bit():
    x, y = data()
    for hon in (False, True):
        f = crimlab.rfor(x, y, ntree=9, hon=hon, seed=5, keep=True)
        m = json.loads(json.dumps(f["mdl"]))
        assert m["fmt"] == "crimlab forest" and m["ver"] == 1 and m["kind"] == "rfor"
        assert crimlab.rfprd(m, x)["pred"] == f["pred"]
        new = [[0.1, -0.2, 0.3], [1.5, 0.0, -1.0]]
        assert crimlab.rfprd(m, new)["pred"] == crimlab.rfor(x, y, newx=new, ntree=9, hon=hon, seed=5)["pred"]


def test_rfcls_model_gives_the_fit_forecasts():
    x, y = data()
    c = ["a" if v > 1 else "b" for v in y]
    f = crimlab.rfcls(x, c, ntree=8, seed=2, keep=True, newx=x[:6])
    m = json.loads(json.dumps(f["mdl"]))
    assert crimlab.rfprd(m, x[:6])["pred"] == f["pred"]
    v = crimlab.rfprd(m, x[:6], type="vote")
    assert v["pred"] == f["pvote"] and v["lev"] == f["lev"]
    g = crimlab.rfprd(m, x[:6], type="clogit")["pred"]
    assert all(abs(sum(r)) < 1e-12 for r in g)


def test_a_malformed_model_is_refused():
    x, y = data()
    m = crimlab.rfor(x, y, ntree=2, keep=True)["mdl"]
    with pytest.raises(ValueError, match="must be a kept forest"):
        crimlab.rfprd({"fmt": "x"}, x)
    b = dict(m, ver=2)
    with pytest.raises(ValueError, match="format version 2"):
        crimlab.rfprd(b, x)
    s = next(i for i, v in enumerate(m["var"]) if v >= 0)
    b = dict(m, lft=[s if i == s else v for i, v in enumerate(m["lft"])])
    with pytest.raises(ValueError, match="child outside its tree"):
        crimlab.rfprd(b, x)


def test_smdbal_hist_is_drawn():
    x, _ = data(40)
    d = [int(a[0] + random.Random(i).gauss(0, 1) > 0) for i, a in enumerate(x)]
    a = {"x": x, "d": d, "w": [1 + (i % 3) for i in range(40)]}
    r = crimlab.plotsvg("smdbal", a, type="hist")
    assert r["svg"].startswith("<svg") and r["svg"].count("Density") >= 4
    assert crimlab.plotsvg("smdbal", a)["svg"] != r["svg"]
