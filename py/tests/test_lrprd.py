# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The models of cartr, sgbst, svmfit, mlpfit, poltr and ctrhon: the
learners' own forecasts again from the model, after a JSON round trip,
and refusals of a malformed model."""

import json
import math
import random

import pytest

import crimlab


def data(n=80, seed=4):
    r = random.Random(seed)
    x = [[round(r.gauss(0, 1), 3) for _ in range(3)] for _ in range(n)]
    yr = [round(a[0] + 2 * (a[2] > 0) + r.gauss(0, 0.3), 3) for a in x]
    yc = ["a" if a[0] - a[1] + r.gauss(0, 0.5) > 0 else "b" for a in x]
    d = [r.randint(0, 1) for _ in range(n)]
    return x, yr, yc, d


def back(f):
    return json.loads(json.dumps(f["mdl"]))


def test_each_learner_forecasts_its_fit_again():
    x, yr, yc, d = data()
    new = x[:7]
    fits = [
        crimlab.cartr(x, yc, cp=0.001, newx=new),
        crimlab.cartr(x, yr, newx=new),
        crimlab.sgbst(x, yc, ntree=10, newx=new),
        crimlab.sgbst(x, yr, fam="gaussian", ntree=5, newx=new),
        crimlab.svmfit(x, yc, newx=new),
        crimlab.mlpfit(x, yr, size=2, newx=new),
    ]
    for f in fits:
        m = back(f)
        assert m["fmt"] == "crimlab model" and m["ver"] == 1
        assert crimlab.lrprd(m, new)["pred"] == f["pred"]
    p = crimlab.poltr(x, yr, d, m1=0, m0=0, ps=0.5)
    assert crimlab.lrprd(back(p), x)["pred"] == p["pred"]
    h = crimlab.ctrhon(x, yr, d, m1=0, m0=0, ps=0.5, depth=2, minnode=8)
    assert crimlab.lrprd(back(h), x)["pred"] == h["tau"]


def test_the_svm_decision_is_its_formula():
    x, yr, yc, d = data()
    m = back(crimlab.svmfit(x, yc, gamma=0.5))
    got = crimlab.lrprd(m, x[:5], type="dec")["pred"]
    for z, g in zip(x[:5], got):
        f = sum(b * math.exp(-m["gamma"] * sum((u - v) ** 2 for u, v in zip(s, z)))
                for b, s in zip(m["coef"], m["x"])) - m["rho"]
        assert abs(f - g) <= 1e-13 * max(1.0, abs(f))


def test_types_classes_and_refusals():
    x, yr, yc, d = data()
    m = back(crimlab.cartr(x, yc))
    pr = crimlab.lrprd(m, x[:3], type="prob")
    assert pr["lev"] == ["a", "b"] and len(pr["pred"]) == 3
    with pytest.raises(ValueError, match="must be a kept model"):
        crimlab.lrprd({"fmt": "x"}, x)
    b = dict(m, ver=2)
    with pytest.raises(ValueError, match="format version 2"):
        crimlab.lrprd(b, x)
    b = dict(m, rgt=[0] + m["rgt"][1:])
    with pytest.raises(ValueError, match="node 0 has a child outside its tree"):
        crimlab.lrprd(b, x)
    g = back(crimlab.sgbst(x, yr, fam="gaussian", ntree=3))
    with pytest.raises(ValueError, match="is for two classes"):
        crimlab.lrprd(g, x, type="class")
