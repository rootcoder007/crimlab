# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The extensions of gtmp, kinidx, patidx, dbsrch, lnroc, dagcol and rndtst:
expected values from the formulas, written out here."""

import math

import pytest

from crimlab import dagcol, dbsrch, gtmp, kinidx, lnroc, patidx, rndtst


def test_gtmp_relative_inbreeding_and_subpopulations():
    r = gtmp(0.1, hom=True, theta=0.03, rel="sibling")
    want = 0.25 * 0.157 * 0.187 / (1.03 * 1.06) + 0.5 * 0.157 / 1.03 + 0.25
    assert r["locus"]["mp"][0] == pytest.approx(want, rel=1e-13)
    assert gtmp(0.1, hom=True, rel="sibling")["locus"]["mp"][0] == pytest.approx(0.3025, rel=1e-14)
    f = gtmp([0.1, 0.2], [0.3, None], hom=[False, True], f=0.05)
    assert f["locus"]["mp"] == pytest.approx([2 * 0.1 * 0.3 * 0.95, 0.04 + 0.05 * 0.2 * 0.8], rel=1e-14)
    w = gtmp([[0.1, 0.3], [0.2, 0.1]], [[0.2, 0.1], [None, None]], hom=[False, True], w={"a": 0.7, "b": 0.3})
    ps = [2 * 0.1 * 0.2 * 0.2 ** 2, 2 * 0.3 * 0.1 * 0.1 ** 2]
    assert w["log10mp"] == pytest.approx(math.log10(0.7 * ps[0] + 0.3 * ps[1]), rel=1e-13)
    assert w["sub"]["sub"] == ["a", "b"]
    with pytest.raises(ValueError, match="`f` applies only with"):
        gtmp(0.1, 0.3, f=0.1, theta=0.01)
    with pytest.raises(ValueError, match="`w` must be positive weights"):
        gtmp([[0.1, 0.2]], [[0.3, 0.3]], w=[0.5, 0.4])


def test_kinidx_and_patidx_with_theta():
    r = kinidx([12, 14], [12, 15], [0.1, 0.2], rel="half", theta=0.03)
    assert r["locus"]["idx"][0] == pytest.approx(0.5 + 0.5 * 1.06 / (4 * 0.127), rel=1e-14)
    p = patidx([1, 1], [1, 1], [0.1, 0.1], mother=[1, 1], theta=0.03)
    assert p["locus"]["idx"][0] == pytest.approx(1.09 / 0.217, rel=1e-14)
    assert kinidx([12, 14], [12, 14], [0.1, 0.2], theta=0)["locus"]["idx"] == \
        kinidx([12, 14], [12, 14], [0.1, 0.2])["locus"]["idx"]
    with pytest.raises(ValueError, match="`theta` must be one number"):
        kinidx([12, 14], [12, 14], [0.1, 0.2], theta=1)


def test_dbsrch_two_pairs_of_hypotheses_and_pairs():
    r = dbsrch(1e-6, 1e4, prior=1e-5, delta=0.2)
    assert r["lrs"] == pytest.approx((1 - 1e-5) / (0.8e-6), rel=1e-14)
    assert r["lrd"] == pytest.approx(50.0, rel=1e-14)
    assert r["lrd"] == pytest.approx(r["fac"] * r["lrs"], rel=1e-14)
    assert dbsrch(0.01, 50)["pair"] == pytest.approx(1 - math.prod(1 - k * 0.01 for k in range(1, 50)), rel=1e-14)
    assert list(dbsrch(1e-3, 100)) == ["np", "any", "pair"]
    with pytest.raises(ValueError, match="not both"):
        dbsrch(1e-6, 1e4, pop=1e6, prior=0.1, delta=0.2)


def test_lnroc_dprime_dpp_and_predictive_values():
    tp = [1, 1, 1, 1, 0, 0, 0, 0]
    pick = ["suspect", "suspect", "filler", "none", "suspect", "filler", "none", "none"]
    conf = [3, 1, 2, None, 2, 3, None, None]
    r = lnroc(tp, pick, conf, prev=0.25)
    ro = r["roc"]
    for h, f, d, p in zip(ro["hr"], ro["far"], ro["dpp"], ro["ppv"]):
        assert d == pytest.approx(1 - h + f, rel=1e-15)
        assert p == pytest.approx(h * 0.25 / (h * 0.25 + f * 0.75), rel=1e-14)
    assert r["pauc"]["dpp"][0] == pytest.approx(sum(ro["dpp"]) / len(ro["dpp"]), rel=1e-14)


def test_dagcol_backdoor():
    g = dagcol(["A", "A", "Z", "R", "R"], ["Z", "Y", "Y", "Z", "Y"], x="Z", y="Y", adj="A", find=True)
    assert g["valid"] is False
    assert g["open"] == "Z <- R -> Y"
    assert g["sets"] == [["A", "R"]]


def test_rndtst_ratio_is_exact_mcnemar():
    y = [1, 1] * 10 + [1, 0] * 20 + [0, 1] * 8 + [0, 0] * 2
    tr = [1, 0] * 40
    bl = [k for k in range(40) for _ in (0, 1)]
    r = rndtst(y, tr, block=bl, stat="ratio")
    tail = sum(math.comb(28, k) for k in range(20, 29)) / 2 ** 28
    assert r["tab"]["p"][0] == pytest.approx(2 * tail, rel=1e-13)
    assert r["tab"]["est"][0] == pytest.approx(30 / 18, rel=1e-15)
    assert r["tab"]["stat"][0] == 2.5
