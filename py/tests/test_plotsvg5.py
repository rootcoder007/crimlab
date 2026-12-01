# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""plot() of cartr, cateq, cmprk, crcar, cstcrv, gbtrj, itsreg, locqt,
mlvlgt, qntreg, ratetc, rfcls, rskval, sgbst and sndcmp through
plotsvg(): on the arguments of a case of cli/test.tsv, the titles and axis
titles R's plot methods give, one shape per value drawn, and the options
of those methods."""

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import crimlab

NS = "{http://www.w3.org/2000/svg}"
TSV = Path(__file__).resolve().parents[2] / "cli" / "test.tsv"


def case(fn):
    if not TSV.exists():
        pytest.skip("no cli/test.tsv outside the repository")
    for ln in TSV.read_text(encoding="utf-8").splitlines():
        p = ln.split("\t")
        if len(p) == 3 and p[0] == fn and not p[2].startswith("!"):
            return json.loads(p[1])
    pytest.skip(f"no case of {fn}")


def texts(svg):
    root = ET.fromstring(svg.encode())
    return root, [e.text for e in root.iter(NS + "text")]


WANT = {
    "cateq": ["Group by predicted effect", "Average treatment effect"],
    "cmprk": ["Cumulative incidence", "Time"],
    "crcar": ["Participation in offending", "Share of persons observed", "in the period", "by the period"],
    "cstcrv": ["Cost per row", "Gain per row"],
    "gbtrj": ["Group trajectories: fitted lines, observed means", "Outcome"],
    "itsreg": ["Interrupted time series", "observed", "fitted", "counterfactual"],
    "locqt": ["Location quotient", "Type"],
    "mlvlgt": ["Group effects with their intervals", "Random intercept (log odds)"],
    "qntreg": ["Quantile (tau)", "Coefficient", "quantile regression", "least squares"],
    "ratetc": ["Share treated, by priority", "Effect among the treated less the average effect"],
    "rfcls": ["Out-of-bag vote margins", "Margin"],
    "rskval": ["Observed rate by score", "Observed rate"],
    "sgbst": ["Trees", "Mean loss"],
    "sndcmp": ["Series", "Trend", "Seasonal", "Remainder"],
}


@pytest.mark.parametrize("fn", sorted(WANT))
def test_titles_of_the_r_method(fn):
    r = crimlab.plotsvg(fn, case(fn))
    root, tx = texts(r["svg"])
    assert root.tag == NS + "svg"
    for w in WANT[fn]:
        assert w in tx, (fn, w)


def test_cartr_tree_labels_every_node():
    a = case("cartr")
    r = crimlab.plotsvg("cartr", a)
    _, tx = texts(r["svg"])
    t = r["data"]["tree"]
    leaves = sum(v == "<leaf>" for v in t["var"])
    assert sum(1 for e in tx if e and e.startswith("n=")) == leaves
    assert sum(1 for e in tx if e and " <= " in e) == len(t["var"]) - leaves


def test_options_of_the_methods():
    a = case("cstcrv")
    assert "Share treated, by priority" in texts(crimlab.plotsvg("cstcrv", a, by="share")["svg"])[1]
    with pytest.raises(ValueError, match="`by` must be one of"):
        crimlab.plotsvg("cstcrv", a, by="x")
    q = case("qntreg")
    terms = list(crimlab.qntreg(**q)["ols"])
    r = crimlab.plotsvg("qntreg", q, term=terms[0])
    assert f"Quantile coefficients of {terms[0]}" in texts(r["svg"])[1]
    with pytest.raises(ValueError, match="`term` must be one of"):
        crimlab.plotsvg("qntreg", q, term="nope")
    c = case("cmprk")
    s1 = crimlab.plotsvg("cmprk", c)["svg"]
    s2 = crimlab.plotsvg("cmprk", c, stack=True)["svg"]
    assert s1 != s2 and "<path" in s2
