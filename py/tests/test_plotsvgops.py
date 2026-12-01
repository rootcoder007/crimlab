# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""plot() of the police operations and traffic results through plotsvg():
on the arguments of a case of cli/test.tsv, the titles R's plot methods
give (R/opsplot.R)."""

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import crimlab

NS = "{http://www.w3.org/2000/svg}"
TSV = Path(__file__).resolve().parents[2] / "cli" / "test.tsv"


def case(fn, need=None):
    if not TSV.exists():
        pytest.skip("no cli/test.tsv outside the repository")
    for ln in TSV.read_text(encoding="utf-8").splitlines():
        p = ln.split("\t")
        if len(p) == 3 and p[0] == fn and not p[2].startswith("!") and (need is None or need in p[1]):
            return json.loads(p[1])
    pytest.skip(f"no case of {fn}")


WANT = {
    "erlq": ["Probability of waiting by servers", "Servers"],
    "erlstf": ["Arrivals and staffing", "Probability of delay over the cycle"],
    "erlcmp": ["Probability of delay by rule", "Largest probability of delay"],
    "rotcov": ["Officers on duty by hour of week"],
    "shmin": ["Cover and demand by hour"],
    "howprf": ["Mean events by hour of week"],
    "hwfc": ["Holt-Winters forecast"],
    "fcroll": ["Mean absolute error by horizon"],
    "trfgr": ["Volume by year"],
    "crtrt": ["Crash rate and critical rate"],
    "ebsafe": ["Expected and observed collisions after"],
}
NEED = {"erlstf": '"tv"', "ebsafe": '"after"'}


@pytest.mark.parametrize("fn", sorted(WANT))
def test_titles_of_the_r_method(fn):
    r = crimlab.plotsvg(fn, case(fn, NEED.get(fn)))
    root = ET.fromstring(r["svg"].encode())
    tx = [e.text for e in root.iter(NS + "text")]
    assert root.tag == NS + "svg"
    for w in WANT[fn]:
        assert w in tx, (fn, w)
