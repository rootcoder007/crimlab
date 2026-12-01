# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""erlcyc, erlinf, erlrel, erlisa and their plotsvg figures through the
bridge: Green, Kolesar and Soares (2001), section 2.1 (496 and 532
staff-hours), the infinite-server closed form, and the SVG titles."""

import math

import crimlab


def test_section21_staffhours():
    e = crimlab.erlcyc(lbar=256, ra=1, mu=16, tgt=0.2, rules=["savg", "smax"])
    assert e["tab"]["shrs"] == [496.0, 532.0] or list(e["tab"]["shrs"]) == [496, 532]
    assert e["tab"]["nab"][0] == 16


def test_erlinf_closed_form():
    i = crimlab.erlinf(lbar=200, ra=0.5, mu=2, cyc=48, n=12)
    w = 2 * math.pi / 48
    g = w / 2
    for t, m in zip(i["curve"]["t"], i["curve"]["m"]):
        f = 100 + 100 * 0.5 / (1 + g * g) * (math.sin(w * t) - g * math.cos(w * t))
        assert abs(m - f) < 1e-9 * f
    assert abs(i["lag"] - math.atan(w / 2) / w) < 1e-12


def test_erlisa_meets_target():
    s = crimlab.erlisa(lbar=20, ra=0.8, mu=2, tgt=0.2, pat=0.5, nrec=24, nint=24)
    assert s["conv"] in (True, [True])
    assert max(s["curve"]["pd"]) <= 0.2 + 1e-12


def test_plotsvg_figures():
    a = {"lbar": 256, "ra": 1, "mu": 16, "tgt": 0.2, "rules": ["savg"], "nrec": 96}
    r = crimlab.plotsvg("erlcyc", a, type="rate")
    assert "Arrival Rate" in r["svg"] and "Number of Servers" in r["svg"]
    r = crimlab.plotsvg("erlcyc", a)
    assert "Target pD = 0.2" in r["svg"] and "Method = SIPP Avg" in r["svg"]
    g = {"lam": [5, 9, 14, 11, 6, 3], "interp": "linear", "mu": 2, "cyc": 12, "nrec": 24, "nint": 12}
    r = crimlab.plotsvg("erlcyc", g, type="rate")
    assert "Sinusoidal Model" in r["svg"] and "Actual" in r["svg"]
    assert "Exact = MOL" in crimlab.plotsvg("erlinf", {"lbar": 10, "ra": 0.5, "mu": 1})["svg"]
