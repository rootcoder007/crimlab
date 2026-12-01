# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The surfaces, comparisons and simulations of Groenen, Heiser and Meulman
(1999), Van Deun and Groenen (2005) and Rabinowitz (1976) from Python:
the same kernels as R and the command line, and their SVG drawings."""

import math
import xml.etree.ElementTree as ET

import crimlab

X4 = [[0, 0], [5, 0], [2, -1], [3, 1]]
D4 = [[0, 0, 0, 5], [0, 0, 0, 3], [0, 0, 0, 2], [5, 3, 2, 0]]
Z9 = [[-9, 2], [-11, -1], [2, 10], [-1, -10], [4, 9], [9, -5], [7, 7], [7, -7], [10, 1]]


def test_smxsrf_is_the_papers_sigma():
    r = crimlab.smxsrf(X=X4, D=D4, k=4, xlim=[-2, 8], ylim=[-4, 4], ngrid=3)
    x, y, z = r["x"], r["y"], r["z"]
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            want = ((5 - math.hypot(a, b)) ** 2 + (3 - math.hypot(a - 5, b)) ** 2
                    + (2 - math.hypot(a - 2, b + 1)) ** 2)
            assert abs(z[i][j][0] - want) < 1e-10


def test_shpsrf_majoriser_touches_at_x0():
    r = crimlab.shpsrf(z=Z9, xlim=[-4, 8], ylim=[-6, 6], ngrid=7, x0=[2, 0])
    assert abs(r["z2"][3][3] - r["z"][3][3]) < 1e-10
    assert all(g >= l - 1e-9 for gr, lr in zip(r["z2"], r["z"]) for g, l in zip(gr, lr))


def test_comparisons_and_simulations():
    D = [[0, 1, 2, 1], [1, 0, 1, 2], [2, 1, 0, 1], [1, 2, 1, 0]]
    r = crimlab.smxcmp(D=D, nstart=2, smooth=2, maxit=50)
    assert r["methods"] == ["smooth", "smacof", "kyst"]
    s = crimlab.smxsim(n=5, p=[1, "Inf"], nstart=2, smooth=2, maxit=50)
    assert len(s["cells"]["method"]) == 6
    t = crimlab.shpsim(n=[3, 4], err=[0, 0.05], angle=[90, 360], nrep=3)
    assert t["table"]["source"][-1] == "Total"
    assert abs(sum(t["table"]["SS"][:8]) - t["table"]["SS"][8]) < 1e-9 * t["table"]["SS"][8]
    n = crimlab.shpnr(z=Z9, step=20, nstart=5)
    assert abs(n["table"]["minfit"][1] - 0.19883320109211) < 1e-9


def test_losgeo_line_of_sight():
    g = crimlab.losgeo(V=[[-2, 0], [3, 0], [0, 0], [0, 2]], C=[[-1, 0], [1, 0], [0, 1]])
    assert g["dab"] == 2 and max(g["dif"]) == 2 and min(g["sum"]) == 2


def test_plotsvg_draws_the_figures():
    for plot, args in (("smxsrf", {"X": X4, "D": D4, "k": 4, "ngrid": 9, "root": True}),
                       ("smxcrv", {}),
                       ("shpsrf", {"z": Z9, "ngrid": 9, "x0": [2, 0]}),
                       ("losgeo", {"V": [[-2, 0], [3, 0], [0, 2]], "C": [[-1, 0], [1, 0], [0, 1]]}),
                       ("shpsim", {"n": [3, 4], "angle": [90, 360], "nrep": 3})):
        r = crimlab.plotsvg(plot, args)
        root = ET.fromstring(r["svg"])
        assert root.tag.endswith("svg")
        assert len(list(root.iter())) > 20
