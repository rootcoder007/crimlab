# The docstrings carry the formulas, notation and references of the R help
# pages (made by dev/rdoc.R): a sample of them, and the layout of all.
import re

import crimlab

REF = {
    "vodtst": ("\\frac{D_g / D_r}{N_g / N_r}", "10.1198/016214506000000168"),
    "tfrp": ("\\prod_{h=1}^{H} (1 - L_h)", "10.1016/S1355-0306(98)72068-4"),
    "bnet": ("P(x_v \\mid x_{\\mathrm{pa}(v)})", "10.1111/j.2517-6161.1988.tb01721.x"),
    "abcbf": ("\\frac{A_0(t)}{A_1(t)}", "10.1145/42372.42381"),
}


def test_sample():
    for n, (f, doi) in REF.items():
        d = getattr(crimlab, n).__doc__
        assert ".. math::" in d, n
        assert f in d, n
        assert "https://doi.org/" + doi in d, n


def test_layout():
    for n in crimlab.__all__:
        d = getattr(crimlab, n).__doc__ or ""
        assert d.count(".. rdoc begin") == d.count(".. rdoc end"), n
        heads = re.findall(r"^ *(\w[\w ]*)\n *-{3,}$", d, re.M)
        assert len(heads) == len(set(heads)), (n, heads)
