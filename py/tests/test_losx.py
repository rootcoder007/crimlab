"""lossim(), losjnt(), smxcmp() tunnelling and tables, smxsim() aov (refs4)."""
import crimlab


def test_tunnel_reaches_zero_in_one_dimension():
    D = [[abs(a - b) for b in (0, 1, 3, 4, 7, 9)] for a in (0, 1, 3, 4, 7, 9)]
    r = crimlab.smxcmp(D=D, ndim=1, nstart=8, seed=4, methods=["smacof", "tunnel"])
    assert all(s[1] <= s[0] + 1e-10 for s in r["stress"])
    assert max(s[1] for s in r["stress"]) < 1e-4


def test_tables_shapes():
    D = [[0, 1, 2, 1], [1, 0, 1, 2], [2, 1, 0, 1], [1, 2, 1, 0]]
    r = crimlab.smxcmp(D=D, p=[1, 2], nstart=2, smooth=2, methods=["smooth", "smacof"])
    assert len(r["ptab"]) == 2 and len(r["qtab"]) == 9
    s = crimlab.smxsim(n=[5, 6], p=[1, 2], nstart=2, smooth=2, methods=["smacof"])
    assert s["aov"]["source"][-1] == "(Total)"


def test_lossim_and_losjnt():
    s = crimlab.lossim(nind=60, nobj=6)
    assert len(s["tab"]) == 12 and len(s["tab"][0]) == 7
    R = [[90, 50, 10], [80, 60, 20], [20, 60, 90], [10, 40, 80], [50, 90, 50]]
    j = crimlab.losjnt(R=R, vote=[1, 1, 3, 3, 2])
    assert 0 <= j["pcor"] <= 1
