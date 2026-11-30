"""smxtnl(), smxtau(), smxtun(), smxloc(), smxlsm(), smxgrv() (refs5).

Groenen and Heiser (1996), Psychometrika 61(3), 529-550,
doi:10.1007/BF02294553; Case 1 values printed there.
"""
import math

import crimlab

D4 = [[0 if i == j else 6 ** -0.5 for j in range(4)] for i in range(4)]
X1 = [[-0.5, 0], [-1 / 6, 0], [1 / 6, 0], [0.5, 0]]


def test_case1_line_to_square():
    r = crimlab.smxtnl(D=D4, X=X1, ntun=10)
    assert abs(r["trace"][0][4] - 0.16666667) < 1e-7
    assert abs(r["stress"] - 0.02859548) < 1e-7


def test_tau_definition_and_majorizer():
    D = [[0, 1, 2, 1.5], [1, 0, 1.2, 2], [2, 1.2, 0, 1], [1.5, 2, 1, 0]]
    Xs = crimlab.smxtnl(D=D, ntun=0)["X"]
    X = [[a + 0.1 * (i - 1), b - 0.05 * i] for i, (a, b) in enumerate(Xs)]
    Y = [[a - 0.08 * i, b + 0.1] for i, (a, b) in enumerate(Xs)]
    r = crimlab.smxtau(D=D, X=X, Xs=Xs, Y=Y)
    pairs = [(i, j) for j in range(4) for i in range(j)]
    c = math.sqrt(len(pairs) / sum(D[i][j] ** 2 for i, j in pairs))

    def dist(A, i, j):
        return c * math.hypot(A[i][0] - A[j][0], A[i][1] - A[j][1])

    def s(A):
        return sum((c * D[i][j] - dist(A, i, j)) ** 2 for i, j in pairs) / len(pairs)

    P = sum((dist(Xs, i, j) - dist(X, i, j)) ** 2 for i, j in pairs)
    tau = abs(s(X) - s(Xs)) ** (1 / 3) * (1 + 1.0 / P)
    assert abs(r["tau"] - tau) < 1e-10 * max(1, tau)
    assert r["ef"] <= r["dq"] + 1e-10
    assert r["taun"] <= r["tauy"] * (1 + 1e-12)


def test_same_seed_same_result_and_tables():
    a = crimlab.smxtnl(D=D4, ndim=1, ntun=2, seed=5)
    b = crimlab.smxtnl(D=D4, ndim=1, ntun=2, seed=5)
    assert a["X"] == b["X"]
    loc = crimlab.smxloc(D=D4, nstart=6)
    assert sum(loc["count"]) == 6
    s = crimlab.smxlsm(n=[5], ndim=[1, 2], err=[0], nstart=4)
    assert len(s["cells"]["nmin"]) == 2
    g = crimlab.smxgrv(N=[[0, 2, 4], [2, 0, 0], [4, 0, 0]])
    assert g["w"][1][2] == 0
    assert abs(g["D"][0][1] - math.sqrt(6 * 2 / 2)) < 1e-12
