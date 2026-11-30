"""qdes and qdesv through the bridge: Erlang C within the interval, the
Pollaczek-Khinchine line, one generator (same seed, same numbers), and
the SVG figures."""

import crimlab


def test_erlang_c_in_interval():
    q = crimlab.qdes(lbar=1.5, ra=0, mu=1, s=2, cyc=200, plen=200, nrec=20, nrep=20, level=0.99, seed=1)
    t = q["tot"]
    c0 = 9 / 14
    assert abs(t["pd"][0] - c0) <= (t["pdhi"][0] - t["pdlo"][0]) / 2


def test_same_seed_same_numbers():
    a = dict(lbar=10, ra=0.5, mu=2, s=[8] * 12 + [5] * 12, svc={"d": "gamma", "cv2": 0.5}, pat=1, nrep=3,
             nrec=48, seed=12)
    q1, q2 = crimlab.qdes(**a), crimlab.qdes(**a)
    assert q1["tot"] == q2["tot"]
    assert q1["curve"]["pd"] == q2["curve"]["pd"]


def test_pk_column():
    v = crimlab.qdesv(lbar=0.8, ra=0, mu=1, s=1, cv2=[0, 1, 4], cyc=100, plen=100, nrec=10, nrep=3)
    assert [round(x, 12) for x in v["tab"]["pk"]] == [2.0, 4.0, 10.0]


def test_svg():
    a = dict(lbar=20, ra=0.6, mu=2, s=[17] * 12 + [10] * 12, nrep=3, nrec=96, rel="pre")
    s = crimlab.plotsvg("qdes", a)
    assert "Probability of delay over the cycle" in s["svg"]
