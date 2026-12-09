# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""Python functions called back by the core (clab_jrunf()): abcbf(),
optbs(), rul() and valrules(), with failures, stops and threads."""

import signal
import threading

import pytest

from crimlab import abcbf, optbs, rul, valrules


def fixed(v):
    return lambda n: [v] * n


def test_callables_are_called_back():
    r = abcbf(0.8, fixed(0.9), fixed(0.5), n=400, tol=0.15, seed=3)
    assert r["acc"]["h0"] == r["n"]["h0"] and r["acc"]["h1"] == 0
    # the propositions are those of the built-in simulators for the seed
    b = abcbf(0.8, {"norm": {"mean": 1}}, {"norm": {}}, n=400, tol=0.15, seed=3)
    assert b["n"]["h0"] == r["n"]["h0"]
    # two coordinates: rows of numbers; a distance function
    r = abcbf([0.5, 0.5], lambda n: [[0.5, 0.6]] * n, lambda n: [[3, 3]] * n, n=200, tol=0.2, seed=1,
              dist=lambda o, x: [max(abs(a - b) for a, b in zip(o, row)) for row in x])
    assert r["acc"]["h1"] == 0 and r["acc"]["h0"] == r["n"]["h0"]


def test_failures_are_errors_chained_to_the_exception():
    def boom(n):
        raise ZeroDivisionError("the simulator broke")

    with pytest.raises(ValueError, match=r"`sim0\(n\)` failed: ZeroDivisionError") as e:
        abcbf(0.8, boom, fixed(0), n=100, seed=1)
    assert isinstance(e.value.__cause__, ZeroDivisionError)
    with pytest.raises(ValueError, match="must return n finite summaries"):
        abcbf(0.8, lambda n: [1] * (n + 1), fixed(0), n=100, seed=1)

    def stop(n):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        abcbf(0.8, stop, fixed(0), n=100, seed=1)


def test_optbs_drops_failed_resamples():
    k = [0]

    def fit(d):
        k[0] += 1
        if k[0] % 3 == 0:
            raise RuntimeError("no fit")
        return sum(d) / len(d)

    ys = [3, 1, 4, 1, 5, 9, 2, 6, 5, 3]
    r = optbs(fit, lambda m, d: sum((v - m) ** 2 for v in d) / len(d), ys, nboot=12, seed=1)
    assert r["nok"] == 8
    m = sum(ys) / len(ys)
    assert r["perf"]["app"][0] == pytest.approx(sum((v - m) ** 2 for v in ys) / len(ys), rel=1e-15)
    with pytest.raises(ValueError, match="optbs: `fit` failed: RuntimeError: bad data"):
        optbs(lambda d: (_ for _ in ()).throw(RuntimeError("bad data")), lambda m, d: 1, ys, seed=1)


def test_rules_with_functions():
    r = valrules({"age": [34, -1, None], "id": [1, 2, 2]}, [
        rul("age_ok", lambda v: [x is None or x >= 0 for x in v], col="age"),
        rul("cmp", {"cmp": "<", "val": 2}, col="id"),
        rul("broken", lambda v: 1 / 0, col="id"),
        rul("numbers", lambda v: 3, col="id"),
    ])
    assert r["age_ok"]["nfail"] == 1.0 and r["cmp"]["rows"] == [2.0, 3.0]
    assert "could not be evaluated: ZeroDivisionError" in r["broken"]["message"]
    assert "returned numeric, not TRUE or FALSE" in r["numbers"]["message"]


def test_threads():
    want = abcbf(0.8, fixed(0.9), fixed(0.7), n=400, tol=0.15, seed=3)
    out = [None] * 8

    def run(i):
        out[i] = abcbf(0.8, fixed(0.9), fixed(0.7), n=400, tol=0.15, seed=3)

    ts = [threading.Thread(target=run, args=(i,)) for i in range(8)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert all(o == want for o in out)


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs signal.setitimer")
def test_resampling_in_the_json_runner_stops_at_ctrl_c():
    # stress round 4, L13: qntreg(se="boot") goes through the JSON runner,
    # whose bootstrap loop never polled; Ctrl-C (here a signal handler
    # raising KeyboardInterrupt) now stops it within about 0.2 s
    import random
    import time

    from crimlab import qntreg

    random.seed(1)
    n = 5000
    x = [random.gauss(0, 1) for _ in range(n)]
    y = [a + random.gauss(0, 1) for a in x]

    def hit(signum, frame):
        raise KeyboardInterrupt

    old = signal.signal(signal.SIGALRM, hit)
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.5)
        t0 = time.monotonic()
        with pytest.raises(KeyboardInterrupt):
            qntreg(y, [[a] for a in x], 0.5, se="boot", nboot=100000, seed=1)
        assert time.monotonic() - t0 < 10
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)
    # the next call runs as usual
    assert qntreg(y[:200], [[a] for a in x[:200]], 0.5, seed=1)
