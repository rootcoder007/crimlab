# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
r"""Simulation of the time-varying many-server queue G_t/GI/s_t + GI through
the core kernels qdes and qdesv (src/qdes.h, src/erlsim.h). The R help
pages ``qdes``, ``qdesv`` and ``qdesp`` give every formula at length;
``plotsvg("qdes", args)`` and ``plotsvg("qdesv", args)`` draw the
figures. The generator is the core one, so a seed gives the same numbers
here, in R and on the command line."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def qdes(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, s: Any = None,
         svc: Any = None, pat: Any = None, patd: Any = None, rel: Any = "exh", room: Any = None, tau: Any = 0,
         cyc: Any = 24, ph: Any = 0, plen: Any = 1, nrec: Any = 288, nrep: Any = 20, ncyc: Any = 3,
         nwarm: Any = 1, level: Any = 0.95, seed: Any = 42, trace: Any = False) -> Any:
    r"""Discrete-event simulation of a time-varying many-server queue.

    The arguments and the result are those of R's ``qdes()``.

    Notes
    -----
    Arrivals: Poisson of periodic rate :math:`\lambda(t)` (sinusoid
    ``lbar``, ``ra``, ``ph`` or steps ``lam``), made by thinning (Lewis and
    Shedler 1979). Service law ``svc`` of mean :math:`1/\mu`, patience law
    ``patd`` of mean ``pat`` (laws: ``exp``, ``erlang`` with :math:`1/c^2`
    phases, ``h2`` with balanced means, ``lnorm``, ``gamma``, ``weibull``,
    ``det``, or observed durations), staffing ``s`` on equal cells of the
    cycle, a removed busy server finishes (``rel="exh"``) or releases
    (``"pre"``) its call, FCFS, waiting room ``room``. Events in a binary
    heap, :math:`O(\log n)` each. ``nrep`` replications of ``ncyc``
    cycles, the first ``nwarm`` discarded; each measure is the mean over
    replications :math:`\bar x \pm t_{R-1,(1+\gamma)/2}\,s_x/\sqrt{R}`.
    Measures: ``pd`` (arrivals finding all servers busy), ``wq`` (mean
    wait to service or abandonment), ``sl`` (served within ``tau``),
    ``pab``, ``pbl``, ``occ``, ``en``; per period (``per``), over the cycle
    (``tot``), and :math:`P(N(t_j) \ge s(t_j))` on the record points
    (``curve``, with the exact Markov values ``px`` when service and
    patience are exponential and the room unlimited).

    Examples
    --------
    >>> q = qdes(lbar=1.5, ra=0, mu=1, s=2, cyc=200, plen=200, nrec=20, nrep=5)
    >>> 0 < q["tot"]["pd"][0] < 1
    True
    """
    return jcall("qdes", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, s=s, svc=svc, pat=pat, patd=patd,
                 rel=rel, room=room, tau=tau, cyc=cyc, ph=ph, plen=plen, nrec=nrec, nrep=nrep, ncyc=ncyc,
                 nwarm=nwarm, level=level, seed=seed, trace=trace)


def qdesv(lam: Any = None, interp: Any = "step", lbar: Any = None, ra: Any = None, mu: Any = None, s: Any = None,
          cv2: Any = (0, 0.5, 1, 2, 4), law: Any = "gamma", pat: Any = None, patd: Any = None, rel: Any = "exh",
          room: Any = None, tau: Any = 0, cyc: Any = 24, ph: Any = 0, plen: Any = 1, nrec: Any = 288,
          nrep: Any = 20, ncyc: Any = 3, nwarm: Any = 1, level: Any = 0.95, seed: Any = 42) -> Any:
    r"""The queue of ``qdes`` under service laws of one mean, several cv2.

    The arguments and the result are those of R's ``qdesv()``.

    Notes
    -----
    One run of ``qdes`` per value of ``cv2`` (family ``law``; 0 is
    deterministic), the service mean held at :math:`1/\mu`. With one
    server, a constant rate, no patience and unlimited room, ``pk`` is the
    Pollaczek-Khinchine mean wait
    :math:`E W_q = \lambda(1 + c_S^2)/(2\mu^2(1 - \rho))` (Shortle et al.
    2018, section 6.1); ``NaN`` otherwise.
    """
    return jcall("qdesv", lam=lam, interp=interp, lbar=lbar, ra=ra, mu=mu, s=s, cv2=list(cv2), law=law, pat=pat,
                 patd=patd, rel=rel, room=room, tau=tau, cyc=cyc, ph=ph, plen=plen, nrec=nrec, nrep=nrep,
                 ncyc=ncyc, nwarm=nwarm, level=level, seed=seed)
