# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
"""Baseline learners of crimlab 0.1.0 on the portable core (work package 2).

Each wrapper calls the kernel R's function calls, so the numbers agree in
every language. Classes are codes 0, 1, ..., K - 1; a fit returns its kept
model ``mdl`` (format "crimlab model"), which the same function, given
``mdl`` and ``newx``, or :func:`crimlab.lrprd` forecasts from.
"""

from typing import Any

from ._j import jcall


def ldafit(x: Any = None, y: Any = None, type: Any = "lda", prior: Any = None,  # noqa: A002
           newx: Any = None, mdl: Any = None) -> Any:
    r"""Linear and quadratic discriminant analysis.

    The arguments and the result are those of R's ``ldafit()`` (see its
    help page), with ``y`` the class codes from 0. Given ``mdl`` (the
    ``mdl`` of a fit) and ``newx`` it forecasts without a refit: ``post``
    and ``class``.

    Notes
    -----
    With class means :math:`\mu_k`, priors :math:`\pi_k` and covariance
    :math:`\Sigma` (pooled, denominator :math:`n - K`; QDA: one per class,
    :math:`n_k - 1`) with upper Cholesky factor :math:`R`, the log score is
    :math:`\log \pi_k - \sum_j \log R_{jj} - \tfrac12 \lVert R^{-\top}(x -
    \mu_k) \rVert^2` and the posterior its softmax over :math:`k`.

    Examples
    --------
    >>> import crimlab
    >>> x = [[1, 2], [2, 1], [3, 3], [6, 5], [7, 7], [8, 6]]
    >>> f = crimlab.ldafit(x, [0, 0, 0, 1, 1, 1])
    >>> [int(v) for v in crimlab.ldafit(newx=x, mdl=f["mdl"])["class"]]
    [0, 0, 0, 1, 1, 1]
    """
    return jcall("ldafit", x=x, y=y, type=type, prior=prior, newx=newx, mdl=mdl)


def knnfit(x: Any = None, y: Any = None, task: Any = "class", k: Any = 5, scale: Any = True,
           newx: Any = None, mdl: Any = None) -> Any:
    r"""k nearest neighbours for classes or numbers.

    The arguments and the result are those of R's ``knnfit()`` (see its
    help page), with ``y`` the class codes from 0 (``task="class"``) or
    numbers (``task="numeric"``). Given ``mdl`` and ``newx`` it forecasts
    without a refit: ``prob`` and ``class``, or ``pred``.

    Notes
    -----
    With columns standardised, :math:`d_i(x) = \sum_j (x_{ij} - x_j)^2`;
    the neighbours are the rows with :math:`d_i \le d_{(k)} (1 + 10^{-12})`
    (ties kept), the forecast the share of each class among them or their
    mean. On the rows of ``x`` each row is left out of its own neighbours.

    Examples
    --------
    >>> import crimlab
    >>> f = crimlab.knnfit([[0], [1], [-1], [2], [5]], [10, 20, 30, 40, 50], task="numeric",
    ...                    k=1, scale=False, newx=[[0]])
    >>> f["pred"]
    10.0
    """
    return jcall("knnfit", x=x, y=y, task=task, k=k, scale=scale, newx=newx, mdl=mdl)


def nbfit(x: Any = None, ncat: Any = None, y: Any = None, laplace: Any = 0, prior: Any = None,
          newx: Any = None, mdl: Any = None) -> Any:
    r"""Naive Bayes with normal numeric and multinomial categorical columns.

    The arguments and the result are those of R's ``nbfit()`` (see its help
    page), with ``y`` the class codes from 0 and a categorical column given
    as level codes 0..L-1 with ``ncat`` its number of levels (0 for a
    numeric column). Given ``mdl`` and ``newx`` it forecasts without a
    refit: ``post`` and ``class``.

    Notes
    -----
    :math:`\log P(k \mid x) = \log \pi_k + \sum_j \log f_{kj}(x_j) +
    \text{const}`, :math:`f_{kj}` the normal density of class :math:`k`'s
    mean and standard deviation, or :math:`(n_{kjl} + a) / (n_k + L_j a)`
    for level :math:`l`.

    Examples
    --------
    >>> import crimlab
    >>> f = crimlab.nbfit([[1.0], [1.5], [2.0], [6.0], [6.5], [7.5]], y=[0, 0, 0, 1, 1, 1])
    >>> [int(v) for v in f["class"]]
    [0, 0, 0, 1, 1, 1]
    """
    return jcall("nbfit", x=x, ncat=ncat, y=y, laplace=laplace, prior=prior, newx=newx, mdl=mdl)


def qrfor(x: Any = None, y: Any = None, newx: Any = None, tau: Any = (0.1, 0.5, 0.9), ntree: Any = 500,
          seed: Any = 1, mtry: Any = None, minnode: Any = 5, frac: Any = 1, repl: Any = True,
          hon: Any = False, imb: Any = 0, w: Any = None, mdl: Any = None) -> Any:
    r"""Quantile regression forests on the forest of ``rfor()``.

    The arguments and the result are those of R's ``qrfor()`` (see its
    help page); ``newx`` defaults to ``x``. Given ``mdl`` and ``newx`` it
    forecasts without a refit: ``q`` (rows by ``tau``) and ``mean``.

    Notes
    -----
    With :math:`c_{bi}` the times row :math:`i` is in tree :math:`b`'s bag
    and :math:`N_b(x) = \sum_j c_{bj} 1\{\ell_b(x_j) = \ell_b(x)\}`,
    :math:`w_i(x) = B'^{-1} \sum_{b: N_b(x) > 0} c_{bi} 1\{\ell_b(x_i) =
    \ell_b(x)\} / N_b(x)`, :math:`\hat F(y \mid x) = \sum_i w_i(x) 1\{y_i
    \le y\}` and :math:`\hat Q_\tau(x) = \inf\{y_i : \hat F(y_i \mid x)
    \ge \tau\}` (Meinshausen 2006).

    Examples
    --------
    >>> import crimlab
    >>> x = [[i / 10] for i in range(10)]
    >>> f = crimlab.qrfor(x, [float(i) for i in range(10)], ntree=5, minnode=2, seed=3)
    >>> all(a <= b <= c for a, b, c in f["q"])
    True
    """
    return jcall("qrfor", x=x, y=y, newx=newx, tau=list(tau) if isinstance(tau, tuple) else tau, ntree=ntree, seed=seed, mtry=mtry,
                 minnode=minnode, frac=frac, repl=repl, hon=hon, imb=imb, w=w, mdl=mdl)


def gamfit(x: Any = None, y: Any = None, fam: Any = "gaussian", nseg: Any = 20, lambda_: Any = None,
           w: Any = None, newx: Any = None, mdl: Any = None) -> Any:
    r"""Generalised additive models of P-splines, penalties by GCV.

    The arguments and the result are those of R's ``gamfit()`` (see its
    help page; ``lambda_`` is R's ``lambda``). Given ``mdl`` and ``newx``
    it forecasts without a refit: ``eta`` (link) and ``pred`` (response).

    Notes
    -----
    Each column enters as :math:`B_j Z_j \beta_j`, :math:`B_j` the cubic
    B-splines on ``nseg`` segments of its range and :math:`Z_j` the
    Householder centring; the fit minimises the deviance plus
    :math:`\sum_j \lambda_j \beta_j^\top Z_j^\top D^\top D Z_j \beta_j` by
    penalised IRLS, and unset penalties minimise
    :math:`\mathrm{GCV} = n D / (n - \operatorname{tr} F)^2`.

    Examples
    --------
    >>> import crimlab
    >>> x = [[i / 40] for i in range(41)]
    >>> f = crimlab.gamfit(x, [(i / 40) ** 2 for i in range(41)], nseg=4, lambda_=1)
    >>> abs(f["fitted"][20] - 0.25) < 0.05
    True
    """
    return jcall("gamfit", x=x, y=y, fam=fam, nseg=nseg, lambda_=lambda_, w=w, newx=newx, mdl=mdl)
