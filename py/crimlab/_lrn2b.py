# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or a data frame of numeric columns), no
        missing values. For the methods, a ``ldafit`` object.
    y
        The class of each row: a factor (its levels in their order), or text, logical
        or numeric values (sorted).
    type
        ``"lda"`` or ``"qda"``. Default ``"lda"``.
    prior
        ``NULL`` (the default) for the class shares of ``y``, or one probability per
        class (by name when named), positive and summing to 1.

    Returns
    -------
    An object of class ``ldafit``, a list: ``type``; ``lev``, the classes; ``prior``;
    ``means``, a matrix (classes by columns); ``cov``, the pooled covariance (LDA) or a
    list of one per class (QDA); ``post``, the posterior probabilities of the rows of
    ``x``; ``class``, their forecasts (a factor); ``conf``, the table of classes and
    forecasts; for LDA ``scaling`` (the directions, columns), ``scores`` and ``eig``
    (the eigenvalues); ``act``, the class of each row (from 1); ``ch``, ``nm`` and
    ``xi``, the parts ``predict()`` uses; with ``newx``, ``ppost`` and ``pred``;
    ``mdl``, the kept model (format "crimlab model", kind "ldafit": ``type``,
    ``prior``, ``means``, ``ch`` the upper Cholesky factors side by side, ``lev``),
    from which ``predict()``, ``lrprd()``, the command line and Python forecast without
    a refit, by the same kernel in every language. ``predict()`` returns a list of
    ``class`` and ``post`` at ``newx``; ``print()`` and ``plot()`` (LDA: the first two
    canonical variates by class, or the histogram of the first when there is one; QDA:
    the posterior of the forecast class by class) return the object invisibly.

    .. rdoc end

    Notes
    -----
    With class means :math:`\mu_k`, priors :math:`\pi_k` and covariance
    :math:`\Sigma` (pooled, denominator :math:`n - K`; QDA: one per class,
    :math:`n_k - 1`) with upper Cholesky factor :math:`R`, the log score is
    :math:`\log \pi_k - \sum_j \log R_{jj} - \tfrac12 \lVert R^{-\top}(x -
    \mu_k) \rVert^2` and the posterior its softmax over :math:`k`.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    Rows :math:`i = 1, \dots, n` in classes :math:`k = 1, \dots, K` with :math:`n_k` rows;
    :math:`X \mid Y = k \sim N_p(\mu_k, \Sigma_k)` and :math:`P(Y = k) = \pi_k`. Estimates:
    :math:`\hat\mu_k` the class means; for LDA :math:`\Sigma_k = \Sigma` estimated by the
    pooled

    .. math::

       \hat\Sigma = \frac{1}{n - K} \sum_k \sum_{i : y_i = k} (x_i - \hat\mu_k)(x_i - \hat\mu_k)^\top

    and for QDA :math:`\hat\Sigma_k` with divisor :math:`n_k - 1` (as ``MASS::lda()`` and
    ``MASS::qda()``). The discriminant score is

    .. math::

       \delta_k(x) = \log \pi_k - \tfrac12 \log |\hat\Sigma_k| - \tfrac12 (x - \hat\mu_k)^\top \hat\Sigma_k^{-1} (x - \hat\mu_k)

    and the posterior :math:`P(Y = k \mid x) = e^{\delta_k(x)} / \sum_l e^{\delta_l(x)}`,
    computed after subtracting the largest score. The forecast class is the one of
    largest posterior (the first among ties).

    **Canonical variates (LDA)**

    With :math:`\hat\Sigma_B = \sum_k n_k (\hat\mu_k - \bar x)(\hat\mu_k - \bar x)^\top / (K - 1)`,
    the discriminant directions :math:`a_1, a_2, \dots` are the eigenvectors of
    :math:`\hat\Sigma^{-1} \hat\Sigma_B`, scaled to :math:`a^\top \hat\Sigma a = 1`, by
    decreasing eigenvalue, at most :math:`\min(p, K - 1)` of them; ``scores`` are
    :math:`(x_i - \bar x)^\top a_j`. Their signs are arbitrary (here the first nonzero
    element of each is positive) and ``MASS::lda()`` scales the same way.

    **Algorithm, assumptions and failure cases**

    Covariances by cross-products, inverses and determinants by the Cholesky factor
    (:math:`O(n p^2 + K p^3)`). A covariance matrix that is not positive definite
    (collinear or constant columns, or for QDA a class with no more rows than columns;
    in numbers, a column whose :math:`R^2` on the columns before it exceeds
    :math:`1 - 10^{-12}`) is refused: regularised discriminant analysis is not done. The
    Gaussian model is an assumption: the posterior probabilities are only as good as it
    is; the forecasts on the rows of ``x`` are in-sample (resubstitution), so their
    error is optimistic.

    **References**

    James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An Introduction to
    Statistical Learning with Applications in R*, 2nd ed. Springer, New York, ch. 4.
    `https://doi.org/10.1007/978-1-0716-1418-1
    <https://doi.org/10.1007/978-1-0716-1418-1>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 4.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    Fisher, R. A. (1936). The use of multiple measurements in taxonomic problems.
    *Annals of Eugenics*, 7(2), 179-188.
    `https://doi.org/10.1111/j.1469-1809.1936.tb02137.x
    <https://doi.org/10.1111/j.1469-1809.1936.tb02137.x>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or a data frame of numeric columns), at least
        two rows, no missing values.
    y
        The outcome: numbers (regression) or classes (a factor, text or logical
        values).
    task
        ``NULL`` (the default) to take classes for a factor, text or logical ``y`` and
        numbers otherwise; ``"class"`` to take a numeric ``y`` as class labels (as the
        command line and Python do by default for codes); or ``"numeric"`` (which needs
        a numeric ``y``).
    k
        The number of neighbours: one whole number from 1 to the rows of ``x`` less
        one. Default ``5``.
    scale
        ``TRUE`` to standardise each column by the mean and standard deviation of ``x``
        before the distances (a constant column is left out). Default ``TRUE``.
    newx
        ``NULL`` (the default) for no forecasts, or rows to forecast: a matrix with the
        columns of ``x``.

    Returns
    -------
    An object of class ``knnfit``, a list: ``task`` (``"class"`` or ``"numeric"``),
    ``k``; for classes ``prob`` (leave-one-out vote shares of the rows of ``x``) and
    ``class``, and ``conf``, the table of classes and forecasts; for numbers ``fit``
    and ``mse``, the leave-one-out mean squared error; with ``newx``, ``pprob`` and
    ``pred`` (or ``pred`` alone); ``x``, ``y``, ``ctr``, ``scl`` (``Inf`` for a column
    left out), ``lev``; and ``mdl``, the kept model (format "crimlab model", kind
    "knnfit": ``k``, ``K`` (0 for numbers), ``ctr``, ``scl`` (0 for a column left out),
    ``x``, ``y`` (class codes from 0), ``lev``), from which ``predict()``, ``lrprd()``,
    the command line and Python forecast by the same kernel. ``predict()`` returns the
    forecasts at ``newx`` (a list of ``class`` and ``prob`` for classes); ``print()``
    returns the object invisibly.

    .. rdoc end

    Notes
    -----
    With columns standardised, :math:`d_i(x) = \sum_j (x_{ij} - x_j)^2`;
    the neighbours are the rows with :math:`d_i \le d_{(k)} (1 + 10^{-12})`
    (ties kept), the forecast the share of each class among them or their
    mean. On the rows of ``x`` each row is left out of its own neighbours.


    .. rdoc begin

    From the R help page:

    **Estimator**

    With :math:`d(u, v) = \lVert u - v \rVert_2` on the (standardised) columns and
    :math:`N_k(u)` the rows of ``x`` whose distance to :math:`u` is at most the
    :math:`k`-th smallest distance (so every row tied with the :math:`k`-th is
    included, as ``class::knn(use.all = TRUE)``), the forecast is

    .. math::

       \hat P(Y = c \mid u) = \frac{1}{|N_k(u)|} \sum_{i \in N_k(u)} 1\{y_i = c\}

    for classes (the class of largest share, the first in level order among ties:
    ``class::knn()`` breaks them at random) and
    :math:`|N_k(u)|^{-1} \sum_{i \in N_k(u)} y_i` for numbers. For a row of ``x``, the row
    itself is left out of the candidates (leave-one-out forecasts).

    **Algorithm, assumptions and what is not done**

    All distances are computed: :math:`O(n m p)` time for :math:`m` rows forecast, one
    row at a time. Squared distances within :math:`10^{-12}` (relative, for squares
    above 1) of the :math:`k`-th count as tied. The method assumes the outcome changes
    smoothly with the predictors on the scale used; with many columns the nearest rows
    are not near (the curse of dimensionality, Hastie et al. 2009, ch. 2). No weighting
    of neighbours by distance, no categorical predictors, no search tree.

    **References**

    James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An Introduction to
    Statistical Learning with Applications in R*, 2nd ed. Springer, New York, sec.
    2.2.3, 3.5 and 4.7.6. `https://doi.org/10.1007/978-1-0716-1418-1
    <https://doi.org/10.1007/978-1-0716-1418-1>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 2, pp. 9-41, and ch. 13, pp. 459-483.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    Cover, T. M. and Hart, P. E. (1967). Nearest neighbor pattern classification. *IEEE
    Transactions on Information Theory*, 13(1), 21-27.
    `https://doi.org/10.1109/TIT.1967.1053964
    <https://doi.org/10.1109/TIT.1967.1053964>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or a data frame (numeric columns, and factor,
        text or logical columns as categories), no missing values.
    y
        The class of each row: a factor, or text, logical or numeric values.
    laplace
        The pseudo-count :math:`a` added to every category count: one number from 0.
    prior
        ``NULL`` for the class shares of ``y``, or one probability per class, positive
        and summing to 1.
    newx
        ``NULL``, or rows to forecast, with the columns of ``x``.

    Returns
    -------
    An object of class ``nbfit``, a list: ``lev``, ``prior``; ``tab``, one element per
    column: a matrix of class means and standard deviations (numeric) or of the
    probabilities :math:`f_{kj}(l)` (classes by categories); ``post`` and ``class``,
    the in-sample posteriors and forecasts; ``conf``; with ``newx``, ``ppost`` and
    ``pred``; ``xi``, the columns; ``mdl``, the kept model (format "crimlab model",
    kind "nbfit": ``ncat``, ``prior``, ``tab`` (the tables side by side, two columns
    per numeric column), ``lev``, ``xlev``), from which ``predict()``, ``lrprd()``, the
    command line and Python forecast by the same kernel. ``predict()`` returns a list
    of ``class`` and ``post``; ``print()`` returns the object invisibly.

    .. rdoc end

    Notes
    -----
    :math:`\log P(k \mid x) = \log \pi_k + \sum_j \log f_{kj}(x_j) +
    \text{const}`, :math:`f_{kj}` the normal density of class :math:`k`'s
    mean and standard deviation, or :math:`(n_{kjl} + a) / (n_k + L_j a)`
    for level :math:`l`.


    .. rdoc begin

    From the R help page:

    **Estimator**

    For classes :math:`k` with :math:`n_k` rows and prior :math:`\pi_k`:

    .. math::

       \log P(Y = k \mid x) = \mathrm{const} + \log \pi_k + \sum_j \log f_{kj}(x_j)

    with, for a numeric column, :math:`f_{kj}` the normal density of mean
    :math:`\bar x_{kj}` and standard deviation :math:`s_{kj}` (divisor :math:`n_k - 1`),
    and for a column of :math:`L` categories :math:`f_{kj}(l) = (n_{kjl} + a) / (n_k + L a)`,
    :math:`n_{kjl}` the rows of class :math:`k` in category :math:`l`. The posterior is
    normalised after subtracting the largest log score; the forecast is the class of
    largest posterior (the first among ties). These are the estimates of
    ``e1071::naiveBayes()``, which, unlike this function, replaces densities below
    0.001 by 0.001.

    **Assumptions and failure cases**

    Independence of the columns within classes rarely holds; the class forecasts are
    often good all the same, the probabilities are usually too extreme (recalibrate
    them with ``rcalib()``). A numeric column that is constant within a class
    (:math:`s_{kj} = 0`) or a class with one row is refused, naming them; with
    ``laplace = 0`` a category unseen in a class gives that class probability 0. A
    category of ``newx`` not seen in ``x`` is refused.

    **References**

    James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An Introduction to
    Statistical Learning with Applications in R*, 2nd ed. Springer, New York, ch. 4.
    `https://doi.org/10.1007/978-1-0716-1418-1
    <https://doi.org/10.1007/978-1-0716-1418-1>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 6.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors (numeric matrix) and the numeric outcome, as for ``rfor()``.
    y
        The predictors (numeric matrix) and the numeric outcome, as for ``rfor()``.
    newx
        The rows at which to estimate the quantiles; by default ``x`` (in-sample, so
        too narrow for honest intervals).
    tau
        The probabilities of the quantiles: numbers strictly between 0 and 1. Default
        ``c(0.1, 0.5, 0.9)``.
    ntree
        The trees (500 by default), the seed (1 by default) and further arguments of
        ``rfor()`` (``mtry``, ``minnode``, ``frac``, ``repl``, ``hon``, ``imb``,
        ``w``).
    seed
        The trees (500 by default), the seed (1 by default) and further arguments of
        ``rfor()`` (``mtry``, ``minnode``, ``frac``, ``repl``, ``hon``, ``imb``,
        ``w``).

    Returns
    -------
    An object of class ``qrfor``, a list: ``q``, a matrix of the quantiles (rows of
    ``newx`` by ``tau``); ``mean``, the weighted means; ``tau``; ``forest``, the
    ``rfor()`` fit (kept); ``y``; ``inb``, the bag counts (rows of ``x`` by trees);
    ``lx``, the leaves of the rows of ``x``; ``mdl``, the kept model (format "crimlab
    model", kind "qrfor": ``tau``, the trees as in ``rfprd()`` (``off``, ``var``,
    ``cut``, ``lft``, ``rgt``, ``val``), ``y``, ``lx``, ``inb``), from which
    ``predict()``, ``lrprd()``, the command line and Python forecast by the same
    kernel. ``predict()`` returns the matrix of quantiles at new rows; ``plot()``
    draws, for the rows ordered by their middle quantile, the outer quantiles as an
    interval and the middle one as a point, and returns the object invisibly.

    .. rdoc end

    Notes
    -----
    With :math:`c_{bi}` the times row :math:`i` is in tree :math:`b`'s bag
    and :math:`N_b(x) = \sum_j c_{bj} 1\{\ell_b(x_j) = \ell_b(x)\}`,
    :math:`w_i(x) = B'^{-1} \sum_{b: N_b(x) > 0} c_{bi} 1\{\ell_b(x_i) =
    \ell_b(x)\} / N_b(x)`, :math:`\hat F(y \mid x) = \sum_i w_i(x) 1\{y_i
    \le y\}` and :math:`\hat Q_\tau(x) = \inf\{y_i : \hat F(y_i \mid x)
    \ge \tau\}` (Meinshausen 2006).


    .. rdoc begin

    From the R help page:

    **Estimator**

    With :math:`\ell_b(x)` the leaf of tree :math:`b` reached by :math:`x`,
    :math:`c_{bi}` the times row :math:`i` is in tree :math:`b`'s bag (with
    ``hon = TRUE``, in the half that sets the leaf means) and
    :math:`N_b(x) = \sum_j c_{bj} 1\{\ell_b(x_j) = \ell_b(x)\}`,

    .. math::

       w_i(x) = \frac{1}{B'} \sum_{b : N_b(x) > 0} \frac{c_{bi}\, 1\{\ell_b(x_i) = \ell_b(x)\}}{N_b(x)}, \quad \hat F(y \mid x) = \sum_i w_i(x) 1\{y_i \le y\}

    over the :math:`B'` trees with :math:`N_b(x) > 0` (all of them without ``hon``), and
    the quantile is :math:`\hat Q_\tau(x) = \inf\{y : \hat F(y \mid x) \ge \tau\}` (a value of
    ``y``; :math:`\hat F` is compared with :math:`\tau - 10^{-12}` against rounding). Only
    the rows of each tree's bag weigh in its leaves, so without ``hon`` and without
    ``w`` the weighted mean ``mean``, :math:`\sum_i w_i(x) y_i`, is the forecast of
    ``rfor()`` (up to rounding).

    **Algorithm, assumptions and what is not done**

    One forest by the kernel of ``rfor()`` (the same trees for the same settings and
    seed), which also returns each tree's bag counts (``inb``) and the leaves of the
    training rows (``lx``); the weights take :math:`O(m n B)` time for :math:`m` new
    rows, in the portable core, so R, the command line and Python agree. Meinshausen
    (2006) shows consistency of :math:`\hat F` under conditions on the trees (leaves
    that shrink while holding more and more rows); in finite samples the intervals have
    no coverage guarantee: calibrate them with ``cnfprd()`` on held-out rows when
    coverage matters. In-sample quantiles (``newx = x``) are too narrow. No out-of-bag
    quantiles, no interpolation between outcome values.

    **References**

    Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine Learning
    Research*, 7, 983-999.

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 5, pp. 205-258. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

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


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix (or data frame of numeric columns) of at least
        two rows, no missing values; every column gets a smooth. For the methods, a
        ``gamfit`` object.
    y
        The outcome: numbers (``"gaussian"``), 0/1 (``"binomial"``) or counts
        (``"poisson"``).
    fam
        ``"gaussian"`` (identity link), ``"binomial"`` (logit) or ``"poisson"`` (log).
        Default ``"gaussian"``.
    nseg
        The segments of each spline's range (the basis has ``nseg + 3`` B-splines, one
        fewer after centring): from 1 to 100. Default ``20``.
    lambda_
        ``NULL`` to choose the penalties by GCV, or one number from 0 (recycled) or one
        per column.
    w
        ``NULL`` (every weight 1), or prior weights, positive.
    newx
        ``NULL``, or rows to forecast, inside the range of ``x``.

    Returns
    -------
    An object of class ``gamfit``, a list: ``coef``; ``fitted`` and ``eta`` (response
    and link scales); ``edf``, the degrees of freedom of the intercept and each smooth;
    ``lambda``; ``gcv``; ``dev``; ``phi``; ``fam``; ``level``; ``V``; with ``newx``,
    ``pred``; the bases for ``plot()``; and ``mdl``, the kept model (format "crimlab
    model", kind "gamfit": ``fam``, ``nseg``, ``lo``, ``hi``, ``Z`` (the centring of
    each column side by side), ``coef``), from which ``predict()``, ``lrprd()``, the
    command line and Python forecast by the same kernel. ``predict()`` returns the
    forecasts at ``newx``; ``plot()`` draws each smooth with its band and a rug of the
    data, one panel per column; both ``print()`` and ``plot()`` return the object
    invisibly.

    .. rdoc end

    Notes
    -----
    Each column enters as :math:`B_j Z_j \beta_j`, :math:`B_j` the cubic
    B-splines on ``nseg`` segments of its range and :math:`Z_j` the
    Householder centring; the fit minimises the deviance plus
    :math:`\sum_j \lambda_j \beta_j^\top Z_j^\top D^\top D Z_j \beta_j` by
    penalised IRLS, and unset penalties minimise
    :math:`\mathrm{GCV} = n D / (n - \operatorname{tr} F)^2`.


    .. rdoc begin

    From the R help page:

    **Model and penalty**

    Column :math:`j` has the cubic B-spline basis :math:`B_j` on ``nseg`` equal
    segments of its range (as ``splfit()`` with ``type = "ps"``), and the second-order
    difference penalty :math:`\beta_j^\top D^\top D \beta_j` (Eilers and Marx 1996). To
    identify the intercept, each smooth is centred, :math:`\sum_i f_j(x_{ij}) = 0`: with
    :math:`c_j = B_j^\top 1` and :math:`Z_j` the last columns of the Q factor of
    :math:`c_j`, the basis is :math:`X_j = B_j Z_j` and the penalty
    :math:`P_j = Z_j^\top D^\top D Z_j` (Wood 2017, sec. 5.4.1). With
    :math:`X = [1, X_1, \dots, X_p]` and
    :math:`S_\lambda = \mathrm{diag}(0, \lambda_1 P_1, \dots, \lambda_p P_p)`, the
    coefficients maximise the penalised log-likelihood
    :math:`\ell(\beta) - \tfrac12 \beta^\top S_\lambda \beta` (penalised least squares for
    ``"gaussian"``), computed by penalised iteratively reweighted least squares:
    :math:`\beta = (X^\top W X + S_\lambda)^{-1} X^\top W z` with the working weights :math:`W`
    and response :math:`z` of the family, until the penalised deviance changes by less
    than :math:`10^{-10}` relative (at most 100 steps).

    **Smoothness, degrees of freedom and bands**

    With :math:`F = (X^\top W X + S_\lambda)^{-1} X^\top W X` at convergence, the effective
    degrees of freedom are :math:`\tau = \mathrm{tr}(F)`, of smooth :math:`j` the sum of
    the diagonal of :math:`F` over its columns. When ``lambda`` is ``NULL``,
    :math:`\log \lambda_j` (bounded to :math:`[-15, 15]`) are chosen to minimise

    .. math::

       \mathrm{GCV}(\lambda) = \frac{n\, D(\lambda)}{(n - \tau)^2}

    with :math:`D` the deviance (residual sum of squares for ``"gaussian"``), by
    quasi-Newton (BFGS with a backtracking line search) on central differences of step
    :math:`10^{-3}` in :math:`\log \lambda`, from :math:`\lambda_j = 1`, in the portable
    core (so R, the command line and Python agree), the fit at each :math:`\lambda` run
    to convergence (Craven and Wahba 1979; for the other families Wood 2017, sec. 6.2,
    "outer" GCV). The covariance of the coefficients is the Bayesian
    :math:`V = (X^\top W X + S_\lambda)^{-1} \phi`, :math:`\phi = D / (n - \tau)` for
    ``"gaussian"``, 1 otherwise (Wahba 1983; Wood 2017, sec. 6.10); the band of smooth
    :math:`j` at :math:`x` is :math:`\hat f_j(x) \pm z_{(1 + level)/2} \sqrt{b^\top V_j b}`,
    :math:`b` the row of :math:`X_j` at :math:`x`, ignoring the uncertainty of
    :math:`\lambda`.

    **Assumptions, failure cases and what is not done**

    Additivity: no interactions unless built into the columns. The bands are pointwise,
    conditional on :math:`\lambda`, and Bayesian (their frequentist coverage is close
    to nominal on average over :math:`x`, not at each :math:`x`). New rows outside the
    range of ``x`` are refused (the basis is not extrapolated). Columns with fewer than
    four distinct values, a binary outcome separated by the smooths, and singular
    systems are refused or end at the bounds of :math:`\lambda`. Not done: linear or
    categorical terms, tensor-product smooths, REML, other families, shrinkage of whole
    smooths to zero. ``mgcv::gam(y ~ s(x1, bs = "ps", k = nseg + 3) + ..., method = "GCV.Cp")`` fits
    the same model; its optimiser and its centring differ, so smooths agree closely,
    not exactly.

    **References**

    Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with B-splines and
    penalties. *Statistical Science*, 11(2), 89-121.
    `https://doi.org/10.1214/ss/1038425655 <https://doi.org/10.1214/ss/1038425655>`__

    Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline functions.
    *Numerische Mathematik*, 31(4), 377-403. `https://doi.org/10.1007/BF01404567
    <https://doi.org/10.1007/BF01404567>`__

    Wahba, G. (1983). Bayesian "confidence intervals" for the cross-validated smoothing
    spline. *Journal of the Royal Statistical Society B*, 45(1), 133-150.
    `https://doi.org/10.1111/j.2517-6161.1983.tb01239.x
    <https://doi.org/10.1111/j.2517-6161.1983.tb01239.x>`__

    Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*, 2nd ed.
    Chapman and Hall/CRC, Boca Raton. `https://doi.org/10.1201/9781315370279
    <https://doi.org/10.1201/9781315370279>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 9.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    .. rdoc end

    Examples
    --------
    >>> import crimlab
    >>> x = [[i / 40] for i in range(41)]
    >>> f = crimlab.gamfit(x, [(i / 40) ** 2 for i in range(41)], nseg=4, lambda_=1)
    >>> abs(f["fitted"][20] - 0.25) < 0.05
    True
    """
    return jcall("gamfit", x=x, y=y, fam=fam, nseg=nseg, lambda_=lambda_, w=w, newx=newx, mdl=mdl)
