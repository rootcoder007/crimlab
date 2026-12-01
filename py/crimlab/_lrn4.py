# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""The learners and smoothers added from Berk (2016) beside the first set:
each reaches its kernel through clab_jrun() (cli/jrun.cpp) and the common
kernel table of src/svk.h, as R reaches it through ``C_clab_r_svk``.

Each takes the arguments of the R function of its name with the same
defaults (None: left out); numbers only (R codes factors and strata
before the call); the result is the kernel's, before R adds its classes
and labels."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def tvtspl(n: Any, frac: Any = (0.5, 0.25, 0.25), strata: Any = None, seed: Any = 1) -> Any:
    r"""Training, evaluation and test sets (Berk 2016, sec. 1.6.2).

    Returns ``set`` (``"train"``, ``"eval"`` or ``"test"``, one per row),
    ``idx`` (the 1-based rows of each set), ``count`` (the size of each
    set) and ``frac`` (the shares scaled to sum 1), as R gives them.


    .. rdoc begin

    Parameters
    ----------
    n
        The number of rows: one whole number, at least 3.
    frac
        The shares of the training, evaluation and test sets: three numbers, the first
        positive, none negative (scaled to sum 1). Default ``c(0.5, 0.25, 0.25)``.
    strata
        ``NULL`` (default; one stratum), or one value per row (factor, text or
        numbers): each stratum is split in the shares ``frac``. No missing values.
    seed
        The seed of the draws: one whole number from 0 to 2147483647 (default 1).

    Returns
    -------
    An object of class ``tvtspl``, a list: ``set``, a factor with levels ``train``,
    ``eval``, ``test``, one value per row; ``idx``, a list of the row numbers of each
    set; ``count``, the sizes of the three sets; ``frac``, the shares used (summing to
    1). ``print()`` returns its argument invisibly.

    .. rdoc end

    Notes
    -----
    In each stratum :math:`h` of :math:`m_h` rows (strata: numeric codes,
    taken in increasing order) the rows are permuted as R's
    ``sample.int(m_h)`` after ``set.seed(seed)``; with
    :math:`r(v) = \lfloor v + 1/2 \rfloor`, :math:`c_1 = r(f_1 m_h)` and
    :math:`c_2 = r((f_1 + f_2) m_h)` (shares scaled to sum 1), the first
    :math:`c_1` go to training, the next :math:`c_2 - c_1` to evaluation,
    the rest to test.


    .. rdoc begin

    From the R help page:

    **Setting and definition**

    Rows :math:`i = 1, \dots, n`, shares :math:`f = (f_1, f_2, f_3)` scaled to sum to one,
    strata :math:`h` with :math:`m_h` rows (one stratum when ``strata`` is ``NULL``).
    In stratum :math:`h` the rows are put in a random order :math:`\pi_h`; with
    :math:`r(v) = \lfloor v + 1/2 \rfloor`,

    .. math::

       c_1 = r(f_1 m_h), \quad c_2 = r((f_1 + f_2) m_h),

    the rows :math:`\pi_h(1), \dots, \pi_h(c_1)` form the training set,
    :math:`\pi_h(c_1 + 1), \dots, \pi_h(c_2)` the evaluation set and the rest the test set.
    Each set holds a simple random sample (without replacement) of each stratum, of
    fixed size.

    **Algorithm**

    One generator, seeded with ``seed``, draws the strata in increasing order of their
    codes (the sorted distinct values of ``strata``); each permutation is the one
    ``sample.int(m_h)`` draws in R: with ``set.seed(seed)`` and
    ``RNGkind("Mersenne-Twister", "Inversion", "Rejection")``, R's defaults,
    ``sample.int(n)`` without strata gives the same order (tested). The generator is
    the compiled one: R's random state is neither read nor changed. Time
    :math:`O(n \log n)`.

    **Assumptions and what is not done**

    The three sets estimate the same population only when rows are exchangeable; rows
    that are not independent (several arrests of one person, several calls at one
    address) belong in one set, which this split does not ensure: split the persons,
    then expand. A share of 0 for evaluation or test leaves that set empty. Berk's
    advice is that the test set be used once, after all tuning; nothing here enforces
    it. Cross-validation (``fold`` of the learners, ``lrncmp()``) uses the data more
    fully when :math:`n` is small.

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 1, pp. 1-53. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 7.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    .. rdoc end

    References
    ----------
    Berk, R. A. (2016). Statistical Learning from a Regression Perspective,
    2nd ed. Springer, sec. 1.6.2. doi:10.1007/978-3-319-44048-4
    """
    return jcall("tvtspl", n=n, frac=None if frac is None else list(frac), strata=strata, seed=seed)


def knnsm(x: Any, y: Any, k: Any = None, span: Any = 0.25, newx: Any = None) -> Any:
    r"""Nearest-neighbour smoother (Berk 2016, sec. 2.5.1).

    Returns ``fit``, ``nn``, ``pred`` (with ``newx`` only), ``k``, ``df``,
    ``rss``, ``gcv`` and ``x``, ``y`` as given.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric vector or matrix, no missing values.
    y
        The response: one number per row of ``x``.
    k
        ``NULL`` (the default) to set it from ``span``, or the number of neighbours:
        one whole number from 1 to :math:`n`.
    span
        Used when ``k`` is ``NULL``: the share of the rows in each neighbourhood, from
        0 to 1. Default ``0.25``.
    newx
        ``NULL`` (the default) for no predictions, or points at which to smooth: a
        vector (one predictor) or a matrix with the columns of ``x``.

    Returns
    -------
    An object of class ``knnsm``, a list: ``fit``, :math:`\hat f(x_i)`; ``nn``,
    :math:`|N_k(x_i)|`; ``pred``, :math:`\hat f` at ``newx`` (or ``NULL``); ``k``;
    ``df``; ``rss``; ``gcv``; ``x``, ``y``. ``print()`` and ``plot()`` (one predictor:
    the data and the smooth) return their argument invisibly.

    .. rdoc end

    Notes
    -----
    With :math:`d_i(z) = \lVert x_i - z \rVert` and :math:`d_{(k)}(z)` the
    :math:`k`-th smallest, :math:`N_k(z) = \{i : d_i(z) \le d_{(k)}(z)\}`
    (ties kept) and :math:`\hat f(z) = |N_k(z)|^{-1} \sum_{i \in N_k(z)} y_i`;
    :math:`k = \max(1, \lfloor span\, n + 1/2 \rfloor)` without ``k``.
    :math:`df = \operatorname{tr} S = \sum_i 1/|N_k(x_i)|`,
    :math:`GCV = n\,RSS/(n - df)^2`.


    .. rdoc begin

    From the R help page:

    **Setting and estimator**

    Rows :math:`i = 1, \dots, n` with predictors :math:`x_i \in R^p` (one column: a
    scatterplot smoother) and response :math:`y_i`. For a point :math:`z` let
    :math:`d_i(z) = \lVert x_i - z \rVert` (Euclidean, on the scales given) and
    :math:`d_{(k)}(z)` the :math:`k`-th smallest of them. The neighbourhood is
    :math:`N_k(z) = \{i : d_i(z) \le d_{(k)}(z)\}` (rows tied at the :math:`k`-th distance
    are all kept, so it may hold more than :math:`k` rows) and

    .. math::

       \hat f(z) = \frac{1}{|N_k(z)|} \sum_{i \in N_k(z)} y_i,

    an estimate of :math:`f(z) = E[Y \mid X = z]`. Without ``k``,
    :math:`k = \max(1, \lfloor span \cdot n + 1/2 \rfloor)`.

    **Degrees of freedom and GCV**

    The fit at the data is :math:`\hat y = S y` with :math:`S_{ij} = 1/|N_k(x_i)|` for
    :math:`j \in N_k(x_i)`; each row is its own neighbour (distance 0), so the effective
    degrees of freedom (Hastie and Tibshirani 1990, sec. 3.5) are

    .. math::

       df = \operatorname{tr} S = \sum_i \frac{1}{|N_k(x_i)|},

    and with :math:`RSS = \sum_i (y_i - \hat y_i)^2`, :math:`GCV = n \, RSS / (n - df)^2` (Craven and
    Wahba 1978), a criterion for choosing :math:`k`. No standard errors: :math:`S` is
    not symmetric and the bias is not estimated.

    **Algorithm**

    For each point all :math:`n` squared distances, the :math:`k`-th smallest by
    selection (``std::nth_element``): time :math:`O(n (n + n_z) p)`, memory :math:`O(n)`.
    Nothing random.

    **Assumptions and what is not done**

    The smoother is consistent for a continuous :math:`f` when :math:`k \to \infty` and
    :math:`k/n \to 0`. Its bias is largest at the edges of the data, where every
    neighbour lies on one side (Berk's caution). Columns are used on the scales given:
    scale them first when they are not comparable. No missing values; no weights; no
    local slopes (see ``lwss()`` for local regression).

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Hastie, T. J. and Tibshirani, R. J. (1990). *Generalized Additive Models*. Chapman
    and Hall, London, secs. 2.3, 3.5.

    Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline functions.
    *Numerische Mathematik*, 31(4), 377-403. `https://doi.org/10.1007/BF01404567
    <https://doi.org/10.1007/BF01404567>`__

    .. rdoc end

    References
    ----------
    Berk (2016), sec. 2.5.1; Craven and Wahba (1978), Numer. Math. 31(4),
    377-403, doi:10.1007/BF01404567.
    """
    return jcall("knnsm", x=x, y=y, k=k, span=span, newx=newx)


def splss(x: Any, y: Any, w: Any = None, lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""The exact cubic smoothing spline, the kernel of R's ``splfit(type = "ss")``.

    Returns ``fit`` and ``lev`` (each row's fitted value and leverage),
    ``pred`` (at ``newx``), ``knots``, ``f`` and ``f2`` (values and second
    derivatives at the knots), ``lambda``, ``df``, ``rss``, ``gcv`` and
    ``grid`` (the GCV grid when neither ``lambda_`` nor ``df`` is given).

    Notes
    -----
    Minimises :math:`\sum_i w_i (y_i - f(x_i))^2 + \lambda \int f''^2`:
    :math:`(R + \lambda Q^\top W^{-1} Q)\gamma = Q^\top \bar y`,
    :math:`f = \bar y - \lambda W^{-1} Q \gamma` (Reinsch 1967; Green and
    Silverman 1994), :math:`df = \operatorname{tr} H` by Hutchinson and
    de Hoog (1985), :math:`GCV = n\,RSS/(n - df)^2` on
    :math:`\lambda = \bar w \bar h^3 10^t`, :math:`t = -6, -5.75, \dots, 6`,
    refined by golden section.

    References
    ----------
    Berk (2016), sec. 2.4, doi:10.1007/978-3-319-44048-4.
    """
    return jcall("splss", x=x, y=y, w=w, lambda_=lambda_, df=df, newx=newx)


def rspfit(x: Any, y: Any, deg: Any = 1, k: Any = 3, knots: Any = None, newx: Any = None,
           level: Any = 0.95) -> Any:
    r"""Regression splines of several predictors (Berk 2016, secs. 2.2.1-2.2.2).

    Returns ``coef``, ``se``, ``fit``, ``sefit``, ``pred``, ``sepred``,
    ``sigma``, ``df``, ``rss``, ``knots``, ``shift`` and ``scale`` (R adds
    the intervals).


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric vector or matrix (or data frame of numeric columns),
        no missing values, no constant column. For ``print()`` and ``plot()``, an
        ``rspfit`` object.
    y
        The response: one number per row of ``x``.
    deg
        The degree: 1 (piecewise linear) or 3 (cubic). Default 1.
    k
        The number of knots of each column at its quantiles, from 0 (a global
        polynomial), when ``knots`` is ``NULL`` (default 3).
    knots
        ``NULL`` (the default) for ``k`` knots at the quantiles of each column, or a
        list of one vector of knots per column (a vector for one predictor).
    newx
        ``NULL`` (the default; ``pred`` is then ``NULL``), or points at which to
        predict, with the columns of ``x``.
    level
        The level of the intervals, between 0 and 1 (default 0.95).

    Returns
    -------
    An object of class ``rspfit``, a list: ``coef`` and ``se``; ``fit``, a data frame
    (``fit``, ``se``, ``lo``, ``hi``) for the rows; ``pred``, the same at ``newx`` (or
    ``NULL``); ``sigma``; ``df``, :math:`n - q`; ``rss``; ``knots``, a list per column;
    ``shift`` and ``scale``, :math:`a_j` and :math:`s_j`; ``deg``, ``level``, ``x``,
    ``y``. ``print()`` and ``plot()`` (the data and the fit, one predictor) return
    their argument invisibly.

    .. rdoc end

    Notes
    -----
    :math:`E[y_i] = \beta_0 + \sum_j (\sum_{d \le D} \beta_{jd} z_{ij}^d +
    \sum_l \theta_{jl} ((x_{ij} - \kappa_{jl})/s_j)_+^D)`,
    :math:`z_{ij} = (x_{ij} - a_j)/s_j`, :math:`D \in \{1, 3\}`, knots at
    the quantiles :math:`q/(k+1)` unless given; least squares, covariance
    :math:`\hat\sigma^2 (X^\top X)^{-1}`, :math:`\hat\sigma^2 = RSS/(n-q)`.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    Rows :math:`i = 1, \dots, n`, predictors :math:`x_{ij}`, :math:`j = 1, \dots, p`, with
    minimum :math:`a_j` and range :math:`s_j`; scaled values
    :math:`z_{ij} = (x_{ij} - a_j)/s_j` and knots :math:`\kappa_{j1} < \dots < \kappa_{jK_j}`
    strictly inside the range (default: the quantiles :math:`q/(k+1)`,
    :math:`q = 1, \dots, k`, type 7). The model is

    .. math::

       E[y_i] = \beta_0 + \sum_{j=1}^p \Big( \sum_{d=1}^{D} \beta_{jd} z_{ij}^d + \sum_{l=1}^{K_j} \theta_{jl} \big( (x_{ij} - \kappa_{jl})/s_j \big)_+^D \Big),

    with :math:`D` = ``deg`` and :math:`(u)_+ = \max(u, 0)`: the truncated-power basis,
    continuous with :math:`D - 1` continuous derivatives at each knot. The coefficients
    are those of this scaled basis (``coef``, in the order intercept, then for each
    column its powers and its knots); the fitted values do not depend on the scaling.
    With the basis matrix :math:`X` (:math:`q` columns),
    :math:`\hat\beta = (X'X)^{-1}X'y` by Householder QR, :math:`\hat\sigma^2 = RSS/(n - q)`,
    :math:`\widehat{Var}(\hat\beta) = \hat\sigma^2 (X'X)^{-1}`, and at a point with basis
    row :math:`b` the fit :math:`b'\hat\beta` has standard error
    :math:`\hat\sigma \sqrt{b'(X'X)^{-1}b}` and the interval
    :math:`b'\hat\beta \pm t_{n-q, (1+level)/2} \cdot se`.

    **Assumptions and what is not done**

    The intervals assume the additive spline is the true mean function with independent
    errors of constant variance: Berk (2016, ch. 2) stresses that with knots chosen by
    looking at the data they are too narrow and that the fit is then a description, not
    a model (see ``ssinf()`` for inference after selection by sample splitting). No
    interactions between predictors (see ``tpsreg()`` for a surface in two predictors);
    outside the range of a column the polynomial pieces are extrapolated, unlike the
    natural spline of ``splfit()``. No missing values, no weights; knot choice is not
    automatic beyond quantiles.

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 5.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    .. rdoc end

    References
    ----------
    Berk (2016), secs. 2.2.1-2.2.2, doi:10.1007/978-3-319-44048-4.
    """
    return jcall("rspfit", x=x, y=y, deg=deg, k=k, knots=knots, newx=newx, level=level)


def tpsreg(x: Any, y: Any, lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""Thin-plate spline regression surface of two predictors (Berk 2016, sec. 2.6.1).

    Returns ``fit``, ``pred``, ``delta``, ``a``, ``lambda``, ``df``,
    ``rss``, ``gcv`` and ``grid``.


    .. rdoc begin

    Parameters
    ----------
    x
        The two predictors: a numeric matrix or data frame with two columns, no missing
        values. For ``print()`` and ``plot()``, a ``tpsreg`` object.
    y
        The response: one number per row of ``x``.
    lambda_
        ``NULL`` (default; chosen by ``df`` or by GCV), or the smoothing parameter: one
        positive number.
    df
        ``NULL`` (default), or the degrees of freedom to fit, above 3 and below
        :math:`n` (instead of ``lambda``).
    newx
        ``NULL`` (default; ``pred`` is ``NULL``), or points at which to evaluate the
        surface: a matrix with two columns.

    Returns
    -------
    An object of class ``tpsreg``, a list: ``fit``, :math:`\hat f(t_i)`; ``pred`` (at
    ``newx``, or ``NULL``); ``delta`` and ``a``; ``lambda``; ``df``; ``rss``;
    ``sigma``; ``gcv``; ``grid``, the GCV grid (a data frame, or ``NULL`` when
    ``lambda`` or ``df`` was given); ``x``, ``y``. ``print()`` and ``plot()`` (the
    surface on a grid, shaded with contours, and the points) return their argument
    invisibly.

    .. rdoc end

    Notes
    -----
    Minimises :math:`\sum_i (y_i - f(t_i))^2 + \lambda \iint f_{11}^2 +
    2 f_{12}^2 + f_{22}^2`: :math:`f(t) = a_0 + a_1 t_1 + a_2 t_2 + \sum_i
    \delta_i \eta(\lVert t - t_i \rVert)`, :math:`\eta(r) = r^2 \log r /
    (8\pi)`, :math:`(E + \lambda I)\delta + T a = y`, :math:`T^\top\delta =
    0`; :math:`df = n - \lambda\,\operatorname{tr}(Q_2^\top E Q_2 + \lambda
    I)^{-1}`; :math:`\lambda` given, by ``df`` or by GCV.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    Points :math:`t_i = (x_{i1}, x_{i2})`, :math:`i = 1, \dots, n`, response :math:`y_i`. The
    estimate minimises

    .. math::

       \sum_i (y_i - f(t_i))^2 + \lambda J(f), \quad J(f) = \iint f_{11}^2 + 2 f_{12}^2 + f_{22}^2 \, dt_1 \, dt_2,

    and is (Wahba 1990, ch. 2; Green and Silverman 1994, sec. 7.3)

    .. math::

       \hat f(t) = a_0 + a_1 t_1 + a_2 t_2 + \sum_i \delta_i \eta(\lVert t - t_i \rVert), \quad \eta(r) = \frac{r^2 \log r}{8 \pi},

    with :math:`(E + \lambda I)\delta + T a = y`, :math:`T'\delta = 0`,
    :math:`E_{ij} = \eta(\lVert t_i - t_j \rVert)`, :math:`T = [1, t_1, t_2]`; then
    :math:`J(\hat f) = \delta' E \delta`. A plane is not penalised: as
    :math:`\lambda \to \infty` the fit goes to the least-squares plane, as
    :math:`\lambda \to 0` to the interpolating spline.

    **Degrees of freedom, GCV, algorithm**

    With :math:`T = Q[R; 0]` (Householder), :math:`Q = [Q_1, Q_2]` and :math:`B = Q_2' E Q_2`
    (positive definite for distinct points not on a line),
    :math:`\delta = Q_2 (B + \lambda I)^{-1} Q_2' y`, :math:`\hat y = y - \lambda \delta`,
    :math:`a = R^{-1} Q_1' (\hat y - E \delta)` and

    .. math::

       df = tr H = n - \lambda \, tr (B + \lambda I)^{-1}.

    :math:`B` is reduced once to tridiagonal form by Householder reflections
    (:math:`O(n^3)`); each :math:`\lambda` then costs :math:`O(n)`: an :math:`LDL'`
    solve and the diagonal of the inverse by the recursion of Takahashi. ``lambda``
    given: that value; ``df`` given: bisection on :math:`\log \lambda`; neither: GCV,
    :math:`n\,RSS/(n - df)^2` (Craven and Wahba 1978), on the grid
    :math:`\lambda = \bar b \, 10^t`, :math:`t = -10, -9.75, \dots, 2`, refined by golden section
    to :math:`10^{-6}` in :math:`t`. Memory :math:`O(n^2)`: at most 3000 points.

    **Assumptions and what is not done**

    The two predictors enter on their own scales and the penalty is rotation invariant:
    put them on comparable scales unless they are coordinates. No standard errors
    (:math:`\hat\sigma^2 = RSS/(n - df)` is returned as ``sigma``); no more than two
    predictors (see ``gamfit()`` for additive smooths of many); duplicated points are
    allowed only with :math:`\lambda > 0`; no weights, no missing values.
    ``fields::Tps()`` and ``mgcv::gam(y ~ s(x1, x2, bs = "tp", k = n))`` fit the same family
    (their :math:`\lambda` scales differ).

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Wahba, G. (1990). *Spline Models for Observational Data*. SIAM, Philadelphia.
    `https://doi.org/10.1137/1.9781611970128
    <https://doi.org/10.1137/1.9781611970128>`__

    Green, P. J. and Silverman, B. W. (1994). *Nonparametric Regression and Generalized
    Linear Models*. Chapman and Hall, London, ch. 7.
    `https://doi.org/10.1007/978-1-4899-4473-3
    <https://doi.org/10.1007/978-1-4899-4473-3>`__

    Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline functions.
    *Numerische Mathematik*, 31(4), 377-403. `https://doi.org/10.1007/BF01404567
    <https://doi.org/10.1007/BF01404567>`__

    .. rdoc end

    References
    ----------
    Berk (2016), sec. 2.6.1; Wahba (1990), Spline Models for Observational
    Data, SIAM, doi:10.1137/1.9781611970128.
    """
    return jcall("tpsreg", x=x, y=y, lambda_=lambda_, df=df, newx=newx)


def krrfit(x: Any, y: Any, kern: Any = "radial", sigma: Any = None, degree: Any = 1,
           lambda_: Any = None, df: Any = None, newx: Any = None) -> Any:
    r"""Kernelised (kernel ridge) regression (Berk 2016, sec. 2.9).

    Returns ``fit``, ``pred``, ``alpha``, ``b``, ``lambda``, ``df``,
    ``rss``, ``gcv`` and ``grid``. ``sigma`` None: :math:`1/p`, as R.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, no missing values. For
        ``print()`` and ``predict()``, a ``krrfit`` object.
    y
        The response: one number per row of ``x``.
    kern
        The kernel: ``"radial"``, ``"anova"`` or ``"linear"``. Default ``"radial"``.
    sigma
        ``NULL`` (the default, :math:`1/p`), or the kernel's :math:`\sigma`: one
        positive number.
    degree
        The ANOVA kernel's :math:`D`: one whole number from 1. Default ``1``.
    lambda_
        ``NULL`` (the default), or the penalty: one positive number. With ``lambda``
        and ``df`` both ``NULL``, :math:`\lambda` is chosen by GCV.
    df
        ``NULL`` (the default), or the degrees of freedom to fit, above 1 and below
        :math:`n` (instead of ``lambda``).
    newx
        ``NULL`` (the default) for no predictions, or rows at which to predict, with
        the columns of ``x``.

    Returns
    -------
    An object of class ``krrfit``, a list: ``fit``, ``pred`` (at ``newx``, or
    ``NULL``), ``alpha``, ``b``, ``lambda``, ``df``, ``rss``, ``sigma``
    (:math:`\sqrt{RSS/(n - df)}`), ``gcv``, ``grid`` (the GCV grid, or ``NULL``),
    ``kern``, ``ksig`` (the kernel's :math:`\sigma`), ``degree``, ``x``, ``y``.
    ``predict()`` returns :math:`\hat f` at ``newx``; ``print()`` its argument
    invisibly.

    .. rdoc end

    Notes
    -----
    :math:`\hat f(x) = b + \sum_i \alpha_i k(x, x_i)` minimising
    :math:`\lVert y - K\alpha - b1 \rVert^2 + \lambda \alpha^\top K\alpha`;
    radial :math:`e^{-\sigma \lVert u-v \rVert^2}`, ANOVA
    :math:`(\sum_j e^{-\sigma (u_j - v_j)^2})^D`, linear :math:`u^\top v`;
    :math:`(K + \lambda I)\alpha + b1 = y`, :math:`1^\top\alpha = 0`.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    Rows :math:`i = 1, \dots, n`, predictors :math:`x_i \in R^p`, response :math:`y_i`;
    kernel :math:`k`: radial :math:`k(u, v) = \exp(-\sigma \lVert u - v \rVert^2)`; ANOVA
    :math:`k(u, v) = (\sum_{j=1}^p \exp(-\sigma (u_j - v_j)^2))^D` (:math:`D` = ``degree``, as
    ``kernlab::anovadot``); linear :math:`k(u, v) = u'v`. With :math:`K_{ij} = k(x_i, x_j)`,
    the estimate is :math:`\hat f(x) = b + \sum_i \alpha_i k(x, x_i)`, the minimiser of

    .. math::

       \lVert y - K\alpha - b 1 \rVert^2 + \lambda \alpha' K \alpha,

    the penalty being the squared norm of the kernel part in the reproducing-kernel
    Hilbert space of :math:`k` (Wahba 1990, ch. 1; Hastie, Tibshirani and Friedman
    2009, ch. 5); the intercept is not penalised. It solves
    :math:`(K + \lambda I)\alpha + b 1 = y`, :math:`1'\alpha = 0`. The fitted values are
    :math:`\hat y = H y` with :math:`df = tr H = n - \lambda \, tr (Q_2' K Q_2 + \lambda I)^{-1}`,
    :math:`Q_2` an orthonormal basis of the vectors orthogonal to :math:`1`.

    **Algorithm**

    As ``tpsreg()`` (with :math:`T = 1`): Householder reduction of :math:`T`, one
    tridiagonal reduction of :math:`Q_2' K Q_2` (:math:`O(n^3)`), then :math:`O(n)` per
    :math:`\lambda`. ``lambda`` given: that value; ``df`` given: bisection on
    :math:`\log\lambda`; neither: GCV :math:`n\,RSS/(n - df)^2` on a grid refined by
    golden section. At most 3000 rows.

    **Assumptions and what is not done**

    :math:`\sigma` is not tuned (default :math:`1/p`); columns enter on their scales
    (standardise them first unless comparable). The fit is a description of
    :math:`E[Y \mid X]`; Berk stresses that with :math:`\lambda` chosen on the same data
    the fit is optimistic and should be judged on test data (``tvtspl()``). No standard
    errors; no classification (see ``svmkr()``); no missing values. With the linear
    kernel the fit equals ridge regression of :math:`y` on the centred columns with
    penalty :math:`\lambda` (tested).

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of Statistical
    Learning*, 2nd ed. Springer, New York, ch. 5.
    `https://doi.org/10.1007/978-0-387-84858-7
    <https://doi.org/10.1007/978-0-387-84858-7>`__

    Wahba, G. (1990). *Spline Models for Observational Data*. SIAM, Philadelphia.
    `https://doi.org/10.1137/1.9781611970128
    <https://doi.org/10.1137/1.9781611970128>`__

    Karatzoglou, A., Smola, A., Hornik, K. and Zeileis, A. (2004). kernlab: an S4
    package for kernel methods in R. *Journal of Statistical Software*, 11(9), 1-20.
    `https://doi.org/10.18637/jss.v011.i09 <https://doi.org/10.18637/jss.v011.i09>`__

    .. rdoc end

    References
    ----------
    Berk (2016), sec. 2.9; Karatzoglou et al. (2004), J. Stat. Softw.
    11(9), doi:10.18637/jss.v011.i09.
    """
    if sigma is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        sigma = 1.0 / p
    return jcall("krrfit", x=x, y=y, kern=kern, sigma=sigma, degree=degree, lambda_=lambda_, df=df,
                 newx=newx)


def ssinf(x: Any, y: Any, frac: Any = 0.5, crit: Any = "aic", maxp: Any = None, level: Any = 0.95,
          seed: Any = 1) -> Any:
    r"""Inference after model selection by sample splitting (Berk 2016, sec. 2.8).

    Returns ``sel`` (columns from 1, in order of entry), ``crit``,
    ``split`` and ``naive`` (each ``est``, ``se``, ``t``, ``p``, ``lo``,
    ``hi``, ``df``) and ``rowsa``.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, no missing values. For
        ``print()``, an ``ssinf`` object.
    y
        The response: one number per row of ``x``.
    frac
        The share of the rows that selects: from 0 to 1, leaving at least 3 rows on
        each side (default 0.5).
    crit
        ``"aic"`` or ``"bic"`` (default ``"aic"``).
    maxp
        ``NULL`` (the default: :math:`\min(p, n_A - 2, n_B - 2)`), or the most predictors to
        choose: one whole number from 0, capped at that bound.
    level
        The level of the intervals, between 0 and 1 (default 0.95).
    seed
        The seed of the split: one whole number from 0 to 2147483647 (default 1).

    Returns
    -------
    An object of class ``ssinf``, a list: ``sel``, the chosen columns in the order they
    entered (names when ``x`` has them); ``crit``, :math:`C` after each step (the first
    for the intercept alone); ``split`` and ``naive``, data frames (``est``, ``se``,
    ``t``, ``p``, ``lo``, ``hi``) for the intercept and the chosen columns, on
    :math:`B` and on all rows, with their degrees of freedom in attribute ``df``;
    ``rowsa``, the rows of :math:`A`; ``level``. ``print()`` returns its argument
    invisibly.

    .. rdoc end

    Notes
    -----
    Rows split as R's ``sample.int(n)`` after ``set.seed(seed)``: the first
    :math:`n_A = \lfloor frac\,n + 1/2 \rfloor` select by forward
    least squares, adding while :math:`n_A \log(RSS_A/n_A) + k|M|` falls
    (:math:`k = 2` or :math:`\log n_A`); the rest refit the chosen model
    with t intervals on :math:`n_B - q` degrees of freedom.


    .. rdoc begin

    From the R help page:

    **Setting and procedure**

    Rows :math:`i = 1, \dots, n`, predictors :math:`x_{ij}`, :math:`j = 1, \dots, p`, response
    :math:`y_i`. A random set :math:`A` of :math:`n_A = \lfloor frac \cdot n + 1/2 \rfloor`
    rows (the first :math:`n_A` of the order ``sample.int(n)`` draws after
    ``set.seed(seed)``, R's default generator; ``tvtspl()`` draws the same) selects,
    the other :math:`n_B = n - n_A` rows :math:`B` infer.

    Selection on :math:`A`: start from the intercept; at each step add the predictor
    that most reduces the residual sum of squares, and keep it when it lowers

    .. math::

       C(M) = n_A \log(RSS_A(M)/n_A) + k \, |M|,

    :math:`|M|` the coefficients (intercept included), :math:`k = 2` (AIC) or
    :math:`\log n_A` (BIC) (``extractAIC()`` of R's ``lm``); stop otherwise, or after
    ``maxp`` predictors.

    Inference on :math:`B`: with :math:`X_B` the intercept and the chosen columns at
    the rows of :math:`B` (:math:`q` columns), :math:`\hat\beta = (X_B'X_B)^{-1}X_B'y_B`,
    :math:`\hat\sigma^2 = RSS_B/(n_B - q)`,
    :math:`se_j = \hat\sigma \sqrt{[(X_B'X_B)^{-1}]_{jj}}`, the interval
    :math:`\hat\beta_j \pm t_{n_B - q, (1+level)/2} \, se_j` and the two-sided p-value of
    :math:`H_0: \beta_j = 0` from :math:`t = \hat\beta_j/se_j` on :math:`n_B - q` degrees of
    freedom. Exact under a normal linear model for :math:`y` given the chosen columns;
    otherwise (Berk's view) they are intervals for the best linear approximation within
    the chosen columns, valid in large samples only with a sandwich variance, which is
    not done here.

    **Assumptions and what is not done**

    The guarantee is conditional on the model chosen on :math:`A` and holds because
    :math:`A` and :math:`B` are independent: rows that are not independent (repeat
    offenders) must be split by person beforehand. The price is half the data for each
    task, and another split gives another model. The simultaneous intervals of Berk,
    Brown, Buja, Zhang and Zhao (2013, PoSI), valid for any selection on all the data,
    and the exact conditional (selective) inference of Lee, Sun, Sun and Taylor (2016)
    are not computed: the help of their R packages (``PoSI``, ``selectiveInference``)
    describes them. Numeric predictors, no missing values; ties in the reduction go to
    the first column.

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Berk, R., Brown, L., Buja, A., Zhang, K. and Zhao, L. (2013). Valid post-selection
    inference. *The Annals of Statistics*, 41(2), 802-837.
    `https://doi.org/10.1214/12-AOS1077 <https://doi.org/10.1214/12-AOS1077>`__

    Lee, J. D., Sun, D. L., Sun, Y. and Taylor, J. E. (2016). Exact post-selection
    inference, with application to the lasso. *The Annals of Statistics*, 44(3),
    907-927. `https://doi.org/10.1214/15-AOS1371
    <https://doi.org/10.1214/15-AOS1371>`__

    .. rdoc end

    References
    ----------
    Berk (2016), sec. 2.8; Berk, Brown, Buja, Zhang and Zhao (2013), Ann.
    Statist. 41(2), 802-837, doi:10.1214/12-AOS1077.
    """
    return jcall("ssinf", x=x, y=y, frac=frac, crit=crit, maxp=maxp, level=level, seed=seed)


def adlas(x: Any, y: Any, gamma: Any = 1, init: Any = None, pf: Any = None, lambda_: Any = None,
          nlam: Any = 100, lmr: Any = 1e-3, fold: Any = 10, seed: Any = 1, tol: Any = 1e-10,
          maxit: Any = 1e5) -> Any:
    r"""Adaptive lasso and lasso with penalty factors (Zou 2006).

    Returns ``lambda``, ``a0``, ``beta`` (p by path), ``df``, ``cvm``,
    ``cvse``, ``best`` (from 1), ``w``, ``init`` and ``conv``.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, no missing values. For
        ``print()``, ``coef()``, ``predict()`` and ``plot()``, an ``adlas`` object
        (``object`` for ``coef()`` and ``predict()``).
    y
        The response: one number per row of ``x``.
    gamma
        The power :math:`\gamma` of the adaptive weights: one number from 0 (0: the
        plain lasso on these scales). Default ``1``.
    init
        ``NULL`` (least squares), or initial estimates, one per column.
    pf
        ``NULL`` (the adaptive weights), or penalty factors, one per column, from 0
        (used instead of the adaptive weights).
    lambda_
        ``NULL`` (a path of ``nlam`` values from :math:`\lambda_{max}`, see Algorithm),
        or a decreasing path of penalties from 0.
    nlam
        The length of a path chosen here and the ratio of its last to its first value
        (above 0). Defaults ``nlam = 100``, ``lmr = 0.001``.
    lmr
        The length of a path chosen here and the ratio of its last to its first value
        (above 0). Defaults ``nlam = 100``, ``lmr = 0.001``.
    fold
        0, or the folds of cross-validation: from 2 to :math:`n`. Default ``10``.
    seed
        The seed of the folds: one whole number from 0. Default ``1``.
    tol
        The convergence threshold and the most passes. Defaults ``tol = 1e-10``,
        ``maxit = 1e5``.
    maxit
        The convergence threshold and the most passes. Defaults ``tol = 1e-10``,
        ``maxit = 1e5``.

    Returns
    -------
    An object of class ``adlas``, a list: ``lambda``, ``a0``, ``beta`` (:math:`p` by
    ``length(lambda)``), ``df`` (non-zero coefficients), ``cvm``, ``cvse``, ``best``
    (empty without folds), ``w`` (the weights; ``Inf`` for a column kept at 0),
    ``init``, ``conv``. ``coef()`` returns the intercept and coefficients at ``s``,
    ``predict()`` the fitted values at ``newx``; ``print()`` and ``plot()`` (the
    coefficient paths against :math:`\log\lambda`) return their argument invisibly.

    .. rdoc end

    Notes
    -----
    Minimises :math:`(2n)^{-1}\sum_i (y_i - a_0 - x_i^\top b)^2 + \lambda
    \sum_j w_j |b_j|` on the columns as given, :math:`w_j` = ``pf`` or
    :math:`|\tilde b_j|^{-\gamma}` (``init``, least squares by default), by
    cyclical coordinate descent; folds from R's ``sample.int(n)`` after
    ``set.seed(seed)``, position :math:`q` to fold :math:`q \bmod K`.
    ``glmnet(penalty.factor = w, standardize = FALSE)`` at
    :math:`\lambda \sum_j w_j / p` gives the same fit.


    .. rdoc begin

    From the R help page:

    **Estimator**

    Rows :math:`i = 1, \dots, n`, predictors :math:`x_i \in R^p` on their own scales (not
    standardised), response :math:`y_i`. For each :math:`\lambda` of a decreasing path,

    .. math::

       (\hat a_0, \hat b) = \arg\min_{a_0, b} \frac{1}{2n} \sum_i (y_i - a_0 - x_i' b)^2 + \lambda \sum_j w_j |b_j|,

    with :math:`w_j` = ``pf`` when given, else :math:`w_j = |\tilde b_j|^{-\gamma}`,
    :math:`\tilde b` = ``init`` or, by default, the least-squares coefficients (Zou
    2006). :math:`w_j = 0`: :math:`b_j` is not penalised; :math:`\tilde b_j = 0`
    (:math:`w_j = \infty`): :math:`b_j = 0`. The solution satisfies, with
    :math:`r = y - \hat a_0 - X \hat b`, :math:`x_j' r / n = \lambda w_j \operatorname{sign}(\hat b_j)`
    when :math:`\hat b_j \ne 0` and :math:`|x_j' r| / n \le \lambda w_j` otherwise (tested).

    **Assumptions**

    Zou (2006, Section 2, p. 1419) assumes :math:`y_i = x_i'\beta^* + \epsilon_i` with iid
    errors of mean 0 and variance :math:`\sigma^2`, and :math:`X'X/n \to C` positive
    definite; :math:`\tilde b` root-:math:`n` consistent (the least-squares default is)
    and :math:`\gamma > 0`. His Theorem 2 (p. 1420), in his scale
    :math:`\lambda_n = 2n\lambda`: if :math:`\lambda_n/\sqrt n \to 0` and
    :math:`\lambda_n n^{(\gamma - 1)/2} \to \infty`, the set of nonzero coefficients is
    selected with probability tending to 1 and the nonzero coefficients are
    :math:`\sqrt n`-asymptotically normal with covariance :math:`\sigma^2 C_{11}^{-1}`,
    as if the true model were known. Both are limits as :math:`n` grows with :math:`p`
    fixed; a :math:`\lambda` chosen by cross-validation on one sample is not shown to
    satisfy them.

    **Algorithm**

    Cyclical coordinate descent on centred columns (Friedman, Hastie and Tibshirani
    2010): :math:`b_j \leftarrow S(g_j + s_j b_j, \lambda w_j) / s_j`, :math:`g_j` the inner
    product of the centred column with the residual over :math:`n`, :math:`s_j` its
    mean square, :math:`S(u, t) = \operatorname{sign}(u)(|u| - t)_+`; passes until no move
    :math:`s_j \Delta_j^2` reaches ``tol`` (at most ``maxit`` passes in all, else
    ``conv`` is ``FALSE``), warm starts along the path. Without ``lambda`` the path has
    ``nlam`` values from :math:`\lambda_{max} = \max_j |x_j' (y - \bar y)| / (n w_j)` (which
    zeroes every penalised coefficient when none is unpenalised) down to ``lmr`` times
    it, evenly on the log scale. With ``fold`` :math:`K \ge 2` the rows are dealt into
    folds (position :math:`q` of ``sample.int(n)`` after ``set.seed(seed)`` goes to
    fold :math:`q \bmod K`); ``cvm`` is the mean over folds of the held-out mean squared
    error at each :math:`\lambda`, ``cvse`` their standard deviation over
    :math:`\sqrt K`; ``best`` the index of the minimum and of the largest
    :math:`\lambda` within one standard error of it. The weights are computed once on
    all rows (not within folds), as Zou's procedure is usually run: the cross-validated
    error is then somewhat optimistic.

    **Relation to glmnet and what is not done**

    ``glmnet::glmnet(x, y, penalty.factor = w, standardize = FALSE)`` solves the same problem
    with its :math:`\lambda` equal to :math:`\lambda \sum_j w_j / p` here (glmnet rescales
    the factors to sum to :math:`p`); tested to :math:`10^{-6}`. Gaussian loss only; no
    standard errors (Berk: none are valid after the lasso selects, see ``ssinf()``); no
    group or fused penalties; columns are not scaled (scale them first for a scale-free
    lasso, or use ``enpath()``).

    **References**

    Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal of the
    American Statistical Association*, 101(476), 1418-1429.
    `https://doi.org/10.1198/016214506000000735
    <https://doi.org/10.1198/016214506000000735>`__

    Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths for
    generalized linear models via coordinate descent. *Journal of Statistical
    Software*, 33(1), 1-22. `https://doi.org/10.18637/jss.v033.i01
    <https://doi.org/10.18637/jss.v033.i01>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 2, pp. 55-127. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    References
    ----------
    Zou (2006), J. Amer. Statist. Assoc. 101(476), 1418-1429,
    doi:10.1198/016214506000000735.
    """
    return jcall("adlas", x=x, y=y, gamma=gamma, init=init, pf=pf, lambda_=lambda_, nlam=nlam, lmr=lmr,
                 fold=fold, seed=seed, tol=tol, maxit=maxit)


def svrfit(x: Any, y: Any, kern: Any = "radial", cost: Any = 1, epsilon: Any = 0.1, gamma: Any = None,
           coef0: Any = 0, degree: Any = 3, eps: Any = 0.001, maxit: Any = 1e6, newx: Any = None) -> Any:
    r"""Epsilon support vector regression (Berk 2016, sec. 7.2.4).

    Returns ``fit``, ``pred``, ``coef``, ``sv`` (from 1), ``b``, ``obj``,
    ``iter`` and ``conv``. ``gamma`` None: :math:`1/p`, as R.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, no missing values. For
        ``print()``, an ``svrfit`` object.
    y
        The response: one number per row of ``x``.
    kern
        ``"radial"``, ``"linear"`` or ``"polynomial"`` (default ``"radial"``).
    cost
        The bound :math:`C`: one positive number. Default ``1``.
    epsilon
        The half width of the insensitive tube: one number from 0 (default 0.1).
    gamma
        ``NULL`` (:math:`1/p`) or one positive number.
    coef0
        :math:`c_0` and :math:`d` of the polynomial kernel (``degree`` default 3).
    degree
        :math:`c_0` and :math:`d` of the polynomial kernel (``degree`` default 3).
    eps
        The stopping tolerance: one positive number. Default ``0.001``.
    maxit
        The most iterations, for ``svrfit()`` (default 1e6).
    newx
        ``NULL`` (the default: ``pred`` is ``NULL``), or rows at which to predict, for
        ``svrfit()``.

    Returns
    -------
    An object of class ``svrfit``, a list: ``fit``, ``pred`` (or ``NULL``), ``coef``
    (:math:`\alpha_i - \alpha_i^*`, one per row), ``sv`` (the rows with a non-zero
    coefficient), ``b``, ``obj`` (the dual objective), ``iter``, ``conv``, and the
    settings and data ``predict()`` reads. ``predict()`` returns :math:`\hat f` at
    ``newx``.

    .. rdoc end

    Notes
    -----
    Dual: :math:`\min \tfrac12 (\alpha-\alpha^*)^\top K (\alpha-\alpha^*) +
    \epsilon \sum (\alpha_i + \alpha_i^*) - \sum y_i (\alpha_i -
    \alpha_i^*)`, :math:`0 \le \alpha, \alpha^* \le C`,
    :math:`\sum(\alpha_i - \alpha_i^*) = 0`; SMO with second-order working
    sets (Fan, Chen and Lin 2005) as LIBSVM;
    :math:`\hat f(x) = \sum_i (\alpha_i - \alpha_i^*) K(x_i, x) + b`.


    .. rdoc begin

    From the R help page:

    **Model and estimator**

    Rows :math:`i = 1, \dots, n`, :math:`x_i \in R^p`, :math:`y_i`; kernel :math:`K`: radial
    :math:`\exp(-\gamma \lVert u - v \rVert^2)`, linear :math:`u'v`, polynomial
    :math:`(\gamma u'v + c_0)^d`. The primal problem (Vapnik 1995; Smola and Schoelkopf 2004) is :math:`\min \frac12 \lVert w \rVert^2 + C \sum_i |y_i - f(x_i)|_\epsilon` with
    :math:`|r|_\epsilon = \max(0, |r| - \epsilon)`; its dual is

    .. math::

       \min_{\alpha, \alpha^*} \frac12 (\alpha - \alpha^*)' K (\alpha - \alpha^*) + \epsilon \sum_i (\alpha_i + \alpha_i^*) - \sum_i y_i (\alpha_i - \alpha_i^*)

    subject to :math:`0 \le \alpha_i, \alpha_i^* \le C`,
    :math:`\sum_i (\alpha_i - \alpha_i^*) = 0`, and
    :math:`\hat f(x) = \sum_i (\alpha_i - \alpha_i^*) K(x_i, x) + b`.

    **Algorithm**

    The dual in :math:`2n` variables with labels :math:`\pm 1`, as LIBSVM writes it
    (Chang and Lin 2011), solved by sequential minimal optimisation: the pair of
    maximal violation with the second-order choice of Fan, Chen and Lin (2005), moved
    to its optimum in the box; stop when the violation :math:`m(\alpha) - M(\alpha) <`
    ``eps`` (LIBSVM's criterion) or after ``maxit`` iterations (``conv`` is then
    ``FALSE``, with a warning). :math:`b = -\rho`, :math:`\rho` the mean of
    :math:`y_t G_t` over free variables (LIBSVM's rule otherwise). Kernel columns are
    recomputed: :math:`O(n p)` per iteration, no cache. Nothing random.

    **Relation to e1071 and what is not done**

    ``e1071::svm(x, y, type = "eps-regression", scale = FALSE, kernel =, gamma =, cost =, epsilon =, tolerance = eps)``
    solves the same problem; fitted values, :math:`b` and the support vectors agree to
    about ``eps`` (tested at :math:`10^{-8}`). Columns are not scaled here (e1071
    scales by default). No :math:`\nu`-regression, no intervals, no tuning of
    :math:`C`, :math:`\epsilon`, :math:`\gamma` (use ``tvtspl()`` evaluation data).

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 7, pp. 291-310. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Smola, A. J. and Schoelkopf, B. (2004). A tutorial on support vector regression.
    *Statistics and Computing*, 14(3), 199-222.
    `https://doi.org/10.1023/B:STCO.0000035301.49549.88
    <https://doi.org/10.1023/B:STCO.0000035301.49549.88>`__

    Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection using second
    order information for training support vector machines. *Journal of Machine
    Learning Research*, 6, 1889-1918.

    Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector machines.
    *ACM Transactions on Intelligent Systems and Technology*, 2(3), 27.
    `https://doi.org/10.1145/1961189.1961199
    <https://doi.org/10.1145/1961189.1961199>`__

    .. rdoc end

    References
    ----------
    Smola and Schoelkopf (2004), Stat. Comput. 14(3), 199-222,
    doi:10.1023/B:STCO.0000035301.49549.88.
    """
    if gamma is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        gamma = 1.0 / p
    return jcall("svrfit", x=x, y=y, kern=kern, cost=cost, epsilon=epsilon, gamma=gamma, coef0=coef0,
                 degree=degree, eps=eps, maxit=maxit, newx=newx)


def adbm1(x: Any, y: Any, w: Any = None, ntree: Any = 100, depth: Any = 1, minnode: Any = 10,
          newx: Any = None) -> Any:
    r"""Discrete AdaBoost.M1, the kernel of R's ``sgbst(fam = "adam1")``.

    ``y``: class codes 0, 1, ... Returns ``alpha``, ``err``, ``votes`` and
    ``pvotes`` (rows by classes) and the trees (``off``, ``var``, ``cut``,
    ``lft``, ``rgt``, ``cls``, indices from 0).

    Notes
    -----
    :math:`err_m = \sum_i v_i I(y_i \ne G_m(x_i))`,
    :math:`\alpha_m = \log((1 - err_m)/err_m)`,
    :math:`v_i \leftarrow v_i e^{\alpha_m I(y_i \ne G_m(x_i))}` renormalised;
    forecast :math:`\arg\max_k \sum_m \alpha_m I(G_m(x) = k)`; stop at
    :math:`err_m \ge 1/2` (tree dropped) or :math:`err_m = 0`.

    References
    ----------
    Freund and Schapire (1997), J. Comput. System Sci. 55(1), 119-139,
    doi:10.1006/jcss.1997.1504; Berk (2016), sec. 6.2.
    """
    return jcall("adbm1", x=x, y=y, w=w, ntree=ntree, depth=depth, minnode=minnode, newx=newx)


def rfijv(x: Any, y: Any, newx: Any, ntree: Any = 500, mtry: Any = None, minnode: Any = 5, frac: Any = 1,
          repl: Any = True, hon: Any = False, imb: Any = 0, seed: Any = 1) -> Any:
    r"""Infinitesimal-jackknife variance of a regression forest's predictions, the kernel of R's
    ``rfor(ijv = TRUE)``.

    Returns ``pred``, ``var``, ``se``, ``trees`` (newx rows by trees) and
    ``inbag`` (the in-bag counts, rows within trees).

    Notes
    -----
    :math:`C_i = B^{-1} \sum_b (N_{bi} - \bar N_i)(t_b - \bar t)`; with
    replacement :math:`V = \sum_i C_i^2 - n B^{-2} \sum_b (t_b - \bar t)^2`
    (Wager, Hastie and Efron 2014, eq. 7); without,
    :math:`V = \frac{n-1}{n} (\frac{n}{n-s})^2 \sum_i C_i^2` (Wager and
    Athey 2018, eq. 8).

    References
    ----------
    Wager, Hastie and Efron (2014), J. Mach. Learn. Res. 15, 1625-1651;
    Berk (2016), sec. 5.12.
    """
    return jcall("rfijv", x=x, y=y, newx=newx, ntree=ntree, mtry=mtry, minnode=minnode, frac=frac,
                 repl=repl, hon=hon, imb=imb, seed=seed)


def marsfit(x: Any, y: Any, degree: Any = 1, nk: Any = None, nknot: Any = 50, thresh: Any = 0.001,
            penalty: Any = None, newx: Any = None) -> Any:
    r"""Multivariate adaptive regression splines (Friedman 1991; Berk 2016, sec. 3.14).

    Returns ``coef``, the hinges of the kept terms (``tid``, ``var`` from
    1, ``knot``, ``sign``), ``fit``, ``pred``, ``rss``, ``gcv``, ``rsq``,
    ``nfwd`` and ``path``. ``nk`` None: :math:`\min(200, \max(20, 2p)) + 1`.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, no missing values. For
        ``print()``, a ``marsfit`` object.
    y
        The response: one number per row of ``x``.
    degree
        The most factors in a term (1, the default: additive).
    nk
        ``NULL`` (:math:`\min(200, \max(20, 2p)) + 1`, as 'earth'), or the most terms of
        the forward pass, from 3.
    nknot
        The most knots tried per variable and parent. Default 50.
    thresh
        The forward pass stops when the best fall in RSS is below ``thresh`` times the
        RSS: from 0 to 1. Default 0.001.
    penalty
        ``NULL``, or :math:`d` of the GCV, from 0.
    newx
        ``NULL``, or rows at which to predict.

    Returns
    -------
    An object of class ``marsfit``, a list: ``coef`` (named by the terms); ``terms``, a
    data frame of the hinges of the kept terms (``term``, ``var``, ``knot``, ``sign``);
    ``fit``; ``pred`` (or ``NULL``); ``rss``; ``gcv``; ``rsq``; ``nfwd``, the terms of
    the forward pass; ``path``, a data frame (``size``, ``rss``, ``gcv``) of the
    backward pass; ``nm``. ``predict()`` returns :math:`\hat f` at ``newx``; ``print()``
    its argument invisibly.

    .. rdoc end

    Notes
    -----
    Forward: add the hinge pair :math:`B_m(x)\max(0, \pm(x_v - t))` of
    largest fall in RSS (scored exactly by projection); backward: drop the
    term of least RSS rise; keep the subset of least
    :math:`GCV = (RSS/n)/(1 - C/n)^2`, :math:`C = |S| + d(|S| - 1)/2`.


    .. rdoc begin

    From the R help page:

    **Model**

    Rows :math:`i = 1, \dots, n`, :math:`x_i \in R^p`, :math:`y_i`. A hinge is
    :math:`h(x) = \max(0, s(x_v - t))`, :math:`s = \pm 1`; a term :math:`B_m` is the intercept
    or a product of hinges in distinct variables (at most ``degree`` of them); the fit
    is :math:`\hat f(x) = \sum_{m \in S} \hat\beta_m B_m(x)` with least-squares
    :math:`\hat\beta`.

    **Algorithm**

    Forward pass (Friedman 1991, Algorithm 2): from :math:`\{1\}`, repeatedly add the
    pair :math:`B_m(x)\max(0, x_v - t)` and :math:`B_m(x)\max(0, t - x_v)` over parents
    :math:`B_m` of fewer than ``degree`` factors, variables :math:`v` not in
    :math:`B_m` and knots :math:`t` among the distinct values of :math:`x_v` where
    :math:`B_m > 0` (the largest left out; when more than ``nknot`` remain, ``nknot`` of
    them evenly spaced in rank, the first and last included) that lowers the residual
    sum of squares most; a member of the pair that is a linear combination of the
    current terms is not added. Each candidate is scored exactly, by the projection of
    the residual on the pair orthogonalised against the current terms (Gram-Schmidt,
    twice): :math:`O(n M)` per candidate. Stop at ``nk`` terms, or when the best fall in
    RSS is below ``thresh`` times the current RSS. Backward pass: from the :math:`M`
    forward terms, remove one at a time (never the intercept) the term whose removal
    raises the RSS least (each subset refitted by least squares); among the :math:`M`
    nested subsets keep the one of least

    .. math::

       GCV = \frac{RSS/n}{(1 - C/n)^2}, \quad C = |S| + d \frac{|S| - 1}{2},

    :math:`d` = ``penalty`` (default 2 for ``degree = 1``, else 3), the criterion of
    Friedman (1991) as 'earth' computes it. Nothing random.

    **Relation to earth and what is not done**

    ``earth::earth(x, y, degree =, nk =, thresh =, penalty =, pmethod = "backward")`` runs the same
    search, but with Friedman's fast updating, minimum spans between knots
    (``minspan``, ``endspan``) and its own knot set, so knots and terms can differ
    slightly; on a hinge-shaped test function both find the same variables and knots
    near the true one, this RSS no larger (tested). No standard errors (Berk: they
    ignore the search), no generalised (logistic) MARS, no linear-only predictors, no
    variable importance; categorical columns must be coded as numbers. Time of the
    forward pass about :math:`O(nk^3 \, p \, nknot \, n)`.

    **References**

    Friedman, J. H. (1991). Multivariate adaptive regression splines. *The Annals of
    Statistics*, 19(1), 1-67. `https://doi.org/10.1214/aos/1176347963
    <https://doi.org/10.1214/aos/1176347963>`__

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 3, pp. 129-186. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    .. rdoc end

    References
    ----------
    Friedman (1991), Ann. Statist. 19(1), 1-67, doi:10.1214/aos/1176347963.
    """
    if nk is None:
        p = len(x[0]) if hasattr(x[0], "__len__") else 1
        nk = min(200, max(20, 2 * p)) + 1
    return jcall("marsfit", x=x, y=y, degree=degree, nk=nk, nknot=nknot, thresh=thresh, penalty=penalty,
                 newx=newx)


def gastep(nv: Any, pop: Any = None, fit: Any = None, gen: Any = 0, seed: Any = 1, type: Any = "binary",
           lo: Any = None, hi: Any = None, popsize: Any = 50, pc: Any = 0.8, pm: Any = None, elite: Any = 2,
           tour: Any = 3, xover: Any = "uniform", sigma: Any = 0.1) -> Any:
    r"""One generation of the genetic algorithm of R's ``gaopt()`` (Berk 2016, sec. 8.3).

    Without ``pop``: the first population from ``seed``. With ``pop`` and
    its ``fit`` (larger better): the next population, drawn from
    ``seed + 1 + gen``. A Python loop that computes ``fit`` between calls,
    with ``gen`` = 0, 1, ..., runs the search R's ``gaopt()`` runs.

    Notes
    -----
    Elitism (``elite`` kept), tournament selection of size ``tour``,
    uniform or one-point crossover with probability ``pc``, mutation per
    gene with probability ``pm`` (default :math:`1/q`): a flip, or
    :math:`c_j + \sigma (hi_j - lo_j) Z` clipped.
    """
    return jcall("gastep", nv=nv, pop=pop, fit=fit, gen=gen, seed=seed, type=type, lo=lo, hi=hi,
                 popsize=popsize, pc=pc, pm=pm, elite=elite, tour=tour, xover=xover, sigma=sigma)


def gasel(x: Any, y: Any, lrn: Any = "ols", fold: Any = 5, popsize: Any = 50, maxgen: Any = 100,
          stall: Any = 20, pc: Any = 0.8, pm: Any = None, elite: Any = 2, tour: Any = 3,
          xover: Any = "uniform", seed: Any = 1) -> Any:
    r"""Predictor selection by the genetic algorithm and cross-validated loss (Berk 2016, sec. 8.3).

    Returns ``sel`` (columns from 1), ``loss``, ``hist``, ``ngen``,
    ``nfit``, ``pop`` and ``fold``.


    .. rdoc begin

    Parameters
    ----------
    x
        For ``gasel()``: the predictors (a numeric matrix, no missing values) and the
        response (0/1 for ``"logit"``).
    y
        For ``gasel()``: the predictors (a numeric matrix, no missing values) and the
        response (0/1 for ``"logit"``).
    lrn
        For ``gasel()``: ``"ols"`` or ``"logit"``.
    fold
        For ``gasel()``: the folds :math:`K`, from 2 to :math:`n`.
    popsize
        The population size (from 2), the most generations and the generations without
        improvement that stop it. Defaults ``popsize = 50``, ``maxgen = 100``,
        ``stall = 20``.
    maxgen
        The population size (from 2), the most generations and the generations without
        improvement that stop it. Defaults ``popsize = 50``, ``maxgen = 100``,
        ``stall = 20``.
    stall
        The population size (from 2), the most generations and the generations without
        improvement that stop it. Defaults ``popsize = 50``, ``maxgen = 100``,
        ``stall = 20``.
    pc
        The crossover and mutation probabilities (``pm`` ``NULL``: :math:`1/q`).
        Default ``0.8``.
    pm
        The crossover and mutation probabilities (``pm`` ``NULL``: :math:`1/q`).
        Default ``0.8``.
    elite
        The members kept unchanged (below ``popsize``) and the tournament size.
        Defaults ``elite = 2``, ``tour = 3``.
    tour
        The members kept unchanged (below ``popsize``) and the tournament size.
        Defaults ``elite = 2``, ``tour = 3``.
    xover
        ``"uniform"`` or ``"onepoint"``. Default ``"uniform"``.
    seed
        The seed: one whole number from 0, with ``seed + maxgen`` at most 2147483647.
        Default ``1``.

    Returns
    -------
    ``gaopt()``: a list of class ``gaopt``: ``par``, the best chromosome; ``value``,
    its fitness; ``hist``, the best fitness after each generation; ``ngen``; ``pop``,
    the last population. ``gasel()``: a list of class ``gasel``: ``sel``, the chosen
    columns (names when ``x`` has them); ``loss``, their cross-validated loss;
    ``hist``, the best loss after each generation; ``ngen``; ``nfit``, the distinct
    subsets fitted; ``pop``; ``fold``, the fold of each row (from 0). ``print()``
    returns its argument invisibly.

    .. rdoc end

    Notes
    -----
    Fitness: minus the K-fold cross-validated loss (squared error for
    ``"ols"``, deviance for ``"logit"``) pooled over held-out rows and
    divided by :math:`n`; folds from R's ``sample.int(n)`` after
    ``set.seed(seed)``.

    .. rdoc begin

    From the R help page:

    **Algorithm**

    A population of :math:`N` = ``popsize`` chromosomes :math:`c \in \{0, 1\}^q` (binary)
    or :math:`c \in \prod_j [lo_j, hi_j]` (real-coded) is drawn uniformly. Each generation:
    the fitness :math:`F(c)` of every member is computed (larger is better; ``NaN``
    counts as :math:`-\infty`); the ``elite`` fittest are copied unchanged (ties: the
    earlier row); the rest are children of pairs, each parent the fittest of ``tour``
    members drawn with replacement (tournament selection; ties: the first drawn),
    crossed with probability ``pc`` (``"uniform"``: each gene swapped with probability
    1/2; ``"onepoint"``: the genes from a cut drawn in :math:`2, \dots, q` swapped) and
    mutated gene by gene with probability ``pm`` (default :math:`1/q`): a flip, or for
    real-coded genes :math:`c_j + \sigma (hi_j - lo_j) Z`, :math:`Z \sim N(0, 1)`, clipped to
    the bounds. The run stops after ``maxgen`` generations or when the best fitness has
    not strictly risen for ``stall`` generations; the best chromosome met (the first of
    equals) is returned. Every draw is from the compiled generator (R's
    Mersenne-Twister, Inversion and Rejection, seeded): the first population from
    ``seed``, the step after generation :math:`g = 1, 2, \dots` from ``seed`` :math:`+ g`;
    R's own random state is not used, so a seed gives the same run here and from the
    command line and every binding. ``gaopt()`` calls the step kernel ``gastep``, which
    the other bindings call the same way.

    **Predictor selection (gasel)**

    Gene :math:`j` switches predictor :math:`j` on. The fitness is minus the
    :math:`K`-fold cross-validated loss of the learner fitted to an intercept and the
    chosen columns: ``"ols"``, least squares, loss :math:`(y - \hat y)^2`; ``"logit"``,
    logistic regression by Newton's method (at most 50 steps, relative tolerance
    :math:`10^{-10}`), loss the deviance :math:`-2[y \log \hat p + (1 - y) \log(1 - \hat p)]`,
    :math:`\hat p` kept in :math:`[10^{-10}, 1 - 10^{-10}]`; summed over the held-out rows
    of all folds and divided by :math:`n`. A failed fit (singular, or no convergence,
    as under separation) has loss :math:`+\infty`. Folds: the row at position :math:`q`
    of ``sample.int(n)`` after ``set.seed(seed)`` goes to fold :math:`q \bmod K` (as
    ``adlas()``). Each distinct subset is fitted once.

    **Assumptions and what is not done**

    A genetic algorithm is a heuristic: it is not guaranteed to find the maximum (tests
    check that it finds the one brute force finds on small problems, :math:`2^6`
    subsets). The loss of the chosen subset is optimistic, being the minimum over the
    subsets visited: estimate the error of the chosen model on test data
    (``tvtspl()``); inference on it needs ``ssinf()``. Reinforcement learning, which
    Berk (2016, ch. 8) discusses only conceptually, is not implemented.

    **References**

    Berk, R. A. (2016). *Statistical Learning from a Regression Perspective*, 2nd ed.
    Springer, Cham, ch. 8, pp. 311-323. `https://doi.org/10.1007/978-3-319-44048-4
    <https://doi.org/10.1007/978-3-319-44048-4>`__

    Holland, J. H. (1975). *Adaptation in Natural and Artificial Systems*. University
    of Michigan Press, Ann Arbor.

    Goldberg, D. E. (1989). *Genetic Algorithms in Search, Optimization, and Machine
    Learning*. Addison-Wesley, Reading, MA.

    .. rdoc end

    """
    return jcall("gasel", x=x, y=y, lrn=lrn, fold=fold, popsize=popsize, maxgen=maxgen, stall=stall, pc=pc,
                 pm=pm, elite=elite, tour=tour, xover=xover, sigma=0.1, type="binary", seed=seed)
