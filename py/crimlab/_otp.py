# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
r"""Person-year tables of the OTIS data, counts with a cluster intercept,
Bayesian networks and the joins of NIBRS and NCVS files, through
clab_jrun() (cli/jotp.inc, cli/jcnt.inc, cli/jbnet.inc, cli/jjoin.inc):
the functions of R of the same names, as in ``_j``, and ``lrncmp()``. A data frame is a
dict of columns. ``otpyr()``, ``cxyoy()``, ``cxvol()`` and ``cxdml()``
take the table itself (R also downloads it by its key). The attribute
``unmatched`` of R's ``nibjn()`` and ``ncvjn()`` is not returned."""

from __future__ import annotations

from typing import Any

from ._util import jcall


def plcvol(ra: Any, rb: Any, id: Any, ord: Any = "region") -> Any:  # noqa: A002
    r"""Placement volatility per person (or person-year).

    Arguments and result as R's ``plcvol()``.


    .. rdoc begin

    Returns
    -------
    A data frame of class ``plcvol``, one row per person-year in the order of first
    appearance: ``id`` (the labels, one column each when ``id`` is a list), ``n``
    (records), ``within``, ``across`` and ``vm`` (their sum).

    .. rdoc end

    Notes
    -----
    For the records :math:`r = 1, \dots, n_k` of key :math:`k` (records with
    a missing region or label dropped), sorted by the region at placement
    :math:`a_r` (``ord="region"``, text by its bytes) or kept in their order
    (``"given"``): ``within`` :math:`= \sum_r 1[a_r \ne b_r]` (:math:`b_r`
    the most recent region), ``across`` :math:`= \sum_{r \ge 2} 1[a_r \ne
    a_{r-1}]`, ``vm`` their sum, ``n`` :math:`= n_k`. Keys in order of first
    appearance.

    .. rdoc begin

    From the R help page:

    The first sum does not depend on the order of the records, the second does. A
    release without placement dates fixes no order, so ``ord`` says which is used:
    ``"region"`` sorts each person-year's records by ``ra`` (the order of the published
    analysis code), under which ``across`` is the number of distinct regions at
    placement less one and no longer depends on how the rows arrived; ``"given"`` keeps
    the rows in the order given. See ``proof("plcvol")``: ``0 <= v <= 2R - 1``, with equality
    possible; ``v = 0`` when every record stays in one region; the count is unchanged by
    an injective relabelling of the regions and can fall when two regions are merged.

    **Setting and notation.** Records :math:`r = 1, \dots, R` of one person-year,
    :math:`A_r` = ``ra`` and :math:`B_r` = ``rb`` compared as text; :math:`1(\cdot)`
    the indicator. Under ``ord = "region"`` the records are sorted by :math:`A_r` (radix
    order, bytewise, ties in the order given), so :math:`\mathrm{across} = |\{A_r\}| - 1`;
    under ``"given"`` they stay in input order.

    **Algorithm.** Rows missing ``id``, ``ra`` or ``rb`` are dropped. The work is one
    ordering of the rows, :math:`O(n \log n)` for :math:`n` rows, then one pass; nothing
    is estimated.

    **Assumptions.** The person-year key names one person; under ``"given"`` the input
    order is the order of placement.

    The count describes how records move a person between regions; a high value can
    come from transfers made for the person's safety, from bed capacity, or from how
    regions were coded, so it is a measure of the records, not of the person's conduct.

    Errors: ``id`` not one label per record, ``ra`` and ``rb`` of different lengths, no
    record with ``id``, ``ra`` and ``rb`` all present, an unknown ``ord``.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    .. rdoc end

    """
    return jcall("plcvol", ra=ra, rb=rb, id=id, ord=ord)


def alrtcx(flags: Any, id: Any, keep: Any = None) -> Any:  # noqa: A002
    r"""Alert configurations per person (or person-year).

    Arguments and result as R's ``alrtcx()``.


    .. rdoc begin

    Returns
    -------
    A data frame of class ``alrtcx``, one row per person-year in order of first
    appearance: ``id``, ``n`` (records), ``ac`` (distinct configurations among those
    counted), ``cx`` (1 when ``ac >= 2``), and ``anyal`` (1 when any record carries an
    alert).

    .. rdoc end

    Notes
    -----
    Each record's flags (0/1, TRUE/FALSE, or yes/no text) form a code of
    digits; ``ac`` is the number of distinct codes of a key among ``keep``
    (all codes when None), ``cx`` :math:`= 1[ac \ge 2]`, ``anyal`` whether a
    record of the key has any flag 1. Records with a missing flag or label
    are dropped.

    .. rdoc begin

    From the R help page:

    ``cx = 1`` holds exactly when two records are in different configurations: a record
    without alerts and one with a single alert give ``cx = 1``, while one record with all
    three alerts gives ``cx = 0``. The count measures change of alert state over the
    records, not alerts held at once (``proof("alrtcx")``). It does not depend on the
    order of the records or on an injective relabelling of the configurations, never
    falls when a record is added, and is at most the number of configurations allowed.
    ``keep`` restricts the count to the configurations given (the published analysis
    counts the six seen in the release and ignores any other). The work is
    ``O(n log n)``. Records with ``id`` or any flag missing, or with a flag in none of
    the accepted forms, are dropped; ``anyal`` looks at every configuration, counted or
    not: :math:`\mathrm{anyal} = 1(\max_r \sum_j f_{rj} > 0)`.

    **Setting and notation.** Records :math:`r = 1, \dots, R` of one person-year with flags
    :math:`f_{rj} \in \{0, 1\}`, :math:`j = 1, \dots, J` (the columns of ``flags``), and
    :math:`c_r` the code :math:`f_{r1} f_{r2} \cdots f_{rJ}` written as text. Accepted
    forms: 0 and 1 (exactly), ``TRUE`` and ``FALSE``, and text yes, y, true, 1, no, n,
    false, 0 (case and spaces ignored).

    **Algorithm.** The codes are pasted, those outside ``keep`` set aside, and the
    distinct codes counted per person-year (one factor split); nothing is estimated or
    iterated.

    **Assumptions.** The person-year key names one person; the flags record the alerts
    that held at each placement.

    Errors: ``flags`` not columns of one length, ``id`` not one label per record, no
    record with ``id`` and every flag present, ``keep`` not codes with one digit per
    flag.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    .. rdoc end

    """
    return jcall("alrtcx", flags=flags, id=id, keep=keep)


def otpyr(x: Any, cols: Any = None, years: Any = None, ord: Any = "region",
          keep: Any = None) -> Any:
    r"""The person-year table of an OTIS extract.

    Arguments and result as R's ``otpyr()``; ``x`` a dict of columns. With
    ``keep`` None the six codes of R's default are counted (R's ``keep =
    NULL``, every code, has no spelling here: pass the codes). Rows with a
    missing value in any of the ten columns, or outside ``years``, are
    dropped; then ``plcvol()`` and ``alrtcx()`` per person and year,
    ``np`` the sum of the placements, ``rc`` the regions met, sorted, joined
    by " + ".

    .. rdoc begin

    Parameters
    ----------
    x
        A data frame, or the key of a table of the open data service.
    cols
        The column names: a named character vector with any of ``year``, ``id``,
        ``ra``, ``rb``, ``gender``, ``age``, ``mh``, ``sr``, ``sw``, ``np`` (the
        placements of the row), overriding the defaults.
    years
        ``NULL`` for every fiscal year in ``x``, or the years to keep.
    ord
        The order of the records for ``plcvol()`` (default ``"region"``).
    keep
        The alert configurations counted by ``alrtcx()``: three-digit codes of the
        flags ``mh``, ``sr``, ``sw`` in that order, 1 for yes (default the six of the
        release, ``c("100", "010", "110", "011", "111", "000")``).

    Returns
    -------
    A data frame of class ``otpyr``, one row per person-year, in the order ``plcvol()``
    gives them: ``id`` (the identifier of the release), ``year`` (the fiscal year),
    ``n`` (rows of the release), ``np`` (placements, the sum of the column ``np``),
    ``within``, ``across`` and ``vm`` (the changes of region within a record, between
    records, and their sum, as ``plcvol()`` counts them), ``ac`` (distinct alert
    configurations among ``keep``), ``cx`` (1 when ``ac`` is 2 or more, else 0) and
    ``anyal`` (1 when any record carries an alert), as ``alrtcx()`` counts them,
    ``gender`` and ``age`` (those of the person-year's first row) and ``rc`` (the
    regional cluster). Attributes: ``years`` (the fiscal years kept), ``drop`` (the
    rows dropped) and ``ord``. Printing shows, per fiscal year, the person-years and
    the means of ``cx`` and ``vm``.

    The counts describe records, not people: a high volatility or complexity is a
    feature of how placements were recorded in a year, not a finding about the person
    behind an identifier. Without the internet, or when the publisher does not answer,
    a message saying why and an invisible ``NULL`` (no error).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    ``x`` is the table, or a key of the open data service read by ``odtab()``. Columns
    are found by ``cols``, whose defaults are the names the release has always used,
    matched without regard to case or underscores, so the publisher's
    ``end_fiscal_year`` finds ``EndFiscalYear``. The fiscal years are those in the
    data; ``years`` keeps some of them. Identifiers are reassigned every fiscal year in
    the release, so the person-year is the unit, never the person.

    Rows missing any column used are dropped and counted (attribute ``drop``); an alert
    flag that is neither yes nor no (nor 1 or 0) is a missing one. Alert complexity
    counts the six configurations the release shows (``keep``), as the published
    analysis does.

    **Setting and notation.** A release row :math:`r` carries a person-year
    :math:`(i, t)` (identifier and fiscal year), the regions :math:`A_r` at placement
    and :math:`B_r` of the most recent placement, the flags
    :math:`(f_{r1}, f_{r2}, f_{r3})` of ``mh``, ``sr``, ``sw`` and the placement count
    :math:`N_r` (``np``). For the rows :math:`R_{it}` of person-year :math:`(i, t)`,
    :math:`n = |R_{it}|`, :math:`\mathrm{np} = \sum_{r \in R_{it}} N_r`, ``within``,
    ``across``, ``vm`` are :math:`v` of ``plcvol()`` and ``ac``, ``cx``, ``anyal``
    those of ``alrtcx()`` on the same rows, and

    .. math::

       \mathrm{rc} = \mathrm{join}\big(\mathrm{sort}\{A_r, B_r : r \in R_{it}\}, \text{" + "}\big)

    (the distinct regions, sorted bytewise); ``gender`` and ``age`` are those of the
    first row of the person-year. The printed yearly means are
    :math:`\bar{\mathrm{cx}}_t` and :math:`\bar v_t` over the person-years of year
    :math:`t`; the pooled mean over years is :math:`\sum_t m_t \bar v_t / \sum_t m_t`,
    :math:`m_t` the person-years of year :math:`t`, that is the mean over all
    person-years: ``proof("otpyr")``.

    **Algorithm.** The columns are matched, the rows with any used column missing (or a
    flag in none of the accepted forms) dropped, so both counts see the same rows;
    ``plcvol()`` and ``alrtcx()`` run on the kept rows with the key (identifier, year),
    and their person-years must agree. One ordering of the rows, :math:`O(n \log n)`;
    nothing is estimated, so there is no variance.

    **Assumptions.** An identifier names one person within a fiscal year only (the
    release reassigns them); rows of the release are complete records of placements.
    The release has no dates, so ``across`` rests on the order ``ord`` imposes.

    The release is the Ontario Ministry of the Solicitor General's, in the Ontario Data
    Catalogue under the Open Government Licence - Ontario (see ``ckanres()``); the
    package holds none of it. With a key, ``x`` is loaded by ``odtab()`` (its requests,
    checks and errors); with a data frame nothing is fetched.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    .. rdoc end

    """
    return jcall("otpyr", x=x, cols=cols, years=years, ord=ord, keep=keep)


def cxyoy(x: Any, level: Any = 0.95, **kw: Any) -> Any:
    r"""Volatility counts and rates per fiscal year.

    Arguments and result as R's ``cxyoy()``; ``kw`` go to ``otpyr()`` when
    ``x`` is not a person-year table.


    .. rdoc begin

    Parameters
    ----------
    x
        A person-year table from ``otpyr()``, or what ``otpyr()`` takes (a data frame
        of the release or a table key).
    level
        The confidence level of the gamma intervals of both rates: one number strictly
        between 0 and 1. Default ``0.95``.

    Returns
    -------
    A data frame of class ``cxyoy``, one row per fiscal year: ``year``, ``vm``, ``np``,
    ``py``, ``rnp``, ``rnplo``, ``rnphi`` (per 1,000 placements), ``rpy``, ``rpylo``,
    ``rpyhi`` (per 1,000 person-years), ``share``, ``dvm``, ``drnp``, ``drpy`` (percent
    changes from the previous year).

    .. rdoc end

    Notes
    -----
    Per year :math:`t`: :math:`V_t = \sum vm`, :math:`P_t = \sum np`,
    :math:`N_t` person-years; rates :math:`1000 V_t / P_t` and :math:`1000
    V_t / N_t`, their limits from the exact Poisson interval
    :math:`[G^{-1}(\alpha/2; V_t), G^{-1}(1-\alpha/2; V_t + 1)]`
    (:math:`G` the gamma distribution function of scale 1, lower limit 0 at
    :math:`V_t = 0`, :math:`\alpha = 1 -` ``level``) over the same
    denominators; ``share`` :math:`V_t / \sum V`; ``dvm``, ``drnp``,
    ``drpy`` the percent changes from the year before.

    .. rdoc begin

    From the R help page:

    The two rates can disagree in direction: placements per person-year move too, and
    the placement denominator absorbs their growth.

    **Setting and notation**

    Fiscal years :math:`t`, changes :math:`n_t`, placements and person-years
    :math:`E_t`, :math:`\alpha` as above; the share of a year is :math:`n_t / \sum_s n_s`.

    **Algorithm**

    Sums by year, the rates, the gamma quantiles (``qgamma()``) for the limits, and the
    percent changes from the year before in the table's order. Closed forms.

    **Assumptions**

    The interval treats the year's changes as a Poisson count with the denominator
    fixed; changes cluster in people (one person moved many times), which makes the
    counts overdispersed and the intervals too narrow.

    ``proof("cxyoy")`` names the machine-checked theorems behind this measure.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    Garwood, F. (1936). Fiducial limits for the Poisson distribution. *Biometrika*,
    28(3-4), 437-442. `https://doi.org/10.1093/biomet/28.3-4.437
    <https://doi.org/10.1093/biomet/28.3-4.437>`__

    .. rdoc end

    """
    return jcall("cxyoy", x=x, level=level, **kw)


def bnet(cpt: Any, ev: Any = None) -> Any:
    r"""Posterior marginals of a discrete Bayesian network.

    Arguments and result as R's ``bnet()``. A table with parents is
    ``{"dim": {node: states, parent: states, ...}, "p": [...]}``, the
    probabilities in R's order (the first dimension fastest); a table
    without parents may be ``{state: probability}``.


    .. rdoc begin

    Parameters
    ----------
    cpt
        A named list, one element per node, named by the node. A node without parents:
        a numeric vector of its state probabilities named by its states. A node with
        parents: a numeric array (or matrix) whose first dimension is the node's states
        and whose further dimensions are its parents', with named ``dimnames``: the
        names of the dimensions are the node then its parents, the names within each
        dimension the states. A parent's states must be those of its own table (any
        order).
    ev
        ``NULL`` (no evidence), or evidence: a named list or named character vector
        from node to observed state.

    Returns
    -------
    A list of class ``bnet`` (plot method: the marginals as bars, ``plot.bnet()``):
    margA named list, one named numeric vector per node: its distribution given the
    evidence (the prior marginal without evidence). pev\ :math:`P(E)`, the probability
    of the evidence (1 without evidence).

    .. rdoc end

    Notes
    -----
    The joint :math:`P(x) = \prod_v P(x_v \mid x_{\mathrm{pa}(v)})` is
    enumerated over every cell (at most :math:`10^6`); with evidence
    :math:`e`, ``pev`` :math:`= P(e) = \sum_{x \sim e} P(x)` and ``marg``
    :math:`P(x_v = s \mid e) = \sum_{x \sim e,\, x_v = s} P(x) / P(e)`.
    Each table must sum to 1 over its node's states (to 1e-9); a directed
    cycle is refused.

    .. rdoc begin

    From the R help page:

    Errors: tables that are not probabilities or do not sum to 1 over the node's states
    (to within 1e-9) for each parent configuration; a parent that is not a node; parent
    states that differ from the parent's own; a directed cycle; evidence naming an
    unknown node or state; evidence of probability 0; a joint table above 1e6 cells.

    **Setting and notation**

    Discrete variables :math:`X_1, \dots, X_V` (the nodes) on a directed acyclic graph;
    :math:`\mathrm{pa}(v)` are the parents of :math:`v`. Each node carries a
    conditional probability table :math:`P(X_v = x \mid X_{\mathrm{pa}(v)} = z)`, a table of
    prior probabilities for a node without parents. The joint distribution is the
    product (the factorisation that defines the network)

    .. math::

       P(x_1, \dots, x_V) = \prod_{v=1}^{V} P(x_v \mid x_{\mathrm{pa}(v)}).

    Evidence :math:`E` fixes some nodes at observed states ("hard" evidence).

    **Computation**

    .. math::

       P(E) = \sum_{x \in E} P(x), \quad P(X_v = s \mid E) = \frac{\sum_{x \in E, x_v = s} P(x)}{P(E)},

    summing over every configuration of the joint table: exact, with cost proportional
    to the product of the numbers of states, so networks whose joint table exceeds
    :math:`10^6` cells are refused (junction-tree propagation, which handles large
    sparse networks, is not implemented). A likelihood ratio for evidence :math:`E`
    between two states :math:`a, b` of a node :math:`h` is
    :math:`P(E \mid h = a) / P(E \mid h = b)`: run ``bnet()`` with :math:`h` fixed at each state
    and divide the two ``pev``, or, as Dawid and Mortera do, put a uniform prior on
    :math:`h` and take the posterior odds.

    **Algorithm**

    The tables are checked (probabilities from 0 summing to 1 within :math:`10^{-9}`
    over the node's states for each parent configuration; parents' states matched by
    name; no directed cycle). Every configuration of the :math:`\prod_v K_v` cells
    (:math:`K_v` the states of node :math:`v`) is listed, its probability formed as the
    product of one entry of each table, the configurations inconsistent with the
    evidence set aside, and the sums above taken. Cost :math:`O(V \prod_v K_v)` in time
    and memory; no approximation.

    **Assumptions**

    The graph and its tables are the model: each node independent of its
    non-descendants given its parents. The answers are exact for that model; whether
    the tables (the witness's accuracy, the frequency of a trait) are right for the
    case is outside the computation. Evidence of probability 0 under the model is
    refused rather than conditioned on.

    **Worked example**

    Hit-and-run cab (Tables 8.1-8.6): prior P(cab blue) 0.38, witness right 80 percent
    for white and 70 percent for blue cabs: P(witness says blue) = 0.39 and P(blue \|
    says blue) = 0.6821; with the paint flake (right 90 percent) also blue, 0.9508;
    with the fleet node, P(WHITE fleet \| both) = 0.645; with a uniform prior on the
    cab colour, P(says blue) = 0.45 and P(blue \| says blue) = 0.78 (the likelihood
    ratio 0.7 / 0.2 = 3.5).

    **What is not done**

    Soft (likelihood) evidence, continuous nodes, object-oriented networks, learning
    tables from data, and decision or utility nodes are not provided.

    **References**

    Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic science. In
    Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
    Statistics*, 165-197. Chapman and Hall/CRC, Boca Raton. Section 8.3.
    `https://doi.org/10.1201/9780367527709-8
    <https://doi.org/10.1201/9780367527709-8>`__

    Lauritzen, S. L. and Spiegelhalter, D. J. (1988). Local computations with
    probabilities on graphical structures and their application to expert systems.
    *Journal of the Royal Statistical Society, Series B*, 50(2), 157-194.
    `https://doi.org/10.1111/j.2517-6161.1988.tb01721.x
    <https://doi.org/10.1111/j.2517-6161.1988.tb01721.x>`__

    .. rdoc end

    """
    return jcall("bnet", cpt=cpt, ev=ev)


def nibjn(tabs: Any, unit: Any = "offense") -> Any:
    r"""NIBRS tables joined at the incident, offense or victim.

    Arguments and result as R's ``nibjn()``: ``tabs`` a dict of tables
    (each a dict of columns), named as the NIBRS files are. Keys are
    matched as R's ``match()`` matches them; counts ``noff``, ``nvic``,
    ``nofr``, ``narr``, ``nprop`` are the rows of each segment per incident
    (or offense).

    .. rdoc begin

    Parameters
    ----------
    tabs
        The tables of one download: a named list of data frames. Nothing is fetched:
        the files are read by the caller (``fbiblk()`` gives their address).
    unit
        ``"offense"`` (the default), ``"incident"`` or ``"victim"``.

    Returns
    -------
    A data frame at the unit, one row per row of the unit's table (``incident``,
    ``offense``, or ``victim_offense`` for ``"victim"``) in that table's order: its own
    columns with their types as given, then the offense's name columns (character), the
    counts (``noff``, ``nvic``, ``nofr``, ``narr``, ``nprop``: integer numbers of rows
    of that segment with the same key) and the columns of the joined tables. The
    attribute ``unmatched`` is a named integer vector, in the order ``incident``,
    ``offense``, ``victim``, ``label``, ``segment``. For ``"offense"`` and ``"victim"``
    the attribute ``nolab`` (integer, equal to ``unmatched["label"]``) is also left on
    the result.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    ``tabs`` is a named list of data frames, read from the CSV files of one download;
    the names are the file names without ``.csv``, in any case, with or without the
    ``NIBRS_`` prefix: ``incident``, ``offense``, ``victim``, ``offender``,
    ``arrestee``, ``property``, ``offense_type`` and ``victim_offense`` are used
    (others are ignored). Column names are read in lower case. The keys are those of
    the FBI's database: ``incident_id`` links every segment to its incident,
    ``offense_id`` and ``victim_id`` link ``victim_offense`` to the offense and the
    victim, and ``offense_code`` links an offense to its name in ``offense_type``; in
    the files before the code was carried on the offense (2010, for one) the offense
    has ``offense_type_id``, which ``offense_type`` turns into the code.

    The units. ``"incident"``: a row per incident, with the numbers of its offenses,
    victims, offenders, arrestees and property records (``noff``, ``nvic``, ``nofr``,
    ``narr``, ``nprop``), each only when ``tabs`` holds that segment. ``"offense"``: a
    row per offense, with its incident's columns, its name, ``crime_against`` and
    ``offense_category_name``, the number of its victims (``nvic``, by
    ``victim_offense`` when given, else by ``victim``) and the incident's numbers of
    offenders and arrestees (``nofr``, ``narr``), each again only when ``tabs`` holds
    the table it is counted from. ``"victim"``: a row per victim-offense pair, with the
    victim's, the offense's and the incident's columns and the offense's name. A column
    whose name the table already has (``data_year``) is kept from the unit's own table;
    a pair whose victim is missing takes its ``incident_id`` from its offense, and so
    the incident's columns.

    The attribute ``unmatched`` counts the rows left without a partner: ``incident``
    (rows of the unit whose incident is not in ``incident``), ``offense`` and
    ``victim`` (victim-offense pairs whose offense or victim is missing), ``label``
    (offenses whose code ``offense_type`` does not name) and ``segment`` (rows of
    ``victim``, ``offender``, ``arrestee`` and ``property`` whose incident is not in
    ``incident``). A count above 0 is a download cut short, a mix of years, or a table
    from another state.

    Errors: ``tabs`` not a named list of data frames; a table the unit needs missing
    (``incident`` for every unit, ``offense`` for ``"offense"``, ``offense``,
    ``victim`` and ``victim_offense`` for ``"victim"``); a key column missing; a key
    that repeats in the table it identifies; ``unit`` not one of the three.

    Offense is the FBI's spelling, in its codes, its names and the tables of its files,
    and so in the units and columns here; the package writes offence elsewhere.

    **References**

    Federal Bureau of Investigation (2025). *2025.0 National Incident-Based Reporting
    System User Manual* (document date 06/23/2025). Criminal Justice Information
    Services Division, Uniform Crime Reporting Program.

    Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting (UCR) Program
    Data: An Opinionated Guide to FBI Data*. `https://ucrbook.com/
    <https://ucrbook.com/>`__

    Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level UCR data.
    *Journal of Quantitative Criminology*, 18(3), 297-318.
    `https://doi.org/10.1023/A:1016060020848
    <https://doi.org/10.1023/A:1016060020848>`__

    .. rdoc end

    """
    return jcall("nibjn", tabs=tabs, unit=unit)


def ncvjn(inc: Any, per: Any = None, hh: Any = None, unit: Any = "incident",
          cap: Any = 10) -> Any:
    r"""NCVS incident, person and household files joined.

    Arguments and result as R's ``ncvjn()``.


    .. rdoc begin

    Parameters
    ----------
    inc
        The incident file: a data frame with ``IDHH``, ``IDPER``, ``YEARQ``,
        ``WGTVICCY`` and ``V4016`` to ``V4019``.
    per
        ``NULL`` or the person file: ``IDHH``, ``IDPER``, ``YEARQ``, ``WGTPERCY``.
    hh
        ``NULL`` or the household file: ``IDHH``, ``YEARQ``, ``WGTHHCY``.
    unit
        ``"incident"`` (the default), ``"person"`` or ``"household"``.
    cap
        The most victimisations a series counts for: a whole number from 6, 10 by
        default (BJS since 2012).

    Returns
    -------
    A data frame at the unit, with the weights named above, and the attribute
    ``"unmatched"``: a named count, for ``unit = "incident"`` the incidents without a
    person record (``per``) and without a household record (``hh``); for the other
    units the incidents without a record of the unit (``inc``) and, for ``"person"``,
    the person records without a household record (``hh``).

    .. rdoc end

    Notes
    -----
    Per incident: ``nser`` :math:`= 1` when it is not a series (V4017 in 1,
    8, V4018 in 2, 8 or V4019 in 1, 8), otherwise the number of incidents
    V4016 capped at ``cap`` (6 when unknown: 997, 998, missing); ``wser``
    :math:`=` ``wvic`` :math:`\times` ``nser``. Unit person or household:
    ``nvic`` :math:`= \sum` ``nser`` and ``vwt`` :math:`= \sum` ``wser`` over
    the incidents of the row (by ID and YEARQ); ``year`` :math:`= \lfloor`
    YEARQ :math:`\rfloor`.

    .. rdoc begin

    From the R help page:

    ``unit = "incident"``: a row per record of ``inc``, with the columns of the person
    record (``IDPER``, ``YEARQ``) and of the household record (``IDHH``, ``YEARQ``)
    that ``inc`` does not already have. ``unit = "person"``: a row per record of ``per``,
    with its household's columns and ``nvic`` and ``vwt``, the series-adjusted count of
    the person's victimisations in that interview and the sum of their series-adjusted
    weights (0 without any). ``unit = "household"``: a row per record of ``hh``, with
    ``nvic`` and ``vwt`` over every victimisation reported in the household in that
    interview, personal ones included.

    The weights (collection-year weights, the ones BJS uses for annual estimates):
    ``whh``, the household weight ``WGTHHCY``; ``wper``, the person weight
    ``WGTPERCY``; ``wvic``, the victimisation weight ``WGTVICCY``; ``nser``, the series
    count; and ``wser = wvic * nser``, the series-adjusted victimisation weight. A series
    is six or more similar victimisations the respondent cannot tell apart, recorded
    once; BJS counts it as the number reported (``V4016``), at most ``cap`` (10), and
    as 6 when the number is not known (``V4016`` 997 or 998). A record is not a series
    when ``V4017`` is 1 or 8, ``V4018`` 2 or 8, or ``V4019`` 1 or 8 (Shook-Sa, Couzens
    and Berzofsky 2015, appendix A; Lauritsen et al. 2012). In symbols, the series
    count and the series-adjusted weight of victimisation :math:`l` are

    .. math::

       s_l = \begin{cases} 1 & \textrm{not a series,} \\ \min(V4016_l, \mathrm{cap}) & \textrm{a series, } V4016_l \textrm{ known,} \\ 6 & \textrm{a series, } V4016_l \textrm{ 997, 998 or missing,} \end{cases} \qquad w^{ser}_l = \mathrm{WGTVICCY}_l \, s_l.

    With the concatenated file of ICPSR 38604, ``wser`` equals its ``SERIES_WEIGHT``;
    its ``SERIES_IWEIGHT``, when present, is kept as ``winc``. For ``unit = "person"``
    and ``"household"``, ``year`` is the collection year, the year of ``YEARQ``; the
    incident unit has no ``year`` column.

    Coded variables may be numbers or the labelled text of the ICPSR exports
    (``"(1) 1-5 incidents (not a \"series\")"``): the number in brackets is the code.

    Notation, algorithm and assumptions: records :math:`l` of ``inc`` matched to
    interviews by (``IDHH``, ``IDPER``, ``YEARQ``) or (``IDHH``, ``YEARQ``); one keyed
    merge, nothing estimated. It assumes the keys identify interviews as the codebook
    says and that the series rule above is BJS's for the years joined.

    Errors: a table that is not a data frame; a key or weight column missing; ``per``
    missing for ``unit = "person"``, ``hh`` for ``unit = "household"``; ``cap`` not a whole
    number from 6.

    **References**

    Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to National
    Crime Victimization Survey (NCVS) Direct Variance Estimation*. NCJ 249474. Bureau
    of Justice Statistics, Washington, DC.

    Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman, J. L. (2012).
    *Methods for Counting High-Frequency Repeat Victimizations in the National Crime
    Victimization Survey*. NCJ 237308. Bureau of Justice Statistics, Washington, DC.

    United States, Bureau of Justice Statistics (2023). *National Crime Victimization
    Survey, Concatenated File, [United States], 1992-2022*. ICPSR 38604, version 1.
    Inter-university Consortium for Political and Social Research.
    `https://doi.org/10.3886/ICPSR38604.v1 <https://doi.org/10.3886/ICPSR38604.v1>`__

    .. rdoc end

    """
    return jcall("ncvjn", inc=inc, per=per, hh=hh, unit=unit, cap=cap)


def cntmix(y: Any, x: Any, grp: Any, fam: Any = "nb", w: Any = None, level: Any = 0.95,
           expo: Any = None) -> Any:
    r"""Counts with a random intercept per cluster (Laplace approximation).

    Arguments and result as R's ``cntmix()``.


    .. rdoc begin

    Parameters
    ----------
    y
        The counts: whole numbers from 0.
    x
        The covariates: a data frame (factors and text enter as indicators of each
        level but the first) or a numeric matrix, one row per count; an intercept is
        added.
    grp
        The cluster of each count: labels, at least two clusters, one of them with two
        rows or more.
    fam
        ``"nb"`` (the default) or ``"poisson"``.
    w
        ``NULL`` (weight 1) or a weight from 0 for each count.
    level
        The level of the intervals of the coefficients and of the variance parameters:
        one number strictly between 0 and 1. Default ``0.95``.
    expo
        ``NULL`` (every exposure 1, no offset) or the exposure of each count
        (population, person-days): positive finite numbers, one per count; its
        logarithm is the offset.

    Returns
    -------
    An object of class ``cntmix``, a list: ``coef``, a data frame (``term``, ``est``,
    ``se``, ``z``, ``p``, ``irr``, ``lo``, ``hi``; ``NA`` for a term that cannot be
    estimated); ``sigma``, the standard deviation of the intercepts; ``theta`` (``NA``
    for Poisson); ``loglik``, ``aic``; ``fam``, the family reported; ``n``, ``ngrp``;
    ``conv``, the optimiser's code (0 when it converged); ``level``; ``notes``, why a
    term or a variance parameter has no estimate, standard error or limit (empty when
    every one has); ``vc``, a data frame of the variance parameters (``par``:
    ``"sigma"``, and ``"theta"`` for the negative binomial; ``est``, ``se``, ``lo``,
    ``hi``, ``kind``); ``lr0``, the tests of their boundaries (``par``, ``stat``,
    ``p``).

    .. rdoc end

    Notes
    -----
    :math:`y_{ij} \mid u_j \sim` Poisson or NB2 with mean :math:`\mu_{ij} =
    E_{ij} \exp(x_{ij}^\top\beta + u_j)` (NB2 variance :math:`\mu +
    \mu^2/\theta`), :math:`u_j \sim N(0, \sigma^2)`. The marginal
    log-likelihood is approximated by Laplace's method at the mode
    :math:`\hat u_j` of :math:`\sum_i w_{ij}\ell_{ij} - u_j^2/(2\sigma^2)`
    (Newton steps clipped to 1, gradient below 1e-10):
    :math:`\ell_L = \sum w\ell - \sum_j [\hat u_j^2/(2\sigma^2) + \tfrac12
    \log\sigma^2 + \tfrac12\log(-h_j)]`, :math:`h_j` the second derivative.
    It is maximised in :math:`(\beta, \log\sigma, \log\theta)` by BFGS
    (R's optim, reltol 1e-12, from the Poisson GLM); standard errors from
    the inverse of the numerical Hessian; Wald intervals on the log scale,
    exponentiated (``irr``, ``lo``, ``hi``). Results agree with R to the
    stopping rule of the optimiser.

    .. rdoc begin

    From the R help page:

    With ``expo``, the exposure :math:`t_{ij}` of each count (a population,
    person-days) enters as an offset whose coefficient is fixed at 1,

    .. math::

       \log E[y_{ij} | u_j] = \log t_{ij} + x_{ij}'\beta + u_j,

    so that :math:`\exp(\beta_k)` is a ratio of rates per unit of exposure, conditional
    on the cluster. Use it when the counts come from groups of different sizes: force
    used on a group per area and year against the group's population there, as in
    Laniyonu and Goff (2021). Putting :math:`\log t` among the covariates instead
    estimates its slope rather than fixing it. Without ``expo`` every exposure is 1 and
    the fit is the one above.

    The algorithm: for given ``beta``, ``log sigma`` (and ``log theta``), each cluster's
    mode of the random intercept is found by Newton's method on its one-dimensional
    log-density, all clusters at once (``O(n)`` per step, quadratic convergence); the
    Laplace approximation of the marginal log-likelihood is then a sum over clusters,

    .. math::

       \ell(\beta, \sigma, \theta) \approx \sum_j \Big[\sum_{i \in j} w_{ij} \log f(y_{ij} \mid x_{ij}'\beta + \hat u_j) - \frac{\hat u_j^2}{2 \sigma^2} - \frac{1}{2} \log \sigma^2 - \frac{1}{2} \log(-h_j)\Big],

    with :math:`\hat u_j` the mode, :math:`h_j` the second derivative of the cluster's
    log-density in :math:`u_j` there (the :math:`2\pi` of the normal density and of the
    Laplace approximation cancel), and :math:`f` the Poisson or negative binomial
    probability. ``irr`` is :math:`\exp(\hat\beta)` with the interval
    :math:`\exp(\hat\beta \pm z \, se)`: the ratio of expected counts per unit of the
    covariate within a cluster (at :math:`u_j` fixed). ``sigma`` measures how much
    clusters differ: :math:`\exp(\sigma)` is the factor by which a cluster one standard
    deviation above the average cluster multiplies the rate. The outer parameters are
    maximised by BFGS from the Poisson fit without random effects, and their standard
    errors are from the inverse of the numerically differentiated Hessian at the
    maximum.

    When the negative binomial's ``theta`` runs off to the Poisson limit (above
    ``1e6``), its likelihood is flat in that direction and the Hessian is singular; the
    Poisson model is then reported, as it is the limit, with ``theta`` noted (``fam``
    says which). Fewer than two clusters, or clusters of one row each, are refused: the
    variance of the intercepts is then not identified.

    A coefficient that cannot be estimated is ``NA`` with its standard error, test and
    interval, and ``notes`` says why, never a standard error of 0: a column aliased
    with the others (a constant, or a combination of other columns, found by the QR
    decomposition of the design before the fit, which drops it as ``stats::lm()``
    does); a 0/1 column all of whose counts on one side are 0 (separation: its rate
    ratio is 0 or infinite, and so is the intercept's when the zeros are where the
    column is 0); and an estimate whose variance from the Hessian is not a positive
    number.

    ``proof("cntmix")`` checks that ``exp(beta)`` is a ratio of rates with the other
    terms and the cluster held fixed, and that the negative binomial variance exceeds
    the Poisson one.

    **Setting and notation**

    Clusters :math:`j = 1, \dots, J` (``grp``), rows :math:`i` within them; count
    :math:`y_{ij}`, covariates :math:`x_{ij}` (with an intercept), weight
    :math:`w_{ij}`, exposure :math:`t_{ij}`; random intercepts :math:`u_j` with
    standard deviation :math:`\sigma`; :math:`\theta` the negative binomial size (NB2:
    variance :math:`\mu + \mu^2 / \theta`, :math:`\alpha = 1 / \theta` in the other
    parameterisation). The optimisation is over :math:`(\beta, \log\sigma, \log\theta)`;
    :math:`\hat\ell` is the maximum of the log-likelihood and
    :math:`\chi^2_{1,\mathrm{level}}` the ``level`` quantile of the chi-square law of 1
    degree of freedom. :math:`z` is :math:`z_{(1 + \mathrm{level})/2}`.

    **Assumptions**

    The random intercepts are normal, independent of the covariates and of each other;
    given them the counts are independent Poisson or NB2. The coefficients are
    conditional (cluster-specific) effects, not population-averaged ones. The Laplace
    approximation is accurate when clusters carry enough counts; with small counts per
    cluster it can bias :math:`\sigma` downwards. A :math:`\sigma` near 0, or a
    :math:`\theta` so large that the counts are nearly Poisson, lies near the boundary
    of its range, where a Wald interval is poor: the profile likelihood interval is
    given there (see Variance parameters).

    **Variance parameters**

    For :math:`\psi = \log\sigma` and :math:`\psi = \log\theta`,
    :math:`\widehat{\mathrm{se}}(\hat\psi)` is the square root of its diagonal element
    of the inverse Hessian of :math:`-\ell` at the maximum, and by the delta method

    .. math::

       \widehat{\mathrm{se}}(e^{\hat\psi}) = e^{\hat\psi}\, \widehat{\mathrm{se}}(\hat\psi).

    The interval is Wald on the log scale,
    :math:`\exp(\hat\psi \pm z\, \widehat{\mathrm{se}}(\hat\psi))`, which stays positive,
    unless the parameter's boundary lies inside the likelihood-ratio region or the
    Hessian gives :math:`\hat\psi` no positive variance. The boundaries are
    :math:`\sigma = 0` (the model without random intercepts, log-likelihood
    :math:`\ell_0`) and, for the negative binomial, :math:`\theta = \infty` (the Poisson
    model with random intercepts); each is tested by

    .. math::

       \mathrm{LR} = 2(\hat\ell - \ell_0),\quad p = \tfrac{1}{2} P(\chi^2_1 \ge \mathrm{LR})\ (p = 1 \text{ at } \mathrm{LR} = 0),

    the reference law of a single variance parameter on the boundary of its range, the
    others being interior, being the 50:50 mixture of a point mass at 0 and the
    chi-square law of 1 degree of freedom (Self and Liang 1987, Case 5, p. 608; for the
    negative binomial written with :math:`a = 1/\theta`, the test of :math:`a = 0`, the
    Poisson model, has the same law: Lawless 1987, Section 5, p. 218, who notes that it
    overstates significance unless :math:`n` or the means are large), whose ``level``
    quantile is :math:`c = \chi^2_{1,\,2\,\mathrm{level} - 1}`. When
    :math:`\mathrm{LR} \le c` (the test does not reject at :math:`1 - \mathrm{level}`), or
    the variance is not positive, the interval is the profile likelihood one, with
    :math:`\ell_p(\psi)` the maximum of :math:`\ell` over the other parameters at
    :math:`\psi`: its end away from the boundary solves
    :math:`2(\hat\ell - \ell_p(\psi)) = \chi^2_{1,\mathrm{level}}`; its end on the
    boundary's side is the boundary (:math:`\sigma = 0`, :math:`\theta = \infty`) when
    :math:`\mathrm{LR} \le c`, and otherwise solves :math:`2(\hat\ell - \ell_p(\psi)) = c`,
    so that the boundary is in the interval exactly when its test does not reject. Both
    are brought back by :math:`\exp`. Each boundary is tested with the other parameter
    free. When neither test rejects, both parameters may lie on their boundaries at
    once, where the reference law is another mixture (Self and Liang 1987, Cases 7-8,
    p. 608); it is not computed here: the 50:50 mixture is still used for each test,
    and ``notes`` says so. Algorithm: :math:`\ell_0` and each :math:`\ell_p(\psi)` by
    BFGS from the estimates (as the fit); a limit is bracketed by steps of 1 in
    :math:`\psi` from :math:`\hat\psi` (at most 50; the boundary when none leaves the
    region, with a note) and found by Brent's root finder (``stats::uniroot()``,
    tolerance :math:`10^{-8}`). ``vc$kind`` says which interval each row has:
    ``"wald-log"`` or ``"profile"``.

    **References**

    Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in generalized
    linear mixed models. *Journal of the American Statistical Association*, 88(421),
    9-25. `https://doi.org/10.1080/01621459.1993.10594284
    <https://doi.org/10.1080/01621459.1993.10594284>`__

    Brooks, M. E., Kristensen, K., van Benthem, K. J., Magnusson, A., Berg, C. W.,
    Nielsen, A., Skaug, H. J., Maechler, M. and Bolker, B. M. (2017). glmmTMB balances
    speed and flexibility among packages for zero-inflated generalized linear mixed
    modeling. *The R Journal*, 9(2), 378-400. `https://doi.org/10.32614/RJ-2017-066
    <https://doi.org/10.32614/RJ-2017-066>`__

    Laniyonu, A. and Goff, P. A. (2021). Measuring disparities in police use of force
    and injury among persons with serious mental illness. *BMC Psychiatry*, 21, 500.
    `https://doi.org/10.1186/s12888-021-03510-w
    <https://doi.org/10.1186/s12888-021-03510-w>`__

    Lawless, J. F. (1987). Negative binomial and mixed Poisson regression. *The
    Canadian Journal of Statistics*, 15(3), 209-225. `https://doi.org/10.2307/3314912
    <https://doi.org/10.2307/3314912>`__

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood
    estimators and likelihood ratio tests under nonstandard conditions. *Journal of the
    American Statistical Association*, 82(398), 605-610.
    `https://doi.org/10.1080/01621459.1987.10478472
    <https://doi.org/10.1080/01621459.1987.10478472>`__

    .. rdoc end

    """
    return jcall("cntmix", y=y, x=x, grp=grp, fam=fam, w=w, level=level, expo=expo)


def cxvol(x: Any, by: Any = "pool", yterm: Any = True, fam: Any = "nb", **kw: Any) -> Any:
    r"""Alert complexity and placement volatility: matched count model.

    Arguments and result as R's ``cxvol()``: per sample, propensity-score
    matching of person-years with ``cx = 1`` (R's ``cbatt(est="psm",
    tgt="att")``), ``cntmix()`` of ``vm`` on ``cx`` and the covariates in
    the matched rows, and the bounds of ``mtrbnd()`` without and with the
    monotone assumptions.

    .. rdoc begin

    Parameters
    ----------
    x
        A person-year table from ``otpyr()``, or what ``otpyr()`` takes (a data frame
        of the release or a table key).
    by
        ``"pool"`` (the default) for the years together, ``"year"`` for each year.
    yterm
        ``TRUE`` to adjust for the fiscal year in the pooled propensity and count
        models. Default ``TRUE``.
    fam
        The family of ``cntmix()``: ``"nb"`` (the default) or ``"poisson"``.

    Returns
    -------
    An object of class ``cxvol``, a list: ``res``, one row per sample (``sample``,
    ``n``, ``n1``, ``share``, ``vm``, ``vm1``, ``vm0``, ``crude``, ``nm``, ``vm1m``,
    ``vm0m``, ``irr``, ``lo``, ``hi``, ``est``, ``se``, ``p``, ``ncl``, ``fam``,
    ``mlo``, ``mhi``, ``bhi``: the Manski bounds and the upper bound under both
    monotonicity assumptions, whose lower bound is 0; ``ymax``, the largest count on
    the matched frame, the range used by the bounds; ``note``, why the rate ratio has
    no estimate when it has none, such as a group whose counts on the matched frame are
    all 0, else ``""``); ``fits``, the ``cntmix()`` fits; ``by``; ``yterm``.

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    It asks whether person-years with complex alert profiles see more regional
    placement changes than comparable person-years without. In symbols, with
    :math:`\bar v_1` and :math:`\bar v_0` the mean changes (``vm``) of person-years with
    and without complex alerts, ``crude`` is :math:`\bar v_1 / \bar v_0` on the whole
    sample. On the matched frame (``nm`` rows), the count model is

    .. math::

       \log E(v_{ij} \mid u_j) = \alpha + \beta \, cx_{ij} + w_{ij}'\gamma + u_j,

    :math:`w` the indicators of age group, gender and (with ``yterm``) fiscal year, and
    :math:`u_j` the normal random intercept of regional cluster :math:`j` (Poisson or
    negative binomial, ``cntmix()``); ``irr`` is :math:`\exp(\hat\beta)`, with ``lo``
    and ``hi`` its interval from ``cntmix()``. With :math:`m_1` and :math:`m_0` the
    matched means (``vm1m``, ``vm0m``), :math:`q_1` and :math:`q_0 = 1 - q_1` the matched
    shares of the two groups (one half each after one-to-one matching) and :math:`K`
    the largest matched count (``ymax``), the no-assumption bounds on the average
    effect are

    .. math::

       [\, q_1 m_1 - q_0 m_0 - q_1 K, \ q_1 m_1 + q_0 K - q_0 m_0 \,]

    (``mlo``, ``mhi``; Manski 1990), and under monotone treatment response and monotone
    treatment selection together the bounds are :math:`[0, m_1 - m_0]` (``bhi`` the upper
    end; Manski and Pepper 2000). A ``bhi`` below 0 means the data contradict the two
    assumptions together.

    Read ``irr`` as the ratio of expected changes, complex against not, among matched
    person-years of the same age group, gender and year: above 1, more changes with
    complex alerts. It is an association adjusted for those covariates, not the effect
    of alerts on any one person; alerts and placements share causes (behaviour, needs,
    institution) that the records do not hold, which is why the bounds are reported
    beside it.

    A single fiscal year cannot identify a year term: ``by = "pool"`` with one year and
    ``yterm = TRUE`` is refused; ``by = "year"`` drops the term in each year and says so. A
    sample with no complex person-year, or none without, is refused, naming it. A
    covariate with one value in a sample (one gender in a year, say) is left out of
    that sample's models; a sample with one value of every covariate is refused.

    **Setting and notation**

    Person-years :math:`i` in regional clusters :math:`j`, with
    :math:`cx_{ij} \in \{0, 1\}` (the treatment :math:`D`), the count of regional changes
    :math:`v_{ij}` (``vm``), and covariates :math:`w_{ij}`; the matched frame of ``nm``
    rows; the symbols above. The target of the count model is :math:`\beta`, the log
    rate ratio of complex alerts given the covariates and the cluster.

    **Algorithm**

    For the pooled sample or each year: (1) the group means and the crude ratio; (2)
    the propensity of ``cx`` on the covariates by the logistic regression of
    ``cbatt()`` and greedy one-to-one matching without replacement (no caliper),
    treated units in decreasing propensity; (3) ``cntmix()`` on the matched frame
    (Laplace approximation, BFGS); (4) the bounds of ``mtrbnd()`` from the matched
    means, shares and largest count. Each step's own convergence rules apply.

    ``proof("cxvol")`` names the machine-checked theorems behind this measure.

    **References**

    Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with Provenance.
    R package version 1.1.1. `https://doi.org/10.32614/CRAN.package.rmoriebricklayer
    <https://doi.org/10.32614/CRAN.package.rmoriebricklayer>`__

    Ruhela, V. S. (2026). Alert complexity and placement volatility in Ontario
    restrictive confinement data. Major research paper, Centre for Criminology and
    Sociolegal Studies, University of Toronto.

    Manski, C. F. (1990). Nonparametric bounds on treatment effects. *American Economic
    Review*, 80(2), 319-323.

    Manski, C. F. and Pepper, J. V. (2000). Monotone instrumental variables: with an
    application to the returns to schooling. *Econometrica*, 68(4), 997-1010.
    `https://doi.org/10.1111/1468-0262.00144
    <https://doi.org/10.1111/1468-0262.00144>`__

    .. rdoc end

    """
    return jcall("cxvol", x=x, by=by, yterm=yterm, fam=fam, **kw)


def cxdml(x: Any, by: Any = "pool", yterm: Any = True, lrn: Any = "forest", ntree: Any = 500,
          nfold: Any = 3, trim: Any = 0.01, seed: Any = 1, **kw: Any) -> Any:
    r"""Alert complexity and placement volatility: double machine learning.

    Arguments and result as R's ``cxdml()``: the interactive model of
    ``dmlx()`` (ATE and ATTE, folds drawn as R's ``sample()`` after
    ``set.seed(seed)``), with 95% Wald intervals.

    .. rdoc begin

    Parameters
    ----------
    x
        A person-year table from ``otpyr()``, or what ``otpyr()`` takes (a data frame
        of the release or a table key).
    by
        ``"pool"`` (the default) for the years together, ``"year"`` for each year.
    yterm
        ``TRUE`` to adjust for the fiscal year in the pooled propensity and count
        models. Default ``TRUE``.
    lrn
        The learner of ``dmlx()``, for both nuisances. Default ``"forest"``.
    ntree
        The trees of a forest. Default ``500``.
    nfold
        The folds of the cross-fitting: a whole number from 2. Default ``3``.
    trim
        Propensities are kept within ``trim`` of 0 and 1. Default ``0.01``.
    seed
        The seed of the folds and of the learners. Default ``1``.

    Returns
    -------
    An object of class ``cxdml``: a data frame with one row per sample and estimand
    (``sample``, ``n``, ``estimand``, ``est``, ``se``, ``lo``, ``hi``).

    .. rdoc end


    .. rdoc begin

    Notes
    -----

    With :math:`\hat g_d(X)` the cross-fitted outcome regressions for :math:`cx = d`,
    :math:`\hat m(X)` the cross-fitted propensity (kept in :math:`[trim, 1 - trim]`) and
    :math:`D` the indicator of complex alerts, the ATE is the mean of the orthogonal
    score

    .. math::

       \hat g_1(X) - \hat g_0(X) + \frac{D (Y - \hat g_1(X))}{\hat m(X)} - \frac{(1 - D)(Y - \hat g_0(X))}{1 - \hat m(X)},

    and the ATTE the solution of the score of the treated (Chernozhukov et al. 2018,
    sec. 5.1), both with the standard errors of ``dmlx()`` and intervals
    :math:`\hat\theta \pm 1.96 \, se`. The effects are differences in expected changes per
    person-year (additive), not ratios as in ``cxvol()``. They rest on the covariates
    holding every common cause of alerts and changes, which records of this kind do not
    guarantee.

    **Setting and notation**

    Person-years with outcome :math:`Y` (``vm``), treatment :math:`D` (``cx``) and
    covariates :math:`X` (gender, age group, cluster and the year); estimands
    :math:`\theta_{ATE} = E[Y(1) - Y(0)]` and :math:`\theta_{ATTE} = E[Y(1) - Y(0) \mid D = 1]`;
    :math:`\hat g_d` and :math:`\hat m` the cross-fitted nuisances.

    **Algorithm**

    ``dmlx()`` with the interactive model: ``nfold`` folds drawn at ``seed``, the
    learners fitted on each fold's complement and predicted on the fold, propensities
    clipped to :math:`[trim, 1 - trim]`, then the two scores' means (the ATTE as the ratio
    of the summed score of the treated to the treated share) and their standard errors
    from the scores' variance.

    **Assumptions**

    Unconfoundedness given :math:`X`, overlap (the trimming hides its failure rather
    than curing it), independent person-years (a person over several years is not
    independent: the standard errors are then too small), and learners whose errors
    shrink fast enough.

    ``proof("cxdml")`` names the machine-checked theorems behind this measure.

    **References**

    Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W.
    and Robins, J. (2018). Double/debiased machine learning for treatment and
    structural parameters. *The Econometrics Journal*, 21(1), C1-C68.
    `https://doi.org/10.1111/ectj.12097 <https://doi.org/10.1111/ectj.12097>`__

    .. rdoc end

    """
    return jcall("cxdml", x=x, by=by, yterm=yterm, lrn=lrn, ntree=ntree, nfold=nfold, trim=trim,
                 seed=seed, **kw)


def lrncmp(x: Any, y: Any, lrns: Any = None, test: Any = None, nfold: Any = 5, cw: Any = 1,
           fold: Any = None, cut: Any = 0.5, seed: Any = 1) -> Any:
    r"""Learners compared on held-out cases, tuned inside the training cases.

    Arguments and result as R's ``lrncmp()``; ``lrns`` names built-in
    learners (``"glm"``, ``"lasso"``, ``"forest"``; None: all three),
    ``test`` a share (None: 1/3) or one bool per case.


    .. rdoc begin

    Parameters
    ----------
    x
        The predictors: a numeric matrix or data frame, one row per case; for
        ``print()``, a result of ``lrncmp()``.
    y
        The outcomes: 0 or 1 (or ``FALSE``/``TRUE``), one per case.
    lrns
        The learners: built-in names (``"glm"``, ``"lasso"``, ``"forest"``), or a named
        list whose elements are such a name or a list with functions ``fit(x, y, w, par)``
        and ``pred(m, newx)`` and optionally ``grid`` (a list of tuning values) and
        ``size(m)`` (default ``c("glm", "lasso", "forest")``).
    test
        The test cases: a share of the cases in (0, 1) drawn at random, or a logical
        vector, one per case (default ``1/3``).
    nfold
        The number of inner and outer folds: one whole number, at least 2 (default 5).
    cw
        The weights of the positive class: positive numbers (default 1).
    fold
        ``NULL`` (the default) for a shuffle of the training cases dealt round robin
        into ``nfold`` folds from ``seed``, or the outer fold of each training case (in
        the order of the training cases): whole numbers from 1 to the number of folds,
        each used.
    cut
        The cut on the probabilities: a number in (0, 1). Default 0.5.
    seed
        The seed of the split and the outer folds: one whole number (default 1).

    Returns
    -------
    A list of class ``"lrncmp"``: tabA data frame with one row per learner, class
    weight and set (``train``, ``cv``, ``test``): ``lrn``, ``cw``, ``set``, ``tpr``,
    ``fpr``, ``auc``, ``err``, ``size``, ``par`` (the index in ``grid`` chosen for the
    refitted model). testThe indices of the test cases. foldThe outer fold of each
    training case.

    .. rdoc end

    Notes
    -----
    The test cases are ``sort(sample.int(n, round(test * n)))`` and the
    folds of the training cases a permutation of ``rep_len(1:nfold, m)``,
    drawn as R draws them after ``set.seed(seed)``. Each learner is fitted
    with case weights :math:`w_i = c` for :math:`y_i = 1` and 1 otherwise
    (``cw`` gives :math:`c`): ``glm`` the logistic regression of
    ``glm.fit()`` (quasibinomial, IRLS), ``lasso`` ``enpath(alpha=1)`` at the
    :math:`\lambda` of least cross-validated deviance on folds
    ``rep_len(1:5, m)``, ``forest`` ``rfor(seed=1)``. For the training,
    cross-validated and test predictions :math:`\hat p`: ``tpr``
    :math:`= P(\hat p > \mathrm{cut} \mid y = 1)`, ``fpr`` the same for
    :math:`y = 0`, ``auc`` the Mann-Whitney statistic (average ranks for
    ties), ``err`` the share misclassified; ``size`` the nonzero slopes.
    Learners given as functions are R only.

    .. rdoc begin

    From the R help page:

    **Setting and notation**

    Cases :math:`i = 1, \dots, n` have predictors :math:`x_i` and an outcome
    :math:`y_i \in \{0, 1\}`. They are split into test cases :math:`T` and training cases
    :math:`S`. A learner is a pair of functions: ``fit(x, y, w, par)`` returns a model
    from cases with case weights :math:`w` and a tuning value ``par``, and
    ``pred(m, newx)`` returns probabilities :math:`\hat p(x)`; optionally ``grid``, a
    list of tuning values, and ``size(m)``, the size of a model. The built-in learners
    have the names ``suplrn()`` uses: ``"glm"`` (logistic regression by weighted
    maximum likelihood, ``stats::glm.fit()`` with the quasi-binomial family so that
    weights need not be whole), ``"lasso"`` (``enpath()`` with ``fam = "binomial"`` and
    the weights as its ``w``, so that the loss of row :math:`i` is weighted by
    :math:`w_i / \sum_k w_k`, the penalty chosen by its own 5-fold cross-validation at the
    least weighted deviance, folds dealt round robin in row order) and ``"forest"``
    (``rfor()`` on the 0/1 outcome, 500 trees, its bootstrap bags drawn with
    probabilities :math:`w_i / \sum_k w_k`, its predictions clipped to [0, 1]). Class
    weights :math:`w_i = c` for :math:`y_i = 1` and 1 for :math:`y_i = 0` take each value
    :math:`c` of ``cw`` (the :math:`W^+` of Zeng, Ustun and Rudin; Berk 2019, sec. 5.3,
    uses such weights to set the cost ratio).

    **Tuning**

    For training cases :math:`R` (all of :math:`S`, or :math:`S` without an outer
    fold), the cases of :math:`R` are dealt round robin in their order into ``nfold``
    inner folds :math:`R_1, \dots, R_K`; for each grid value :math:`\gamma`,

    .. math::

       \mathrm{cv}(\gamma) = \frac{\sum_k \sum_{i \in R_k} w_i\, \mathbf{1}\{\mathbf{1}[\hat p_{-k}(x_i; \gamma) > c] \ne y_i\}} {\sum_{i \in R} w_i},

    the weighted error at the cut :math:`c` (``cut``) of the model fitted without fold
    :math:`k`; the value of least :math:`\mathrm{cv}` (the first in ``grid`` on ties)
    is refitted on all of :math:`R`. A learner without a grid is fitted once.

    **What is reported**

    For each learner and class weight, three rows: ``train``, the refitted model on the
    cases of :math:`S` it was fitted to (optimistic); ``cv``, the nested
    cross-validation estimate: the cases of :math:`S` are split into outer folds
    (``fold``, or a shuffle of them dealt round robin from ``seed``), and the cases of
    each outer fold are predicted by a model tuned and fitted, as above, on the other
    outer folds only, the measures being computed on all such held-out predictions
    pooled; ``test``, the refitted model on :math:`T`. The measures are

    .. math::

       \mathrm{tpr} = \frac{\#\{\hat p > c, y = 1\}}{\#\{y = 1\}}, \quad \mathrm{fpr} = \frac{\#\{\hat p > c, y = 0\}}{\#\{y = 0\}},

    the AUC (Mann-Whitney, ties one half), the unweighted error, and ``size`` of the
    refitted model. No interval is given; with few test cases the test figures are
    noisy.

    **Assumptions and conventions**

    The cases are exchangeable; the test split and the folds are random unless given.
    ``seed`` sets R's generator for the split and the outer folds and restores it
    afterwards; the inner folds are deterministic. Every built-in learner takes the
    class weights; a learner given as a list is handed them as ``w`` and must use them
    itself. Missing values are refused. Failures of a learner are not caught. Time:
    about :math:`(K + 1)(K |\mathrm{grid}| + 1)` fits per learner and class weight.

    **What it does not do**

    It does not stratify the folds by outcome, repeat the split, test differences
    between learners, or choose the cut (see ``cstcut()`` on the cross-validated
    predictions).

    **References**

    Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification models for
    recidivism prediction. *Journal of the Royal Statistical Society, Series A*,
    180(3), 689-722. `https://doi.org/10.1111/rssa.12227
    <https://doi.org/10.1111/rssa.12227>`__

    Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice Settings*.
    Springer. `https://doi.org/10.1007/978-3-030-02272-3
    <https://doi.org/10.1007/978-3-030-02272-3>`__

    Varma, S. and Simon, R. (2006). Bias in error estimation when using
    cross-validation for model selection. *BMC Bioinformatics*, 7, 91.
    `https://doi.org/10.1186/1471-2105-7-91 <https://doi.org/10.1186/1471-2105-7-91>`__

    .. rdoc end

    """
    return jcall("lrncmp", x=x, y=y, lrns=lrns, test=test, nfold=nfold, cw=cw, fold=fold, cut=cut,
                 seed=seed)
