# Victimisation rates and totals from the NCVS, the way BJS computes them

The rate of a type of crime per 1,000 persons aged 12 or older (personal
crimes) or per 1,000 households (property crimes), or the number of
victimisations, by collection year (or pooled years) and by a
characteristic of the victim, with standard errors that respect the
survey's design, intervals and the reliability flag of the Bureau of
Justice Statistics (BJS).

## Usage

``` r
ncvrt(
  inc,
  pop,
  type = "violent",
  by = NULL,
  year = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95,
  est = c("rate", "total", "prev", "incident"),
  pool = NULL,
  var = c("tsl", "brr", "jkn"),
  fay = 0,
  cvmax = 30,
  ci = c("log", "wald", "bjs"),
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  prev = c("ovam", "old", "oiam"),
  tis = NULL
)
```

## Arguments

- inc:

  The incident file: `IDHH`, `IDPER`, `YEARQ`, `WGTVICCY`, `V4016` to
  `V4019`, `V4529` and `V4022`.

- pop:

  The person file (for personal crimes: `IDPER`, `YEARQ`, `WGTPERCY`,
  `V2117`, `V2118`) or the household file (for property crimes: `IDHH`,
  `YEARQ`, `WGTHHCY`, `V2117`, `V2118`).

- type:

  The type of crime: one of the names above (`"violent"` by default), or
  `V4529` codes.

- by:

  `NULL` or the name of a column of `pop` whose values are the domains
  (sex, age group, region): a characteristic of the person or household.
  A characteristic of the incident (a weapon, the place) is not a column
  of `pop`: give `inc` cut to the incidents that have it, and the rate
  is that of such victimisations in the whole population.

- year:

  `NULL` (every collection year of `pop`) or the years, each estimated
  on its own.

- abroad:

  `TRUE` keeps the victimisations outside the United States.

- cap:

  The most victimisations a series counts for: a whole number from 6, 10
  by default (BJS since 2012).

- level:

  The confidence level of the intervals. Default `0.95`.

- est:

  `"rate"` (the default), `"total"`, the number of victimisations,
  `"prev"`, the prevalence, or `"incident"`, the number of incidents.

- pool:

  `NULL`, or the years to pool: a vector of years (one estimate) or a
  list of them (one estimate each, named by the list's names or else by
  their years, `"2009-2011"`).

- var:

  `"tsl"` (Taylor linearisation, the default), `"brr"` (balanced
  repeated replication) or `"jkn"` (the stratified delete-one
  jackknife).

- fay:

  Fay's coefficient \\k\\ for `var = "brr"`: from 0 (included, the
  default) to 1 (excluded).

- cvmax:

  The largest percent relative standard error of an estimate not
  flagged: 30 by default.

- ci:

  `"log"` (the default), `"wald"` or `"bjs"` (BJS's printed limits).

- ygrp:

  The first year of each Year Group and the year after the last:
  increasing whole numbers, the last `Inf` for a group without an end.
  Default `c(1993, 1997, 2006, 2016, Inf)`.

- prev:

  For `est = "prev"`, the method: `"ovam"` (the default), `"old"` or
  `"oiam"`.

- tis:

  For `prev = "oiam"`, the name of the column of `pop` holding the time
  in sample of the interview, 1 to 7 (the documents name no variable:
  take it from the codebook of the year's file; the files from the first
  quarter of 2015 on call it `TIS`). A column with another value in an
  interview of the estimate is refused.

## Value

A data frame with a row per year (or pool) and domain: `year` (or
`pool`, the label of the years), `group` (with `by`), `rate` per 1,000
(or `total` or `incident`), `se`, `lo` and `hi`, `cv` (percent), `nvic`
(the victimisations in the estimate, with their series), `n` (the
interviews), `N` (the estimated population of the domain, the sum of the
weights of its interviews: persons aged 12 or older, or households; for
pooled years the sum over the years, to be divided by their number for
an annual average; the \\\hat N\\ that
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
takes for a rate), `df` and `flag`; for `est = "prev"`, `prev`
(percent), `se`, `lo`, `hi`, `cv`, `rse`, `vict` and `sev` (the number
of victims and its standard error), `nvic` (the victims of the sample),
`n`, `N` (the sum of the prevalence weights), `df` and `flag`. Attribute
`"unmatched"`, the victimisations of the type with no interview of
positive weight to carry them (left out); attribute `"note"`, when a
year lacks the design variables, the text of the warning that names it.

## Details

With \\v_l\\ the series-adjusted victimisation weight of victimisation
\\l\\ (`WGTVICCY` times the series count, see
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md))
and \\w_i\\ the weight of person or household interview \\i\\
(`WGTPERCY` or `WGTHHCY`), the total and the rate of crime \\C\\ in
domain \\D\\ are \$\$\hat t\_{C,D} = \sum\_{l \in C, D} v_l, \qquad
R\_{C,D} = 1000 \frac{\sum\_{l \in C, D} v_l}{\sum\_{i \in D} w_i}\$\$
(Shook-Sa, Couzens and Berzofsky 2015, sections 3.1.1 and 3.1.3). The
victimisations are first moved onto the interview that reported them,
the four steps of the guide's section 2.2: those of the type (and in the
United States) are picked, summed per interview with their series
counts, the sums merged onto the person or household file (0 for an
interview without any), and divided by the interview's weight, the
victimisation adjustment factor of its section 2.2.4 times the count.
With \\y_i = \sum\_{l \in i, C} v_l\\, \\x_i = w_i\\ and \\X = \sum\_{i
\in D} w_i\\, the linearised values of the rate are \\z_i = (y_i - R
x_i) / X\\ inside the domain and 0 outside it, those of the total \\z_i
= y_i\\; with \\Z\_{hj}\\ the sum of the \\z_i\\ of first-stage unit
\\j\\ of stratum \\h\\ and \\\bar Z_h\\ their mean over its \\n_h\\
units, the Taylor variance is \$\$V\_{TSL} = \sum_h \frac{n_h}{n_h - 1}
\sum\_{j = 1}^{n_h} (Z\_{hj} - \bar Z_h)^2\$\$ (Williams et al. 2015,
section 2.2.2), the pseudo-stratum `V2117` as stratum and `V2118` (BJS's
half-sample code) as the first-stage unit:
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
computes it, with the interviews of positive weight as the sample and
the groups of `by` as domains, so that no first-stage unit is dropped
(the guide's section 3). The incident file carries no record of a
first-stage unit where nobody was victimised, which is why the guide
adds dummy records for totals (its section 2.1); here the person or
household file supplies every unit. The rate multiplies the estimate and
its standard error by 1,000. BJS's design variables `V2117` and `V2118`
are not available for the first half of 1993 or for 2016 (Tapp and Coen
2025, Methodology; Berg and Tapp 2024): no direct standard error can be
computed for those periods from them. An estimate with an interview
whose `V2117` or `V2118` is missing is therefore given alone: `se`,
`lo`, `hi`, `cv` and `df` are `NA`, and `flag` is `TRUE` for 10 or fewer
victimisations and `NA` otherwise (the relative standard error is not
known); a warning names the years and the attribute `"note"` holds its
text, and the other estimates of the call are not affected, so that a
series over 1993 to today is one call. BJS itself publishes those years
with standard errors that do not come from the design variables.
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
gives one from the parameters of a generalised variance function (`a`,
`b`, `c`; its bundled ones are those published for 1993 to 2014).

Pooled years (`pool`, each element the years of one estimate) are
estimated together. With \\Y\\ the years pooled, a pooled total is the
total of all of them, \\\hat t_Y = \sum\_{y \in Y} \hat t_y\\ (divide it
and its standard error by the number of years for an annual average),
and a pooled rate is the victimisations of all the years over the
interviews of all the years, \\R_Y = 1000 \sum_y \hat t_y / \sum_y \hat
N_y\\, an average annual rate, the years weighted by their populations.
The same first-stage units are used for every year of a Year Group, so
the years of a group are correlated and those of different groups are
independent: the strata are then the pairs (Year Group, `V2117`),
written `group:V2117`, with `V2118` within them (Williams et al. 2015,
exhibits 2.2A and 2.2.2A; Shook-Sa, Couzens and Berzofsky 2015, section
2.1). `ygrp` gives the first year of each Year Group and, last, the year
after the last one, `Inf` for a last group without an end. Its default
`c(1993, 1997, 2006, 2016, Inf)` is the three groups of the sources,
1993 to 1996 (Williams et al.; the guide's design variables start in
1994), 1997 to 2005 and 2006 to 2015 (the guide, section 2.1, which
places 2013 to 2015 in the third group), and the years from 2016 on as
one further group. BJS defines no Year Group after 2015 in the guides
held here (the guide to direct variance estimation and the evaluation,
both of 2015): the fourth group is this package's reading, that the
sample of first-stage units phased in from 2016 is one design, so that
its years share their units and are correlated. Give `ygrp` to say
otherwise: more boundaries where the survey's documentation of a later
year names a new sample, or `c(1993, 1997, 2006, 2016)` to have the
pooled years from 2016 on refused. A year in no group is refused with
the `ygrp` to give. A single year needs no Year Group.

`var = "brr"` gives the standard error by balanced repeated replication
(Williams et al. 2015, section 2.2.3): each half-sample takes one of the
two first-stage units of every stratum, the weights of that unit are
multiplied by \\2 - k\\ and those of the other by \\k\\, the estimate is
computed again on each of the \\G\\ half-samples, and \$\$V\_{BRR} =
\frac{1}{G (1 - k)^2} \sum\_{g = 1}^{G} (\hat\theta_g -
\hat\theta)^2.\$\$ With \\k = 0\\ (`fay = 0`, the default) the weights
are doubled and set to zero and \\V\_{BRR}\\ is the formula of Williams
et al.; a \\k\\ between 0 and 1 is Fay's method, which BJS uses (Tapp
and Coen 2025, Methodology; Wolter 2007, chapter 3). The sources name
Fay's method but no coefficient, so the default is the construction they
write out. The half-samples are in full orthogonal balance: with the
\\H\\ strata in the order they first appear and \\G\\ the smallest power
of 2 above \\H\\, half-sample \\g\\ takes the first unit of stratum
\\h\\ (in the order the units first appear) when \\(-1)^{b(g - 1, h)} =
1\\, \\b(g - 1, h)\\ the number of bits that \\g - 1\\ and \\h\\ share,
the entry of row \\g\\ and column \\h + 1\\ of Sylvester's Hadamard
matrix of order \\G\\ (Wolter 2007, chapter 3). The half-samples come
from `V2117` and `V2118` (or the strata of the Year Groups), as Williams
et al. built them, so no replicate weights are needed; every stratum
must have exactly two first-stage units. For a total, BRR and Taylor
give the same variance, whatever \\k\\: with \\d_h = Z\_{h1} - Z\_{h2}\\
and \\\epsilon\_{gh} = \pm 1\\ as half-sample \\g\\ takes the first or
the second unit of stratum \\h\\, \\\hat\theta_g - \hat\theta = (1 - k)
\sum_h \epsilon\_{gh} d_h\\; the columns of the Hadamard matrix are
orthogonal, \\\sum_g \epsilon\_{gh} \epsilon\_{gh'} = 0\\ for \\h \ne
h'\\, so \\V\_{BRR} = \sum_h d_h^2\\, and with \\n_h = 2\\, \\V\_{TSL} =
\sum_h 2 \cdot 2 (d_h / 2)^2 = \sum_h d_h^2\\ (Wolter 2007, chapter 3).

`var = "jkn"` is the stratified delete-one jackknife, for the files
whose strata do not all have two first-stage units (from 2017 on some
pseudo-strata have three, and balanced half-samples cannot be formed):
replicate \\(h, j)\\ leaves first-stage unit \\j\\ of stratum \\h\\ out
and multiplies the weights of the other units of the stratum by \\n_h /
(n_h - 1)\\, the estimate is computed again on each,
\\\hat\theta\_{(hj)}\\, and \$\$V\_{JK} = \sum_h \frac{n_h - 1}{n_h}
\sum\_{j = 1}^{n_h} (\hat\theta\_{(hj)} - \hat\theta)^2\$\$ (Wolter
2007, chapter 4; Rust and Rao 1996), about the estimate of the whole
sample. It takes any number of units from two in a stratum, and for a
total it is the Taylor variance exactly. For the prevalence the weights
are built again in each replicate, as with `"brr"`.

`flag` marks an estimate BJS would call unreliable: a percent relative
standard error `cv` above `cvmax`, or 10 or fewer victimisations in the
estimate (`nvic`), counted with their series as the guide prescribes
(Shook-Sa, Couzens and Berzofsky 2015, section 4). The default
`cvmax = 30` is the rule Williams et al. (2015, section 3.3) and the
guide (sections 4.1 and 4.3) recommend; `cvmax = 50` gives the rule
printed in BJS's bulletins ("Estimate is based on 10 or fewer sample
cases, or coefficient of variation is greater than 50%", Tapp and Coen
2025). The guide also recommends that an estimate that rounds to 0 at
the digits shown not be displayed (BJS prints a dash, section 4): the
result is a plain data frame, so that rule is left to the table that
shows it.

The interval: with \\q\\ the quantile of Student's t at `level` on the
design's degrees of freedom `df` (first-stage units less strata; BJS and
Williams et al. use the normal 1.96, which `ci = "bjs"` takes),
`ci = "log"` (the default) is the log-transform interval Williams et al.
(2015, section 4) recommend for rates and totals, \$\$\hat\theta
\exp(-q\\ s / \hat\theta), \qquad \hat\theta \exp(q\\ s /
\hat\theta),\$\$ \\s\\ the standard error: never below 0, and a point at
0 for an estimate of 0. `ci = "wald"` is \\\hat\theta \pm q s\\, which
for a rare crime or a small domain can go below 0, and `ci = "bjs"` is
\\\hat\theta \pm z s\\ with \\z\\ the normal quantile (1.96 at the
default `level`): the limits BJS prints, for rates, totals and
prevalence alike.

The types of crime are those of BJS, from the type-of-crime code `V4529`
(BJS, "NCVS type of crime" recodes): `"violent"` (codes 1 to 20),
`"rsa"` rape or sexual assault (1-4, 15, 16, 18, 19), `"robbery"`
(5-10), `"aggasl"` aggravated assault (11-13), `"smpasl"` simple assault
(14, 17, 20), `"vxsa"` violent crime excluding simple assault,
`"ptheft"` personal theft (21-23), `"personal"` (1-23); `"property"`
(31-33, 40, 41, 54-59), `"burglary"` burglary or trespassing (31-33),
`"mvt"` motor vehicle theft (40, 41) and `"theft"` (54-59). Or give the
codes themselves, all personal (up to 23) or all property (31 on).
Victimisations outside the United States (`V4022` 1) are left out, as in
BJS's reports (Thompson and Tapp 2023), unless `abroad = TRUE`.

`est = "incident"` counts incidents, criminal acts however many victims
they had, rather than victimisations: each victimisation is weighted by
its incident weight \\u_l\\, the series-adjusted victimisation weight
divided by the number of persons victimised in the incident as the
respondent reported it; for a property crime, whose victim is the
household, the incident weight is the series-adjusted victimisation
weight itself (BJS 2017, chapter 5, "Series crimes" and "Multiple
victims"; Tapp and Coen 2025, Methodology). The total is \\\hat t =
\sum\_{l \in C, D} u_l\\ (BJS 2017, chapter 6, "Total crime estimates"),
with the variance of a total above. The incident weight is read from
`SERIES_IWEIGHT` of the incident records of the concatenated file, ICPSR
38604 (BJS's series incident weight, kept by
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)
as `winc`); without that column a property crime takes the
series-adjusted victimisation weight and a personal crime is refused.
`nvic` still counts the victimisations of the estimate.

`est = "prev"` is the prevalence: the percentage of persons (personal
crimes) or households (property crimes) victimised at least once in the
year, `prev`, and their number, `vict` (with its standard error `sev`).
An interview reports the type when a victimisation of the type (a series
counting like any other) is attached to it; person or household \\k\\ of
a collection year is a victim, \\V_k = 1\\, when one of its interviews
of the year (one or two, `IDPER` or `IDHH` with the year of `YEARQ`)
reports it, and the indicator is put on every interview of \\k\\ that
year (Berzofsky, Zimmer and Krebs 2024, sections 1.2.1 and 5.1). With
\\p_i\\ the prevalence weight of interview \\i\\ and \\k(i)\\ its person
or household, \$\$\hat T_D = \sum\_{i \in D} p_i V\_{k(i)}, \qquad P_D =
100 \frac{\sum\_{i \in D} p_i V\_{k(i)}}{\sum\_{i \in D} p_i}\$\$ (the
weighted sum and the weighted mean of the victim indicator, the same
reference, section 5.1). `prev` chooses the weight, built on all the
interviews of positive weight of each collection year (not domain by
domain) for the type of crime asked; with \\w_i\\ the person or
household weight (`WGTPERCY` or `WGTHHCY`) and \\v^0_i\\ the
victimisation weight `WGTVICCY` (not series-adjusted) of the
victimisations of the type in interview \\i\\, 0 for an interview
without one:

- `"ovam"` (the default), the one-victimization adjustment method that
  BJS uses from *Criminal Victimization, 2023* on (Berg and Tapp 2024;
  Berzofsky, Zimmer and Krebs 2024, sections 3.1, 4.1.1 and 5.2): an
  interview of a non-victim starts at \\p^0_i = w_i\\; an interview with
  a victimisation at \\p^0_i = v^0_i / 2\\; the other interview of a
  victim interviewed twice and victimised in one interview only takes
  \\v^0 / 2\\ of the interview with the victimisation. Then, \\O\\ the
  victims with exactly one victimisation in the year (series counts
  included, Berg and Tapp 2024, "Series adjustment") and \\N\\ the
  non-victims, the victims' weights are multiplied by \\f_1 = \sum\_{i
  \in O} v^0_i / \sum\_{i \in O} p^0_i\\ over the interviews of \\O\\
  (the victimisation weights of their victimisations, one per interview,
  over their initial weights) and the non-victims' by \\f_2 = (\sum_i
  w_i - \sum\_{i \notin N} p^1_i) / \sum\_{i \in N} p^1_i\\, so that the
  weights still sum to the population.

- `"old"`, the method of BJS's reports through *Criminal Victimization,
  2022*: \\p_i = w_i\\ (Berzofsky, Zimmer and Krebs 2024, section 2.2.1;
  Berg and Tapp 2024).

- `"oiam"`, the one-interview adjustment method the same report
  evaluated and did not recommend (sections 3.2 and 5.3): with the
  halves of the year (quarters 1-2 and 3-4 of `YEARQ`), \\\hat p_2\\ the
  weighted share, among those interviewed in both halves and not
  victimised in the first, of those victimised in the second, and \\\hat
  p_8\\ the share, among those interviewed in both and not victimised in
  the second, of those victimised in the first, the victims' weights are
  multiplied by \\(T_1 + \hat p_2 W_2 + \hat p_8 W_8) / T_1\\, \\T_1\\
  the weights of the victims and \\W_2\\, \\W_8\\ those of the
  non-victims interviewed in the first or the second half only; the
  victims' interviews in time in sample 1 by the bounding factor \\\bar
  r\_{2-7} / r_1\\, \\r_t\\ the prevalence of the interviews in time in
  sample \\t\\ with these weights; and the non-victims' as in `"ovam"`.
  It needs `tis`.

The documents leave three cases open, read here as follows: the
victimisations of one interview carry one `WGTVICCY` (twice the
interview's weight times the bounding and time-in-sample factors of the
type, section 1.2.2), so the largest is taken where a file gives
several, whatever the order of its records; a person or household with
more than two interviews in a year of the estimate is refused (the
groups of the method are those of one or two), with the number of such
persons and never their identifiers; when no victim has exactly one
victimisation, \\f_1 = 1\\, and the bounding factor is 1 without
interviews in time in sample 1 or without a victim among them, the mean
being over the times 2 to 7 present. The standard errors treat the
prevalence weights as fixed: the linearised values of the ratio are
\\z_i = p_i (V\_{k(i)} - \hat P / 100) / \sum\_{i \in D} p_i\\ in the
domain, 0 outside it, and of the number \\p_i V\_{k(i)}\\, with the
Taylor variance above (BJS computed its prevalence standard errors by
Taylor linearisation, Berg and Tapp 2024, Methodology; Berzofsky, Zimmer
and Krebs 2024, table 6). With `var = "brr"` the weights are built again
in each half-sample from its person, household and victimisation
weights, as BJS builds its replicate prevalence weights (Berg and Tapp
2024, Methodology). The interval of `ci = "log"` is the logit interval
of
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md);
`ci = "wald"` is \\P \pm q s\\ with \\q\\ from Student's t, and
`ci = "bjs"` that of BJS's report (\\P \pm 1.96 s\\, Berg and Tapp 2024,
Methodology); `rse` and the flag are those of
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
`nvic` there the victims of the sample.

The Taylor standard errors from the public file are the direct method
Williams et al. (2015) evaluated and recommend; BJS's bulletins give
standard errors from replicate weights or from generalised variance
functions
([`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)),
which differ from these in the second digit. Rates are estimates of a
survey of victims' reports, not counts of crime (Lohr 2019).

Notation, algorithm and assumptions: interviews \\i\\ in strata \\h\\
and first-stage units \\j\\, victimisations \\l\\, as above. The
estimate is one weighted pass; the Taylor variance one pass over the
units; BRR and the jackknife recompute the estimate on each replicate
(\\G\\ or \\\sum_h n_h\\ of them); nothing is iterated. The variances
assume the design as the variables describe it (with-replacement
sampling of first-stage units within strata) and the weights as given
(the nonresponse and calibration adjustments are taken as fixed); the
intervals are asymptotic. The counts assume victims report as the survey
records, with series counted by the rule of
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md).

Errors: a table that is not a data frame or lacks a column needed;
`type` not one of the names nor codes of one kind; `by` not a column of
`pop`; `year` not numbers; `year` and `pool` both given; no interview of
positive weight in a year or pool; a pooled year outside the Year Groups
of `ygrp`, or `ygrp` not increasing whole numbers; `fay` outside 0
(included) to 1 (excluded); `cvmax` not positive; with `var = "brr"`, a
stratum without exactly two first-stage units (the message names
`var = "jkn"`); and those of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
(a stratum with one first-stage unit among them).

## References

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC.

Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
Estimation, Estimate Reliability, and Confidence Intervals for the
National Crime Victimization Survey*. NCJ 249242. Bureau of Justice
Statistics, Washington, DC.

Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ
310547. Bureau of Justice Statistics, Washington, DC.

Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
Springer.
[doi:10.1007/978-0-387-35099-8](https://doi.org/10.1007/978-0-387-35099-8)

Rust, K. F. and Rao, J. N. K. (1996). Variance estimation for complex
surveys using replication techniques. *Statistical Methods in Medical
Research*, 5(3), 283-310.
[doi:10.1177/096228029600500305](https://doi.org/10.1177/096228029600500305)

Berg, E. and Tapp, S. N. (2024). *A New Measure of Prevalence for the
National Crime Victimization Survey*. NCJ 307554. Bureau of Justice
Statistics, Washington, DC.

Berzofsky, M., Zimmer, S. and Krebs, C. (2024). *National Crime
Victimization Survey: Prevalence Estimation Methods*. NCJ 308745. RTI
International, for the Bureau of Justice Statistics, Washington, DC.
[doi:10.21428/cb6ab371.8c56e13f](https://doi.org/10.21428/cb6ab371.8c56e13f)

Bureau of Justice Statistics (2017). *National Crime Victimization
Survey, 2016: Technical Documentation*. NCJ 251442. Washington, DC.

Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman, J.
L. (2012). *Methods for Counting High-Frequency Repeat Victimizations in
the National Crime Victimization Survey*. NCJ 237308. Bureau of Justice
Statistics, Washington, DC.

Thompson, A. and Tapp, S. N. (2023). *Criminal Victimization, 2022*. NCJ
307089. Bureau of Justice Statistics, Washington, DC.

Lohr, S. L. (2019). *Measuring Crime: Behind the Statistics*. Chapman
and Hall/CRC, Boca Raton.
[doi:10.1201/9780429201189](https://doi.org/10.1201/9780429201189)

## See also

[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)
to join the files;
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
for percentages,
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
for the test of a difference,
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
for generalised variance functions and
[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
to draw the results;
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for the variance.

## Examples

``` r
set.seed(3)
np <- 400
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(c(2009.1, 2010.1), each = np / 2),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 60)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(c(1:23, 31:59), 60, TRUE), V4022 = 3
)
# the rate per 1,000 with the log interval, which stays above 0
ncvrt(inc, pop, "violent")
#>   year      rate       se        lo       hi       cv nvic   n        N df
#> 1 2009 194.26009 45.68538 115.02993 328.0623 23.51764   18 200 237418.0 10
#> 2 2010  75.88185 23.25769  38.33088 150.2197 30.64987    7 200 241153.9 10
#>    flag
#> 1 FALSE
#> 2  TRUE
ncvrt(inc, pop, "violent", by = "V3018", year = 2010)
#>   year      group     rate       se       lo       hi       cv nvic   n
#> 1 2010   (1) Male 53.35769 36.99891 11.38160 250.1444 69.34129    2  97
#> 2 2010 (2) Female 96.90835 46.46656 33.29462 282.0644 47.94897    5 103
#>          N df flag
#> 1 116430.4 10 TRUE
#> 2 124723.4 10 TRUE
# the two years pooled, the number of victimisations by replication
ncvrt(inc, pop, "violent", est = "total", pool = 2009:2010, var = "brr")
#>        pool    total      se       lo       hi      cv nvic   n        N df
#> 1 2009-2010 64420.04 15209.7 38067.34 109015.8 23.6102   25 400 478571.9 10
#>    flag
#> 1 FALSE
# the percentage of persons victimised, and the method before 2023
ncvrt(inc, pop, "violent", est = "prev", year = 2010)
#>   year     prev       se       lo       hi       cv      rse    vict      sev
#> 1 2010 7.588185 2.234047 3.880916 14.30962 29.44113 11.41758 18299.2 5670.357
#>   nvic   n        N df flag
#> 1    7 200 241153.9 10 TRUE
ncvrt(inc, pop, "violent", est = "prev", year = 2010, prev = "old")
#>   year     prev       se       lo       hi       cv      rse     vict      sev
#> 1 2010 3.794092 1.162884 1.902301 7.424829 30.64987 9.368107 9149.601 2835.178
#>   nvic   n        N df flag
#> 1    7 200 241153.9 10 TRUE
try(ncvrt(inc, pop, "burglary"))
#> Error : ncvrt: `pop` has no column WGTHHCY.
```
