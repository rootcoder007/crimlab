# crimlab: Statistical Toolkit for Criminology and Sociolegal Research

Statistical methods for courts, corrections, policing, forensics and
sociolegal research, computed in a compiled 'C++' core. Disparity tests:
the veil-of-darkness contrast of Grogger and Ridgeway (2006)
[doi:10.1198/016214506000000168](https://doi.org/10.1198/016214506000000168)
, the outcome test and its infra-marginality problem, benchmark
decomposition of resident disparities, dyadic offending rates, and the
bounds a relative risk obeys given an odds ratio. Forensic methods:
genotype match probabilities with the correction of Balding and Nichols
(1994)
[doi:10.1016/0379-0738(94)90222-4](https://doi.org/10.1016/0379-0738%2894%2990222-4)
, the log-likelihood-ratio cost of Brummer and du Preez (2006)
[doi:10.1016/j.csl.2005.08.001](https://doi.org/10.1016/j.csl.2005.08.001)
with its calibrated minimum, mixture likelihood ratios, kinship and
paternity indices, database-search corrections, and Tippett and
empirical-cross-entropy plots. Policy evaluation: difference in
differences, event studies, staggered adoption, synthetic control and
regression discontinuity, with their plots. Also measures of sentencing,
custody and criminal careers, group-based trajectories, co-offending
networks, spatial statistics of incidents, small-count intervals,
sampling designs, randomisation tests and other designs of experiments,
estimates from the National Crime Victimization Survey with design-based
and generalised-variance standard errors, screens of financial records,
year-over-year change, survey estimates and audits of risk scores.
Police operations and traffic: staffing from the workload of calls for
service, Erlang queuing models of dispatch, shift coverage under
time-varying demand (Green, Kolesar and Whitt (2007)
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)
), demand forecasts checked on held-out past periods, and road-safety
network screening with the empirical Bayes before-after method of the
Highway Safety Manual of the American Association of State Highway and
Transportation Officials ('AASHTO') (2010, ISBN:978-1-56051-477-0), as
Lord, Qin and Geedipally (2021, ISBN:978-0-12-816818-9) set it out.
Alcohol and drug screening scores, the blood alcohol concentration
estimated by Widmark's formula with the factor of Seidl, Jensen and Alt
(2000)
[doi:10.1007/s004140000154](https://doi.org/10.1007/s004140000154) , and
statistical learning for risk forecasts (random forests, boosting and
Bayesian additive regression trees). Some functions download public data
(the Federal Bureau of Investigation's Crime Data Explorer, with a key
the user supplies, and open data portals); none does so unless called.
Mixed models fit a random intercept by restricted maximum likelihood,
coordinates are written as WKT without a spatial dependency, a map
specification is drawn as one self-contained file that opens offline,
and a crimedata table is read by its own column names. Where an identity
or bound has a machine-checked proof ('Lean'), the package names the
theorem.

## Notice of a newer release

Attaching the package in an interactive session says in one line when a
newer release exists, with the address to get it from. The page of the
latest release is asked for at most once a day, with a limit of two
seconds, and the answer is kept in
`tools::R_user_dir("crimlab", "cache")`; nothing is sent but that
request, nothing about the user or the session is collected, and a
failure is silent. A session that is not interactive (a script, a check,
a test) never asks.
[`updchk()`](https://rootcoder007.github.io/crimlab/reference/updchk.md)
asks once, when called. `options(crimlab.update = FALSE)` (in
`.Rprofile`, say), or the environment variable `CRIMLAB_NO_UPDATE_CHECK`
set to anything, turns the notice off.

## Data and the network

The package ships no data set beyond fixed reference tables (the carbon
intensities of
[`co2int()`](https://rootcoder007.github.io/crimlab/reference/co2int.md),
the TRIPOD items, the catalogues of
[`srchfig()`](https://rootcoder007.github.io/crimlab/reference/srchfig.md),
[`trcind()`](https://rootcoder007.github.io/crimlab/reference/trcind.md)
and
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md),
the presets of
[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md))
and simulated examples
([`polex()`](https://rootcoder007.github.io/crimlab/reference/polex.md),
[`synfix()`](https://rootcoder007.github.io/crimlab/reference/synfix.md)).
Requests are made only by the functions that say so on their pages, when
called:
[`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
and
[`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
(the Crime Data Explorer),
[`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
and its companions (publishers' portals),
[`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
and
[`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)
(the project's open data service),
[`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
(one oversight report),
[`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
given a key, and
[`updchk()`](https://rootcoder007.github.io/crimlab/reference/updchk.md).
Downloaded tables are cached in `tools::R_user_dir("crimlab", "cache")`;
nothing else is written outside the paths the user names.

## Options and environment variables

Every setting that changes what the package does, in one place:

- `FBI_API_KEY`: the api.data.gov key of
  [`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
  and
  [`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
  when `key` is not given (sent to api.usa.gov only).

- `options(crimlab.data = )`: the address of the project's open data
  service
  ([`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
  [`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md),
  [`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)).

- `options(crimlab.dl.dir = )`: the folder the parts of ranged downloads
  are kept in between calls (by default `dl` in
  `tools::R_user_dir("crimlab", "cache")`, which `R_USER_CACHE_DIR`
  moves); it must be the user's own and closed to others (mode 0700).

- `options(crimlab.opsfile = )` or `CRIMLAB_OPSFILE`: a file of
  operations presets
  ([`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)).

- `options(crimlab.plot = )`: the plotting defaults, set by
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

- `options(crimlab.examples = TRUE)`: run the examples that are long or
  reach the network (off by default).

- `options(crimlab.update = FALSE)`, `CRIMLAB_NO_UPDATE_CHECK` or
  `CRIMLAB_UPDATE_CHECK`: the update notice
  ([`updchk()`](https://rootcoder007.github.io/crimlab/reference/updchk.md)).

- `CRIMLAB_LOCATION` and `CODECARBON_COUNTRY_ISO_CODE`: the place
  [`dtctloc()`](https://rootcoder007.github.io/crimlab/reference/dtctloc.md)
  reports.

- `CRIMLAB_ASCII_ONLY`: set and not empty, text is printed in ASCII
  only.

`crimlab.drawblock` and `crimlab.opsship` exist for the package's own
tests (a smaller block of draws, another shipped presets file).

## See also

Useful links:

- <https://crimlab.dev/>

- <https://rootcoder007.github.io/crimlab/>

- <https://github.com/rootcoder007/crimlab>

- Report bugs at <https://github.com/rootcoder007/crimlab/issues>

## Author

**Maintainer**: Vansh Singh Ruhela <vsruhela@proton.me>
([ORCID](https://orcid.org/0009-0004-1750-3592))

Authors:

- Vansh Singh Ruhela <vsruhela@proton.me>
  ([ORCID](https://orcid.org/0009-0004-1750-3592))
