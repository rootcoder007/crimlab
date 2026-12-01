# The four directions of the First Nations Mental Wellness Continuum, from published indicators

Lays out a group's published indicators under the four outcomes of the
First Nations Mental Wellness Continuum Framework (hope, belonging,
meaning, purpose), each with its interval, and says which directions the
tables have no measure of.

## Usage

``` r
mhcont(
  data,
  grp,
  ind,
  est,
  lower,
  upper,
  hope = NULL,
  belong = NULL,
  meaning = NULL,
  purp = NULL,
  qual = NULL,
  conflvl = 0.95
)
```

## Arguments

- data:

  A data frame, one row per group and indicator.

- grp, ind, est, lower, upper:

  Column names: the group, the indicator, the estimate (percent) and its
  published limits.

- hope, belong, meaning, purp:

  The indicators taken as proxies for each direction, or `NULL` where
  the tables have none.

- qual:

  Optional column of quality flags: `"E"` rows are marked use with
  caution, and suppressed ones (`"F"`, `"x"`, `".."`, `"..."`) get no
  estimate.

- conflvl:

  Confidence level of the published intervals (default 0.95).

## Value

A data frame with the classes `mhcont` and `welprof`. Its columns are
`group`, `indicator` (the direction), `side` (`"wellness"`), `domain`
(the proxies), `estimate`, `lower`, `upper`, `usewithcau`, `shared`,
`proxy` (always `TRUE`); attribute `conflvl`.

## Details

The Framework (Health Canada and Assembly of First Nations 2015)
describes mental wellness as hope for the future, a sense of belonging
and connectedness to family, community and culture, a sense of meaning
and of how one's life fits into creation, and purpose in daily life. It
has no numeric scoring, and no survey table measures the four directions
as the Framework defines them. This function takes the indicators a user
names as proxies for each
(`hope = "Always or often has a hopeful outlook"`, ...), reports each
direction's level (the mean of its proxies, their standard errors
combined as independent; the proxies share respondents, so if they are
positively correlated that standard error is too small), marks every row
as a proxy, and reports a direction given no proxy as missing rather
than filling it from another. One indicator named for two directions
(Statistics Canada asks about “meaning and purpose” together) is used
for both and marked `shared`.

The result is read as a
[`welprof`](https://rootcoder007.github.io/crimlab/reference/welprof.md).
For the balance across the directions, call
[`holbal`](https://rootcoder007.github.io/crimlab/reference/holbal.md)
on the rows with a proxy (`x[x$domain != "no published proxy", ]`, with
`"domain"` as its domain column): a missing direction otherwise leaves
the balance `NA`, and a shared proxy counts once per direction it
serves, so give such directions half weight. Other frameworks of
wellness (Te Whare Tapa Wha, the Social and Emotional Wellbeing domains,
a Nation's own) take the same route through
[`welprof`](https://rootcoder007.github.io/crimlab/reference/welprof.md)
and
[`holbal`](https://rootcoder007.github.io/crimlab/reference/holbal.md),
which accept any set of domains.

In symbols, with \\z = \Phi^{-1}((1 + \gamma)/2)\\ and the published
limits \\(l_j, u_j)\\ of proxy \\j\\, its standard error is taken as
\\s_j = (u_j - l_j)/(2z)\\ (a symmetric normal interval), and a
direction with \\k\\ proxies gets \$\$\hat m = \frac1k \sum\_{j=1}^k
\hat p_j, \qquad \mathrm{se}(\hat m) = \frac1k \Big(\sum_j
s_j^2\Big)^{1/2}, \qquad \hat m \pm z\\ \mathrm{se}(\hat m),\$\$ `NA`
when a proxy is missing or suppressed for the group. The interval is
symmetric even where the published ones are not (logit or Wilson
intervals near 0 or 100 per cent), and the independence it assumes is
discussed above.

## Setting and notation

For a group, proxies \\j = 1, \dots, k\\ of a direction with published
estimates \\\hat p_j\\ and limits \\(l_j, u_j)\\, \\s_j\\ their implied
standard errors, \\\gamma\\ the confidence level, \\\hat m\\ the level
of the direction.

## Algorithm

A closed form per group and direction.

## Assumptions

The published intervals are symmetric normal intervals at `conflvl` and
the proxies of a direction are independent; both may fail, as said
above. The proxies stand for the directions only as far as the user's
choice of them does.

## References

Health Canada, Assembly of First Nations (2015). First Nations Mental
Wellness Continuum Framework. Ottawa: Health Canada. Catalogue no.
H34-278/1-2014E-PDF, ISBN 978-1-100-25328-2. Summary report:  
sac-isc.gc.ca/eng/1576093687903/1576093725971

## See also

[`welprof`](https://rootcoder007.github.io/crimlab/reference/welprof.md),
[`holbal`](https://rootcoder007.github.io/crimlab/reference/holbal.md).

## Examples

``` r
# your own table: made-up percentages for two communities, with limits;
# one item stands for both meaning and purpose, and none for belonging
own <- data.frame(
  community = rep(c("Lakeside", "Riverbend"), each = 2),
  item = rep(c("Hopeful", "Life has meaning"), 2),
  pct = c(64, 70, 58, 75),
  lo = c(59, 65, 52, 70),
  hi = c(69, 75, 64, 80)
)
mhcont(own, "community", "item", "pct", "lo", "hi", hope = "Hopeful",
       meaning = "Life has meaning", purp = "Life has meaning")
#> First Nations Mental Wellness Continuum: the four directions
#> ------------------------------------------------------------
#> Groups:     Lakeside; Riverbend
#> Directions: hope, belonging, meaning, purpose
#> Estimates:  percent, from the published tables
#> 
#> Lakeside
#> direction  estimate  interval           proxy
#>      hope        64  [59, 69]             yes
#> belonging        NA            none published
#>   meaning        70  [65, 75]    yes (shared)
#>   purpose        70  [65, 75]    yes (shared)
#> 
#> Riverbend
#> direction  estimate  interval           proxy
#>      hope        58  [52, 64]             yes
#> belonging        NA            none published
#>   meaning        75  [70, 80]    yes (shared)
#>   purpose        75  [70, 80]    yes (shared)
#> 
#> No published proxy: belonging
#> -- reported as missing, never filled from another direction.
#> 
#> Proxy for hope: Hopeful
#> Proxy for meaning: Life has meaning
#> Proxy for purpose: Life has meaning
#> Every level is a proxy: no survey table measures the directions as
#> the Framework defines them (Health Canada and AFN 2015).
#> yes (shared): one indicator serves two directions, counted for each.
```
