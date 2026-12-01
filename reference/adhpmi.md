# Insect age for a minimum post-mortem interval: degree hours and growth curves

Estimates how long before collection immature insects started
developing, from a temperature series at the scene: by accumulated
degree hours (ADH) against the user's required ADH for the observed
stage (`method = "adh"`), or by reconstructing the expected larval
length under the varying temperatures from the user's
constant-temperature growth curves and choosing the hatching time whose
expected length best fits the measured larvae (`method = "curve"`,
Pigoli, Hall and Aston 2020, sec. 19.3 and 19.6).

## Usage

``` r
adhpmi(
  temp,
  dt = 1,
  ldt = NULL,
  udt = Inf,
  req = NULL,
  method = c("adh", "curve"),
  curv = NULL,
  tc = NULL,
  tg = NULL,
  y = NULL,
  post = NA,
  nmax = NULL
)
```

## Arguments

- temp:

  Temperatures (degrees Celsius), oldest first, one per step, the last
  step ending at collection: finite numbers.

- dt:

  Step length in hours: positive. Default `1`.

- ldt, udt:

  Lower and upper developmental thresholds (`"adh"`): numbers, `ldt`
  below `udt` (`udt` may be `Inf`). Default `udt = Inf`.

- req:

  Required ADH for the stage observed (`"adh"`): positive numbers.

- method:

  `"adh"` (the default) or `"curve"`.

- curv:

  Growth curves (`"curve"`): a numeric matrix, one row per grid time of
  `tg`, one column per temperature of `tc`.

- tc:

  Temperatures of the columns of `curv`: increasing, covering every
  value of `temp`.

- tg:

  Times after hatching (hours) of the rows of `curv`: increasing, at
  least two.

- y:

  Larval lengths measured at collection (`"curve"`), in the units of
  `curv`.

- post:

  `TRUE`, `FALSE` or `NA`: whether the larvae were seen to be
  post-feeding (see the growth-curve section). Default `NA`.

- nmax:

  `NULL` (every step a candidate start), or the number of most recent
  steps to consider.

## Value

A list of class `adhpmi` (plot method
[`plot.adhpmi()`](https://rootcoder007.github.io/crimlab/reference/frplot.md)).
For `"adh"`: `adh`, a data frame of `before` (hours before collection,
\\j \Delta\\) and `adh` (\\A_j\\); `start`, the hours before collection
at which each `req` is reached (`NA` where never). For `"curve"`, a
list: `start`, the estimated hatching time in hours before collection
(`NA` when no start is admissible); `len`, its reconstructed length at
collection; `prof`, a data frame of `before`, `len`, `post` (falling
phase at collection), `crit` (\\Q\\) and `ok` (admissible), one row per
candidate.

## Details

Errors: missing or non-finite temperatures; `udt` not above `ldt`;
`curv` not `length(tg)` by `length(tc)`; `tc` or `tg` not increasing; a
temperature outside `tc`.

## Setting and notation

The temperature series \\T_1, \dots, T_n\\ (`temp`), oldest first, each
the temperature over a step of \\\Delta\\ hours (`dt`), the last step
ending at collection. "Hours before collection" of the start of step
\\i\\ is \\(n - i + 1) \Delta\\. The temperature is taken as constant
within a step.

## Accumulated degree hours (method = "adh")

With lower and upper developmental thresholds \\L\\ (`ldt`) and \\U\\
(`udt`), step \\i\\ contributes \\g_i \Delta\\, \\g_i = \max(0,
\min(T_i, U) - L)\\ (the "horizontal cut-off" at the upper threshold),
and \$\$A_j = \Delta \sum\_{i = n - j + 1}^{n} g_i, \quad j = 1, \dots,
n,\$\$ is the ADH accumulated over the last \\j\\ steps. For a required
amount \\R\\ (`req`, from the species' reference data for the stage
observed) the start is the time \\h\\ before collection at which the
backward accumulation reaches \\R\\: with \\j\\ the first step with
\\A_j \ge R\\, \$\$h = (j - 1) \Delta + (R - A\_{j - 1}) / g\_{n - j +
1}, \quad A_0 = 0,\$\$ exact under constant temperature within the step;
`NA` when the series never accumulates \\R\\. Several values of `req` (a
range for the stage) give several starts. ADH divided by 24 are degree
days (ADD).

## Growth-curve reconstruction (method = "curve")

The user gives constant-temperature mean growth curves
\\\mathcal{L}\_{T^\*\_k}(u)\\, larval length at time \\u\\ after
hatching, on a common grid \\u_1 \< \dots \< u_G\\ (`tg`) for
temperatures \\T^\*\_1 \< \dots \< T^\*\_K\\ (`tc`): `curv[g, k]`. For a
temperature \\T\\ between \\T^\*\_k\\ and \\T^\*\_{k+1}\\ the curve is
interpolated linearly in temperature at each grid time,
\$\$\mathcal{L}\_T(u_g) = \frac{T^\*\_{k+1} - T}{T^\*\_{k+1} - T^\*\_k}
\mathcal{L}\_{T^\*\_k}(u_g) + \frac{T - T^\*\_k}{T^\*\_{k+1} - T^\*\_k}
\mathcal{L}\_{T^\*\_{k+1}}(u_g),\$\$ and linearly in \\u\\ between grid
times. This differs from the handbook's interpolation: Pigoli et al.
first register the curves (landmark warping of hatching, peak and
pupation times) and interpolate the shapes and the warping functions
separately; without registration, interpolating curves whose peaks fall
at different times blurs the peak. Give curves at temperatures close
enough, or already registered, for the interpolation to be adequate.
Smoothing the experimental data into curves is also left to the user.

The expected length under the series started at step \\s\\ follows eq.
19.1 by Euler steps of \\\Delta\\: \$\$\ell_s = \mathcal{L}\_{T_s}(u_1),
\quad \ell\_{i+1} = \ell_i + \Delta \\
\mathcal{L}'\_{T_i}\big(\mathcal{L}\_{T_i}^{-1}(\ell_i)\big), \quad i =
s, \dots, n,\$\$ the growth rate of the constant-temperature curve at
the point where it has the current length. The inverse is taken on the
rising part of the curve (up to its maximum) while the larva feeds and
on the falling part (post-feeding shrinkage) once the length has reached
the maximum of the current curve; the derivative is the slope of the
grid segment that holds the length; a length beyond the end of the
falling part, or a curve with no fall after a reached maximum, grows at
rate 0. The handbook states the recursion; the phase rule is this
function's.

With measured lengths \\Y_1, \dots, Y_m\\ (`y`) at collection, the
criterion for a start at step \\s\\ is (eq. 19.3) \$\$Q(s) =
\sum\_{i=1}^{m} (\ell\_{n+1}(s) - Y_i)^2,\$\$ and the estimate is the
admissible \\s\\ minimising it, reported as hours before collection;
ties go to the latest start. `post = TRUE` admits only starts whose
reconstructed larva is in the falling phase at collection,
`post = FALSE` only those still feeding, `NA` all. Candidates are the
starts of the last `nmax` steps (all by default). Cost: \\O(n^2 G)\\ for
\\n\\ candidate starts.

## Algorithm

`"adh"`: the rates \\g_i\\ are reversed so that the first is the step
ending at collection, their cumulative sum times \\\Delta\\ gives \\A_1,
\dots, A_n\\, and for each value of `req` the first \\j\\ with \\A_j \ge
R\\ is found by a linear scan and the start interpolated within that
step as above (that step has \\g \> 0\\, since \\A\_{j-1} \< R \le
A_j\\); \\O(n)\\ per value. No iteration.

`"curve"`: (1) for every step \\i\\ the curve at \\T_i\\ is formed on
the grid by the interpolation in temperature (a temperature equal to the
last of `tc` takes that column); (2) for each candidate start \\s = n,
n - 1, \dots\\ (latest first) the Euler recursion runs from \\s\\ to
\\n\\ with the phase rule, a length within \\10^{-9}
\max(\|\mathcal{L}\|\_\infty, 1)\\ of the curve's maximum counting as
having reached it; (3) \\Q(s)\\ is computed for each, and the admissible
minimum taken (the first, so the latest start, among equal values). The
recursion is a fixed number of steps; nothing is iterated to
convergence.

## Assumptions and what is not done

The scene temperatures are those the insects experienced; development is
linear in temperature between the thresholds (ADH) or follows the local
dynamics of eq. 19.1 (curves). No interval is given: the asymptotic
interval of Pigoli et al. (2017) is not printed in the handbook and is
not implemented (the criterion profile `prof` shows how flat it is).
Nonlinear development models (Sharpe-DeMichele, logistic, GAM) and
spectral ageing are not provided. Missing temperatures are refused.

## References

Pigoli, D., Hall, M. J. R. and Aston, J. A. D. (2020). Estimation of
insect age for assessing minimum post-mortem interval in forensic
entomology casework. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett,
M. (eds.), *Handbook of Forensic Statistics*, chapter 19. Chapman and
Hall/CRC, Boca Raton. Sections 19.3 and 19.6.
[doi:10.1201/9780367527709-19](https://doi.org/10.1201/9780367527709-19)

Pigoli, D., Aston, J. A. D., Ferraty, F., Mazumder, A., Richards, C. and
Hall, M. J. R. (2017). Estimation of temperature-dependent growth
profiles for the assessment of time of hatching in forensic entomology.
arXiv:1709.00623.
[doi:10.48550/arXiv.1709.00623](https://doi.org/10.48550/arXiv.1709.00623)

## See also

[`pmrrat()`](https://rootcoder007.github.io/crimlab/reference/pmrrat.md)

## Examples

``` r
adhpmi(rep(16, 240), ldt = 1, req = c(1800, 3600))$start
#> [1] 120 240
tg <- seq(0, 200, by = 10)
cv <- cbind(pmin(tg / 10, 15), pmin(tg / 5, 15))
set.seed(1)
r <- adhpmi(rep(c(12, 18), each = 40), method = "curve", curv = cv,
            tc = c(10, 20), tg = tg, y = rnorm(10, 9, 0.5))
r$start
#> [1] 56
```
