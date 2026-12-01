# The smoothers of the absolute value in distance smoothing

\\\|t\|\\, Pliner's smoother \\g\_\varepsilon(t)\\ and Huber's
\\h\_\varepsilon(t)\\, and \\h\_\gamma(t)\\ with \\\gamma =
.6922\varepsilon\\: the curves of Groenen, Heiser and Meulman (1999),
Figure 3 (computed in the core).

## Usage

``` r
smxcrv(eps = 1, gamma = 0.692258, n = 401, lim = 1.6)
```

## Arguments

- eps:

  \\\varepsilon \> 0\\ (default 1).

- gamma:

  The ratio \\\gamma/\varepsilon\\; .692258 by default, the minimiser of
  their eq. 6.

- n:

  Points on the curve (default 401).

- lim:

  The curves are drawn for \\\|t\| \le\\ `lim` \\\cdot \varepsilon\\
  (default 1.6).

## Value

A list of class `smxcrv`: `t`, `abs`, `g`, `h`, `hg` (\\h\_\gamma\\),
`eps` and `gamma` (\\\gamma\\ itself).

## Details

\$\$g\_\varepsilon(t) = \begin{cases} t^2(3\varepsilon - \|t\|)/(3
\varepsilon^2) + \varepsilon/3 & \|t\| \< \varepsilon \\ \|t\| &
\text{otherwise}\end{cases}, \qquad h\_\varepsilon(t) = \begin{cases}
t^2/(2\varepsilon) + \varepsilon/2 & \|t\| \< \varepsilon \\ \|t\| &
\text{otherwise}\end{cases}\$\$ (their eqs. 3 and 5). They choose
\\\gamma\\ to minimise \\\tau(\gamma) = \int_0^\varepsilon
(h\_\gamma(t) - g\_\varepsilon(t))^2 dt\\ (eq. 6), which gives \\\gamma
= .692258\varepsilon\\.

## References

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. Journal of Classification, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

## See also

[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md),
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)

## Examples

``` r
plot(smxcrv())
```
