# Deterministic fluid queue: cumulative arrival and departure curves

The queue of a road incident, a checkpoint or a signal treated as a
fluid: arrivals at a piecewise-constant rate, served at a
piecewise-constant capacity; the cumulative arrival and departure curves
\\A(t)\\, \\D(t)\\, the total and mean delay, the longest queue and the
time the queue clears, exactly.

## Usage

``` r
fluidq(tb, lam, mu)

# S3 method for class 'fluidq'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- tb:

  The breakpoints: increasing finite numbers, at least two.

- lam:

  The arrival rate on each interval: `length(tb) - 1` numbers from 0
  (recycled).

- mu:

  The service capacity on each interval: numbers from 0 (recycled).

- x:

  A `fluidq` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), for
  `plot.fluidq()`.

- main:

  The title (default a description), for `plot.fluidq()`.

- col:

  Two colours: arrivals and departures. `NULL` (the default) takes them
  from `pal`.

- pal:

  A palette name for the colours, for `plot.fluidq()`. `NULL` (the
  default) is the session palette.

## Value

A list of class `fluidq`: `path`, a data frame of the vertices of the
curves (`t`, `a` = A, `d` = D, `q` = Q); `tot` the total delay; `mean`
the mean delay per arrival; `qmax` and `tmax` the longest queue and when
it is first reached; `clear` the clearance time; `qend` the queue at the
last breakpoint; `n` the arrivals.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
cumulative arrival curve \\A(t)\\ and departure curve \\D(t)\\ against
time with the queue between them shaded (the area is the total delay),
as in Shortle et al. (2018) Figures 8.8 and 8.9; it returns the path it
drew.

## Setting and notation

Breakpoints \\t_0 \< t_1 \< \dots \< t_m\\ (`tb`); on \\(t\_{j-1},
t_j\]\\ the arrival rate is \\\lambda_j\\ and the service capacity
\\\mu_j\\; the queue is empty at \\t_0\\. \\A(t) = \int\_{t_0}^t
\lambda\\, \\Q(t) = A(t) - D(t)\\.

## Estimator

The departure curve solves (Shortle et al. 2018, equations 8.31-8.32)
\$\$\frac{dD}{dt} = \mu(t) \textrm{ if } A(t) \> D(t), \qquad
\min(\lambda(t), \mu(t)) \textrm{ if } A(t) = D(t).\$\$ The total delay
is the area between the curves, \\T = \int Q(t)\\dt\\; the mean delay
per arrival \\T / A(t_m)\\; the longest queue \\\max_t Q(t)\\; the
clearance time the last time \\Q\\ returns to 0 (`NA` when it never
forms or has not cleared by \\t_m\\). Deterministic: no variance.

## Algorithm

\\Q\\ is piecewise linear: on each interval it moves at slope
\\\lambda_j - \mu_j\\ while positive (or while \\\lambda_j \> \mu_j\\)
and stays 0 otherwise; the time it reaches 0 inside an interval is
\\Q/(\mu_j - \lambda_j)\\. The area is summed by trapezoids over these
vertices, so the result is exact; \\O(m)\\.

## Assumptions

A deterministic fluid: random fluctuations are ignored, so the delay is
a first-order approximation that is good when the queue is long (heavy
congestion) and understates delay near capacity; first-in first-out, no
one leaves the queue.

## Relation to other software

Reproduces Shortle et al. (2018) Examples 8.5 (time-varying arrivals)
and 8.6 (a signal: capacity 0 on red).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 8.3 (deterministic fluid queues, Examples 8.5 and
8.6).

Daganzo, C. F. (1997). *Fundamentals of Transportation and Traffic
Operations*. Pergamon, Oxford.
[doi:10.1108/9780585475301](https://doi.org/10.1108/9780585475301)

## See also

[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md) for
the stochastic queue in steady state.

## Examples

``` r
# Example 8.5: a road of capacity 20 cars a minute and a rush hour
f <- fluidq(tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
f
#> fluidq: 1200 arrivals; total delay 9333.33, mean 7.778; longest queue 400 at 40; clears at 66.67
plot(f)

# Example 8.6: red 5, green 10, arrivals 5, discharge 10
fluidq(tb = c(0, 5, 15), lam = 5, mu = c(0, 10))
#> fluidq: 75 arrivals; total delay 125, mean 1.667; longest queue 25 at 5; clears at 10
```
