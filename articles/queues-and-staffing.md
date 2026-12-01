# Queues, staffing and patrol allocation

How many call-takers, dispatchers and patrol officers a demand curve
needs: the queueing formulas of Shortle, Thompson, Gross and Harris
(2018, *Fundamentals of Queueing Theory*, 5th ed., Wiley), the
period-by-period staffing methods of Green, Kolesar and Soares (2001,
*Operations Research* 49(4), 549-564) and Green, Kolesar and Whitt
(2007, *Production and Operations Management* 16(1), 13-39), the
workload and relief-factor arithmetic of the Northwestern University
Traffic Institute’s *Police Allocation Manual* (1991) and the scheduling
plans described by Fritsch, Liederbach and Taylor (2009, *Police Patrol
Allocation and Deployment*).

## Erlang B, C and A (Shortle et al. chapter 3)

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md):
with arrival rate lambda, service rate mu and c servers, the offered
load is a = lambda / mu and the occupancy rho = a / c. Erlang B by the
recursion B(0) = 1, B(k) = a B(k - 1) / (k + a B(k - 1)); the
probability of waiting C = c B / (c - a (1 - B)); the mean wait Wq = C /
(c mu - lambda); the share answered within t, 1 - C exp(-(c mu - lambda)
t). With a mean patience the M/M/c+M (Erlang A) chain is solved instead.

``` r

# Shortle et al. Example 3.7: lambda = 6, mu = 3, c = 4
erlq(6, mu = 3, c = 4)$tab[, c("load", "pb", "pw", "lq")]
#>   load        pb       pw       lq
#> 1    2 0.0952381 0.173913 0.173913
# Example 3.3: lambda = 30 per hour, 5 minutes each, 3 staff
erlq(30, mu = 12, c = 3)$tab$pw
#> [1] 0.7022472
```

Reproduces Example 3.7 exactly (B = 2/21, C = 4/23, Lq = 4/23) and
Example 3.3 (P(wait) = 0.702).

``` r

lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
         85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
q <- erlq(lam, mu = 15, c = ceiling(lam / 15) + 2, t = 15 / 3600)
plot(q)
```

![](queues-and-staffing_files/figure-html/erlqday-1.png)

## Staff per period: SIPP and its lagged variants (Green, Kolesar and Soares 2001)

[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md):
in every period the smallest c meeting the target (share within t,
probability of waiting, mean wait or abandonment), each period treated
as a stationary queue (SIPP). `lag = "mean"` computes the period’s load
from the arrivals one mean service time earlier (lagged SIPP); `"max"`
and `"mix"` are the SIPP Max and SIPP Mix rules of Green, Kolesar and
Soares; `"inf"` the infinite-server offered load m(t) = E\[lambda(t -
S_e)\] E\[S\] of Green, Kolesar and Whitt. `tv = TRUE` evaluates the
chosen staffing on the time-varying queue (Runge-Kutta on the
birth-death equations) and reports the worst and average probability of
delay. `csr` is the square-root rule ceiling(a + beta sqrt(a)) with beta
solving alpha = \[1 + beta Phi(beta) / phi(beta)\]^-1 (Halfin and Whitt
1981).

``` r

# Shortle et al. Example 3.5: lambda = 200, mu = 1, P(delay) < 0.01
erlstf(200, mu = 1, tgt = 0.01, by = "pw")$tab[, c("c", "pw", "csr")]
#>     c          pw csr
#> 1 235 0.009619492 234
```

Reproduces Example 3.5: c = 235 exactly; the square-root rule gives
233.6, i.e. 234.

``` r

# a sinusoidal day as in Green, Kolesar and Soares: mean 40 per hour,
# relative amplitude 0.6, 30-minute calls, delay probability at most 0.2
h <- 0:23
lam <- 40 * (1 + 0.6 * sin(2 * pi * (h - 8) / 24))
s0 <- erlstf(lam, mu = 2, tgt = 0.2, by = "pw", tv = TRUE)
s1 <- erlstf(lam, mu = 2, tgt = 0.2, by = "pw", lag = "max", tv = TRUE)
rbind(SIPP = s0$tab$c, Max = s1$tab$c)
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10] [,11] [,12] [,13] [,14] [,15]
#> SIPP   14   12   12   12   14   16   19   22   26    29    32    35    37    38    39
#> Max    16   14   12   12   14   16   19   22   26    29    32    35    37    38    39
#>      [,16] [,17] [,18] [,19] [,20] [,21] [,22] [,23] [,24]
#> SIPP    38    37    35    32    29    26    22    19    16
#> Max     39    38    37    35    32    29    26    22    19
plot(s1)
```

![](queues-and-staffing_files/figure-html/sippday-1.png)

The figure type of Green, Kolesar and Soares (2001): arrival rate over
the cycle with the staffing step curve, and the achieved probability of
delay against the target. Not a reproduction of their numbers (their
cases need their parameter grid).

## Cyclic demand: the six figures of Green, Kolesar and Soares

Calls for service rise and fall over the day, and a planner staffs in
blocks (hours, half-hours, shifts). The usual method, SIPP, takes the
average call rate of each block and asks an Erlang C table how many
call-takers keep the chance of waiting under the target. Green, Kolesar
and Soares (2001) showed that this often fails: the queue lags behind
the calls, so the blocks just after a rise are short of staff.
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
staffs a cycle by SIPP and by their remedies (SIPP Max: the busiest
moment of the block; SIPP Mix; and the “lagged” forms that look one lag
earlier) and then computes, exactly, how the queue behaves over the day
with that staffing, as the paper did.

Their example (section 2.1): a centre open 24 hours, 4-minute calls
(`mu = 16` an hour), 256 calls an hour on average with a peak of 512 and
almost none at the trough (`ra = 1`), one-hour blocks, a target of 20
per cent delayed. Figure 1 shows the call rate and the SIPP staffing as
steps (right axis: call-takers on duty).

``` r

e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2,
            rules = c("savg", "smax"))
e
#> erlcyc: sinusoidal rate, mean 256, RA = 1, Mu = 16, Target = 0.2, PP = 1
#>                                SIPP Avg SIPP Max
#> Avg pD (time)                     0.176    0.080
#> Avg pD (arrivals)                 0.176    0.110
#> Max pD (record points)            0.464    0.180
#> Max pD (0.5 intervals)            0.382    0.174
#> Intervals above target               16        0
#> Intervals above 110% of target       12        0
#> Staff-hours                         496      532
plot(e, type = "rate", rule = "savg")
```

![](queues-and-staffing_files/figure-html/gks1-1.png)

Figure 2: the chance that a caller waits, minute by minute, under SIPP.
The day’s average meets the target (about 0.18), but it swings far above
it after each change of staff, in 16 of the 48 half-hours; staff-hours
496.

``` r

plot(e, rule = "savg")
```

![](queues-and-staffing_files/figure-html/gks2-1.png)

Figure 3: with SIPP Max (staff each block for its busiest moment) the
target holds all day, for 532 staff-hours instead of 496.

``` r

plot(e, rule = "smax")
```

![](queues-and-staffing_files/figure-html/gks3-1.png)

Figures 4 to 6 use a financial services call centre’s half-hourly call
volumes. The paper draws them but does not print them, so the curve
below is built to its description (low near 30 an hour at 1 a.m., a peak
near 2,100 at 8:30, a plateau near 1,900, a second peak at 1 p.m., a
smooth fall to midnight, a daily mean of 948); its numbers are not the
company’s. The half-hourly rates are joined by straight lines
(`interp = "linear"`; `"step"` would hold each constant for its
half-hour). Six-minute calls (`mu = 10`), one-hour blocks, target 0.2.
Figure 4: the half-hourly rates and the sinusoid nearest them.

``` r

t <- seq(0, 23.5, by = 0.5)
up <- 1 / (1 + exp(-(t - 6.2) / 0.55))
dn <- pmin(1, pmax(0, 1 - (t - 13.6) / 9.2))^1.4
g <- function(m) exp(-(t - m)^2 / 0.72)
f <- 30 + 1850 * up * dn + 250 * (g(8.5) + g(13))
lam <- f * 948 / mean(f)
fc <- erlcyc(lam = lam, interp = "linear", mu = 10, tgt = 0.2,
             rules = c("savg", "lmax"))
fc
#> erlcyc: step rate, mean 948, Mu = 10, Target = 0.2, PP = 1
#>                                SIPP Avg Lag Max
#> Avg pD (time)                     0.268   0.065
#> Avg pD (arrivals)                 0.291   0.075
#> Max pD (record points)            0.961   0.185
#> Max pD (0.5 intervals)            0.685   0.152
#> Intervals above target               23       0
#> Intervals above 110% of target       21       0
#> Staff-hours                        2510    2737
plot(fc, type = "rate")
```

![](queues-and-staffing_files/figure-html/gks4-1.png)

Figure 5: SIPP on that curve misses the target badly after the morning
rise and through the afternoon. Figure 6: Lag Max (staff each block for
the busiest moment one lag earlier) keeps under it, for about a tenth
more staff-hours (the paper: 9 per cent).

``` r

plot(fc, rule = "savg")
```

![](queues-and-staffing_files/figure-html/gks5-1.png)

``` r

plot(fc, rule = "lmax")
```

![](queues-and-staffing_files/figure-html/gks5-2.png)

The paper’s tables come from the same engine. `print(erlrel(...))` lays
out the count of half-hours above 110 per cent of the target (Tables 2,
6, 7; `what = "win"` gives Table 9’s best rule, `what = "meas"` Table
5); a small corner of their grid:

``` r

r <- erlrel(mu = c(2, 8), rho = c(2, 8), ra = 1, plen = 2, tgt = 0.2,
            rules = "savg", nrec = 96)
print(r, what = "n110")
#> Intervals above 110% of target, savg 
#>                   rho 2 mu 2 rho 2 mu 8 rho 8 mu 2 rho 8 mu 8
#> RA 1, PP 2, T 0.2 5          3          16         14
```

[`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md)
gives the infinite-server load behind the lag (the delay L =
\arctan(\omega/\mu)/\omega of the peak and the damping of the swing),
and
[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md)
staffs every few minutes by the iterative staffing algorithm of Green,
Kolesar and Whitt (2007), here with callers who hang up after 30 seconds
on average.

``` r

erlinf(lbar = 256, ra = 1, mu = 16)
#> erlinf: mean load 16, peak 31.99786 at 6.062494, lag 0.06249442, damping 0.9998662
s <- erlisa(lbar = 256, ra = 1, mu = 16, tgt = 0.2, pat = 0.5 / 60,
            nrec = 96)
s
#> erlisa: 15 iterations; 448.75 staff-hours; P(delay) mean 0.141, largest 0.199; target 0.2
plot(s)
```

![](queues-and-staffing_files/figure-html/gks7-1.png)

Reading the results: the paper’s printed staff-hours for SIPP Avg and
Lag Avg are reproduced exactly; SIPP Max and Lag Max within two
staff-hours (their maximum appears to be taken over 5-minute points, the
default `mx = "grid"`); the probabilities of delay agree to about 0.01
for the averages and to a few hundredths for the maxima (their solver is
not described in the paper).

## Priorities (Shortle et al. section 4.4)

[`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md):
non-preemptive priority classes in an M/M/c queue; class k waits Wq_k =
C / (c mu) / \[(1 - sigma\_{k-1})(1 - sigma_k)\], sigma_k the load of
classes 1..k over c mu.

``` r

erlpri(c(emergency = 2, urgent = 5, routine = 8), mu = 1.5, c = 12)
#> erlpri: non-preemptive priority, P(wait) = 0.4494; first-come first-served wait 0.1498
#>        cls lam    sig      wq
#>  emergency   2 0.1111 0.02809
#>     urgent   5 0.3889 0.04596
#>    routine   8 0.8333 0.24512
```

## Workload, relief factor and officers (Police Allocation Manual; Fritsch et al. chapter 3)

[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md):
obligated hours = calls x (1 + backup share) x hours per call; officers
on duty = hours / hours in the period, divided by the share of time the
obligated work may take, times the shift-relief factor.
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md):
the relief factor 365 L / (365 L - T) for shifts of L hours and T hours
off per officer per year.

``` r

srfac(c(8, 10, 12), c(1222.5, 1950.5, 2704))
#> srfac: shift-relief factor (Wilson and Weiss), 365 days a year
#>  len  off need avail   srf  nper  nall
#>    8 1222 2920  1698 1.720 5.161 5.161
#>   10 1950 3650  1700 2.148 5.154 5.154
#>   12 2704 4380  1676 2.613 5.227 5.227
ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365,
       share = 0.25, srf = 1.8)
#> ptstaf: patrol officers from workload; 30 to assign over 3 periods
#>    per work   busy  duty   asgn nint
#>    one 3673 1.2579 5.032  9.057   10
#>    two 5280 1.8082 7.233 13.019   14
#>  three 2124 0.7274 2.910  5.237    6
```

## Shifts and rotations (Fritsch et al. chapter 5)

[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md):
the fewest shifts of one length covering an hourly staffing curve on a
cyclic day, found exactly (difference constraints by Bellman-Ford and
bisection on the total).
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md):
officers on duty by hour over a squad rotation (e.g. the Pitman 2-2-3
pattern) and the average weekly hours.

``` r

d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
       11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
s <- shmin(d, len = 8)
s$tot
#> [1] 27
plot(s)
```

![](queues-and-staffing_files/figure-html/shifts-1.png)

``` r

r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
            off = c(0, 7, 0, 7))
r$wkh
#> [1] 42
plot(r)
```

![](queues-and-staffing_files/figure-html/shifts-2.png)

## Demand by hour of the week

[`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md):
counts by hour of the week over complete weeks, the mean per hour with
an exact Poisson interval.

``` r

set.seed(1)
t0 <- as.POSIXct("2026-01-05", tz = "UTC")
tt <- t0 + sort(runif(2000, 0, 8 * 7 * 86400))
p <- howprf(tt)
plot(p)
```

![](queues-and-staffing_files/figure-html/how-1.png)

## Patrol units as a hypercube queue (Fritsch et al. chapter 3)

[`hypq()`](https://rootcoder007.github.io/crimlab/reference/hypq.md):
Larson’s hypercube model of distinct patrol units with dispatch
preferences by atom: the probability of every busy/free state, each
unit’s workload and who answers each atom’s calls.

``` r

pref <- rbind(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1), c(1, 3, 2))
h <- hypq(lam = c(0.6, 0.4, 0.5, 0.3), pref = pref, mu = 1)
h
#> hypq: 3 units, rho 0.6; P(all busy) 0.1802671
#> workloads: 0.5340143 0.4792868 0.4622182
plot(h)
```

![](queues-and-staffing_files/figure-html/hyp-1.png)

## When calls are not exponential

Erlang C and A, and every staffing rule above, assume exponential call
lengths and patience. Real call lengths are usually more variable (a few
long incidents) or less (scripted calls).
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
simulates the queue with any of eight laws for service and patience and
gives every measure with a confidence interval over independent
replications.

First, the same mean with different variability. With one server the
Pollaczek-Khinchine line is exact, and the simulation sits on it:

``` r

v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cyc = 500, plen = 500,
           nrec = 50, nrep = 10, cv2 = c(0, 0.5, 1, 2, 4))
v
#> qdesv: gamma service of mean 1, 10 replications; 95% t intervals
#>  cv2                      pd                        wq      pk
#>  0.0 0.7936 [0.7675, 0.8197]   1.9101 [1.6814, 2.1389]  2.0000
#>  0.5 0.8075 [0.7730, 0.8419]   2.9817 [1.9349, 4.0285]  3.0000
#>  1.0 0.8004 [0.7626, 0.8381]   3.4167 [2.0770, 4.7564]  4.0000
#>  2.0 0.7951 [0.7623, 0.8279]   5.8345 [4.3966, 7.2725]  6.0000
#>  4.0 0.8153 [0.7756, 0.8550] 11.0570 [7.1202, 14.9938] 10.0000
plot(v)
```

![](queues-and-staffing_files/figure-html/qdesv-1.png)

At the same mean, calls with squared coefficient of variation 4 wait 2.5
times as long as exponential ones. A planner who staffs by Erlang C
assumes 1.

Second, a day. Staff by the SIPP rule (Erlang C per hour), then check
that staffing when call lengths are lognormal with `cv2 = 2`:

``` r

e <- erlcyc(lbar = 40, ra = 0.6, mu = 2, tgt = 0.2, rules = "savg",
            nrec = 96, nint = 48, eval = "sim",
            svc = list(d = "lnorm", cv2 = 2), nrep = 10)
e$tab[, c("rule", "avg", "pmax")]
#>   rule       avg      pmax
#> 1 savg 0.1921164 0.4625402
e$sim[, c("rule", "pd", "pdlo", "pdhi", "wq", "wqlo", "wqhi")]
#>   rule        pd      pdlo      pdhi         wq        wqlo       wqhi
#> 1 savg 0.1417481 0.1103685 0.1731277 0.01936011 0.007210484 0.03150973
```

`tab` is the exponential model’s verdict; `sim` is what the staffing
does with the variable calls. If they differ, let the iterative staffing
algorithm choose the staffing for the real law:

``` r

s <- erlisa(lbar = 40, ra = 0.6, mu = 2, tgt = 0.2, nrec = 96, nint = 48,
            eval = "sim", svc = list(d = "lnorm", cv2 = 2), nrep = 10)
c(iterations = s$it, staffhours = s$shrs, mean = s$avg, lo = s$avglo,
  hi = s$avghi)
#>  iterations  staffhours        mean          lo          hi 
#>   6.0000000 594.0000000   0.1723958   0.1309273   0.2138643
plot(s)
```

![](queues-and-staffing_files/figure-html/isasim-1.png)

The delay probability now holds near the target over the whole day, with
its band from the replications. With exponential laws the simulated
algorithm and the exact one agree within that band, which the package
tests check;
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
with `rel = "pre"` also draws the exact curve over the simulated one:

``` r

q <- qdes(lbar = 40, ra = 0.6, mu = 2, s = s$per$cp, nrec = 96,
          rel = "pre", nrep = 10)
plot(q, tgt = 0.2)
```

![](queues-and-staffing_files/figure-html/qdesplot-1.png)
