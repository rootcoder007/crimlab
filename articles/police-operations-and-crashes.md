# Police operations, traffic and crash models

Operations and traffic data of a police service, road safety screening
and the models of crash counts and severity.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Police operations and traffic

### Queue measures of call-taking and dispatch: Erlang B, C and A

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md):
How long callers wait, and how many are answered within a target time,
when calls arrive at random at a rate `lam` and `c` call-takers (or
patrol units) each serve them at a rate `mu`: the measures of the M/M/c
queue (Erlang C), of the loss system with no queue (Erlang B), and with
`pat` of the queue whose callers hang up after an exponential patience
(Erlang A, M/M/c+M). Every argument may be a vector, one value per
period (the 168 hours of a week, say), recycled to a common length; each
period is computed as a queue in steady state.

``` r

# calls per hour over a day, 4-minute calls (15 per hour per call-taker)
lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
         85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
q <- erlq(lam, mu = 15, c = ceiling(lam / 15) + 2, t = 15 / 3600)
q
#> erlq: Erlang C, 24 periods; service level within t = 0.004166667
#>  per lam mu c   load    occ      pb      pw        wq       lq     sl pab
#>    1  20 15 4 1.3333 0.3333 0.03513 0.05178 0.0012945 0.025890 0.9562   0
#>    2  15 15 3 1.0000 0.3333 0.06250 0.09091 0.0030303 0.045455 0.9198   0
#>    3  12 15 3 0.8000 0.2667 0.03869 0.05203 0.0015767 0.018921 0.9547   0
#>    4  10 15 3 0.6667 0.2222 0.02548 0.03252 0.0009292 0.009292 0.9719   0
#>    5  12 15 3 0.8000 0.2667 0.03869 0.05203 0.0015767 0.018921 0.9547   0
#>    6  20 15 4 1.3333 0.3333 0.03513 0.05178 0.0012945 0.025890 0.9562   0
#>    7  40 15 5 2.6667 0.5333 0.08255 0.16164 0.0046182 0.184726 0.8603   0
#>    8  60 15 6 4.0000 0.6667 0.11716 0.28476 0.0094920 0.569522 0.7487   0
#>    9  70 15 7 4.6667 0.6667 0.10003 0.25006 0.0071446 0.500119 0.7839   0
#>   10  75 15 7 5.0000 0.7143 0.12052 0.32415 0.0108050 0.810375 0.7139   0
#>   11  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   12  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   13  85 15 8 5.6667 0.7083 0.10370 0.28401 0.0081147 0.689746 0.7545   0
#>   14  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   15  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   16  85 15 8 5.6667 0.7083 0.10370 0.28401 0.0081147 0.689746 0.7545   0
#>   17  90 15 8 6.0000 0.7500 0.12188 0.35698 0.0118994 1.070943 0.6850   0
#>   18  95 15 9 6.3333 0.7037 0.09003 0.25034 0.0062584 0.594550 0.7881   0
#>   19  90 15 8 6.0000 0.7500 0.12188 0.35698 0.0118994 1.070943 0.6850   0
#>   20  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   21  70 15 7 4.6667 0.6667 0.10003 0.25006 0.0071446 0.500119 0.7839   0
#>   22  55 15 6 3.6667 0.6111 0.09367 0.20995 0.0059986 0.329923 0.8185   0
#>   23  40 15 5 2.6667 0.5333 0.08255 0.16164 0.0046182 0.184726 0.8603   0
#>   24  30 15 4 2.0000 0.5000 0.09524 0.17391 0.0057971 0.173913 0.8465   0
# with callers who hang up after 2 minutes on average
erlq(80, mu = 15, c = 6, t = 15 / 3600, pat = 2 / 60)$tab
#>   per lam mu c     load       occ        pb        pw          wq        lq        sl
#> 1   1  80 15 6 5.333333 0.8888889 0.2167416 0.3856529 0.004768143 0.3814514 0.6726913
#>         pab
#> 1 0.1430443
```

``` r

plot(q)
```

![](police-operations-and-crashes_files/figure-html/erlq-plot-1.png)

### Staffing rules for cyclic demand compared on the time-varying queue

[`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md):
Staffs a cycle of periods by each of the period-by-period rules of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
(plain SIPP and its lagged variants) to a target probability of delay,
evaluates each staffing on the queue whose arrival rate moves from
period to period, and tabulates what Green, Kolesar and Soares (2001)
tabulate: the staff-hours each rule uses, the periods in which the
probability of delay exceeds 110 per cent of the target at some time,
and the largest and mean probability of delay over the cycle.

``` r

lam <- 6 + 4 * sin(2 * pi * (0:23) / 24)
r <- erlcmp(lam, mu = 1, tgt = 0.2, rules = c("none", "mean", "inf"),
            nstep = 10)
r$tab
#>   rule shrs nover     pdmax     pdavg
#> 1 none  226     9 0.3936983 0.1700858
#> 2 mean  226     3 0.2395086 0.1458137
#> 3  inf  225     3 0.2417821 0.1470770
op <- par(no.readonly = TRUE)
plot(r)
```

![](police-operations-and-crashes_files/figure-html/erlcmp-1.png)

``` r

par(op)
```

``` r

plot(r)
```

![](police-operations-and-crashes_files/figure-html/erlcmp-plot-1.png)

### Staffing for cyclic demand: SIPP and its variants, evaluated exactly

[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md):
Staffs each planning period of a daily (or any) cycle by the stationary
independent period-by-period rules of Green, Kolesar and Soares (2001),
SIPP Avg, SIPP Max and SIPP Mix and their lagged forms, and by the
simple peak hour (SPHA) and modified offered load (MOL) rules of Green,
Kolesar and Whitt (2007), for an arrival rate that changes within the
periods (a sinusoid, or steps on a grid finer than the periods), and
computes what each staffing achieves on the time-varying queue: the
probability of delay over the cycle, the paper’s reliability measures
and the staff-hours.

``` r

# the paper's example: 4-minute calls, 256 an hour on average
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
op <- par(no.readonly = TRUE)
plot(e, type = "rate")
```

![](police-operations-and-crashes_files/figure-html/erlcyc-1.png)

``` r

plot(e, rule = "savg")
```

![](police-operations-and-crashes_files/figure-html/erlcyc-2.png)

``` r

par(op)
```

``` r

plot(e)
```

![](police-operations-and-crashes_files/figure-html/erlcyc-plot-1.png)

### The infinite-server offered load of a periodic arrival rate

[`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md):
The mean number m(t) of busy servers of the Mt/M/infinity queue in its
periodic regime, exactly: for the sinusoid in closed form, with its lag
and damping, and for a step rate cell by cell; beside the pointwise
stationary load lam(t) / mu and the lagged one lam(t - 1 / mu) / mu
(Green, Kolesar and Whitt 2007, figures 4 and 5).

``` r

# the 2007 paper's figure 5: mean service 30 minutes, a half cycle a day
i <- erlinf(lbar = 10 / 3 * 60, ra = 0.5, mu = 2, cyc = 48)
c(lag = i$lag, damp = i$damp)
#>       lag      damp 
#> 0.4992879 0.9978650
plot(i)
```

![](police-operations-and-crashes_files/figure-html/erlinf-1.png)

``` r

plot(i)
```

![](police-operations-and-crashes_files/figure-html/erlinf-plot-1.png)

### Reliability of the staffing rules over a grid of cyclic scenarios

[`erlrel()`](https://rootcoder007.github.io/crimlab/reference/erlrel.md):
The experiment of Green, Kolesar and Soares (2001): every scenario of a
grid of relative amplitudes, planning periods, targets, sizes rho and
service rates (the sinusoid of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
with lbar = rho mu) staffed by each rule and evaluated exactly; printed
in the layouts of the paper’s tables.

``` r

r <- erlrel(mu = c(2, 4), rho = 2, ra = c(0.5, 1), plen = 2,
            tgt = 0.2, rules = "savg")
print(r, what = "n110")
#> Intervals above 110% of target, savg 
#>                     rho 2 mu 2 rho 2 mu 4
#> RA 0.5, PP 2, T 0.2 1          0         
#> RA 1, PP 2, T 0.2   5          4
summary(r)$main
#>   rule  par val n nun pct
#> 1 savg   ra 0.5 2   1  50
#> 2 savg   ra 1.0 2   2 100
#> 3 savg plen 2.0 4   3  75
#> 4 savg  tgt 0.2 4   3  75
#> 5 savg  rho 2.0 4   3  75
#> 6 savg   mu 2.0 2   2 100
#> 7 savg   mu 4.0 2   1  50
```

### Iterative staffing for a time-varying queue, evaluated exactly

[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md):
The iterative staffing algorithm (ISA) of Feldman, Mandelbaum, Massey
and Whitt (2008) as Green, Kolesar and Whitt (2007, section 4.4) state
it, for the Mt/M/st+M queue (without `pat`, Mt/M/st), with the exact
distribution of the number in system from the Kolmogorov equations of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
in place of the simulation the algorithm was proposed with (the papers
allow any evaluation of the distribution; for this Markov model the
exact one removes the estimation error).

``` r

s <- erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 0.5,
            nrec = 96, nint = 48)
c(it = s$it, staffhours = s$shrs, worst = s$pmax)
#>          it  staffhours       worst 
#>   2.0000000 323.5000000   0.1984766
plot(s)
```

![](police-operations-and-crashes_files/figure-html/erlisa-1.png)

``` r

plot(s)
```

![](police-operations-and-crashes_files/figure-html/erlisa-plot-1.png)

### Simulation of a time-varying many-server queue

[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md): A
discrete-event simulation of the Gt/GI/st + GI queue in its periodic
regime: calls arriving as a non-homogeneous Poisson process with a rate
repeating every cycle, service and patience times of general laws, a
staffing that changes on equal cells of the cycle, first come first
served, a finite or unlimited waiting room. Independent replications
give each measure per planning period and over the cycle with a
confidence interval, and the delay probability over the cycle as a curve
with its band. With exponential service and patience the exact curve of
the Markov model
([`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md))
is given beside the simulated one.

``` r

# 20 calls an hour on average, 30-minute calls, lognormal with cv2 2
q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
          svc = list(d = "lnorm", cv2 = 2), nrep = 5, nrec = 96)
q
#> qdes: service lnorm (mean 0.5, cv2 2), patience none; 5 replications of 3 cycles (1 discarded), rule exh
#>   P(delay)        0.3882 [0.1828, 0.5936]
#>   mean wait       0.1240 [-0.0283, 0.2763]
#>   service level   0.6118 [0.4064, 0.8172]
#>   abandoned       0.0000 [0.0000, 0.0000]
#>   blocked         0.0000 [0.0000, 0.0000]
#>   occupancy       0.7680 [0.6725, 0.8635]
#>   mean in system  12.9186 [8.8426, 16.9946]
#>   (95% t intervals over replications)
head(q$per[, c("per", "pd", "pdlo", "pdhi", "wq")])
#>   per         pd        pdlo       pdhi          wq
#> 1   1 0.03389356 -0.01376969 0.08155681 0.001561679
#> 2   2 0.13849817 -0.06167998 0.33867632 0.008054433
#> 3   3 0.20434193 -0.14658396 0.55526782 0.025980760
#> 4   4 0.35568701 -0.06992407 0.78129809 0.051352691
#> 5   5 0.49156648  0.23528338 0.74784957 0.120894197
#> 6   6 0.57952850  0.28522929 0.87382771 0.211129099
```

``` r

plot(q)
```

![](police-operations-and-crashes_files/figure-html/qdes-plot-1.png)

### Why service-time variability matters: one queue, several cv2

[`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md):
The queue of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
simulated once for each squared coefficient of variation cS2 in `cv2`,
the service mean held at 1 / mu: the measures over the cycle with their
intervals, and for one server with a constant rate and no abandonment
the exact Pollaczek-Khinchine mean wait beside them.

``` r

v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cyc = 500, nrec = 50,
           plen = 500, nrep = 5, cv2 = c(0, 1, 4))
v$tab[, c("cv2", "wq", "wqlo", "wqhi", "pk")]
#>   cv2        wq      wqlo      wqhi pk
#> 1   0  1.873513 1.4500283  2.296997  2
#> 2   1  3.643136 0.3498343  6.936438  4
#> 3   4 11.158849 2.6186699 19.699028 10
```

``` r

plot(v)
```

![](police-operations-and-crashes_files/figure-html/qdesv-plot-1.png)

### Plots of the queue simulations

[`?qdesp`](https://rootcoder007.github.io/crimlab/reference/qdesp.md):
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md) and
[`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md),
drawn with the package’s own plotting layer (the command line and Python
draw the same through `plotsvg`).

``` r

q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
          nrep = 5, nrec = 96, rel = "pre")
plot(q, tgt = 0.2)
```

![](police-operations-and-crashes_files/figure-html/qdesp-1.png)

``` r

plot(q)
```

![](police-operations-and-crashes_files/figure-html/qdesp-plot-1.png)

### Staff each period needs: period-by-period Erlang staffing

[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md):
The fewest call-takers (or units) in each period for the queue to meet a
target: a share of calls answered within `t` (`by = "sl"`, the form of
the 9-1-1 answering standard), a probability of waiting, a mean wait, or
with `pat` a share of callers who hang up. Each period is staffed as if
its load lasted (the stationary independent period-by-period method,
SIPP), beside the square-root staffing rule.

``` r

lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
         85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
# 90 per cent of calls answered within 15 seconds, 4-minute calls
s <- erlstf(lam, mu = 15, tgt = 0.9, t = 15 / 3600)
s$tab$c
#>  [1]  4  3  3  3  3  4  6  8  8  9  9  9 10  9  9 10 10 11 10  9  8  7  6  5
erlstf(80, mu = 15, tgt = 0.2, by = "pw")$tab[, c("c", "pw", "csr")]
#>   c        pw csr
#> 1 9 0.1115625   8
```

``` r

plot(s)
```

![](police-operations-and-crashes_files/figure-html/erlstf-plot-1.png)

### Shift-relief factor: officers to assign for each one on duty

[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md):
How many officers a post needs on the roster so that one is working it
every day, once days off, leave, training, court and sickness are taken
out: the shift-relief factor of Wilson and Weiss (2014) from the hours
off per officer, or that of the Police Allocation Manual (Stenzel 1993)
from the paid week less benefit and temporary-assignment hours; with the
officers a post needs to be covered around the clock and, given a wage,
what a shortfall of hours costs at overtime and at straight time.

``` r

# the three schemes of Wilson and Weiss (2014), tables 3.5 to 3.7
srfac(c(8, 10, 12), c(1222.5, 1950.5, 2704))
#> srfac: shift-relief factor (Wilson and Weiss), 365 days a year
#>  len  off need avail   srf  nper  nall
#>    8 1222 2920  1698 1.720 5.161 5.161
#>   10 1950 3650  1700 2.148 5.154 5.154
#>   12 2704 4380  1676 2.613 5.227 5.227
# the Police Allocation Manual's worksheet 8.2, and the cost of
# 2,000 hours of shortfall at $50 an hour
srfac(8, 275.2 + 138.7, aww = 40, wage = 50, short = 2000)$tab
#>   len   off need    avail      srf     nper     nall     ot    st      fte
#> 1   8 413.9 2920 1671.814 1.746605 5.239816 5.239816 150000 1e+05 1.196305
```

### Patrol officers from workload: the performance-based staffing model

[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md):
Officers each period (shift, hour of the week) needs for its calls for
service, once a share of their time is kept for patrol, self-initiated
and administrative work, and once absences are allowed for: the workload
model of Wilson and Weiss (2014). The same arithmetic gives the ICMA
saturation index and its “Rule of 60” staffing (McCabe), and the Police
Allocation Manual’s officers for obligated time (Stenzel 1993).

``` r

# Delaware, Ohio: hours on calls by shift over a year (tables 3.10-3.12)
ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365,
       share = 0.25, srf = 1.8)
#> ptstaf: patrol officers from workload; 30 to assign over 3 periods
#>    per work   busy  duty   asgn nint
#>    one 3673 1.2579 5.032  9.057   10
#>    two 5280 1.8082 7.233 13.019   14
#>  three 2124 0.7274 2.910  5.237    6
# an hour with 7.52 officer-hours of workload, the Rule of 60
ptstaf(7.52, 1, plen = 1, days = 1, share = 0.6, srf = 1 / 0.75,
       on = 10)$tab
#>   per work busy     duty     asgn nint on    si
#> 1   1 7.52 7.52 12.53333 16.71111   17 10 0.752
```

### Fewest shifts that cover an hourly staffing curve

[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md):
The least number of shifts of one length, and when each starts, so that
every hour of a daily or weekly cycle has at least the officers (or
call-takers) it needs on duty, e.g. the numbers
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
or
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
give by hour. The cycle wraps: a shift that starts at 22:00 covers the
first hours of the next day. The answer is an exact optimum for this
class of problems.

``` r

d <- c(6, 5, 5, 4, 4, 4, 5, 7, 9, 10, 10, 10,
       11, 11, 10, 10, 11, 12, 12, 12, 11, 10, 9, 7)
s <- shmin(d, len = 8)
s$tot
#> [1] 27
s$x[s$x > 0]
#>  0  5  6  7  8 12 13 14 15 16 17 
#>  5  1  2  2  5  1  1  1  2  6  1
# starts only at 06:00, 14:00 and 22:00 (three fixed shifts)
shmin(d, 8, start = c(6, 14, 22))$x[c("6", "14", "22")]
#>  6 14 22 
#> 11 12  9
```

``` r

plot(s)
```

![](police-operations-and-crashes_files/figure-html/shmin-plot-1.png)

### Cover produced by a shift rotation

[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md):
The officers on duty in every hour when squads work a rotation of days
on and off, given as the runs of days on and off
(`runs = c(2, 2, 3, 2, 2, 3)`) or one 0/1 value per day of the cycle:
the cover by hour of day and of week over a whole number of cycles, the
hours each officer works a week on average, the squads a pattern needs
for round-the-clock cover, and against a required number on duty, the
staff-hours short and in surplus.

``` r

# the 14-day 2-2-3 rotation, 12-hour shifts: two day and two night squads
r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
            off = c(0, 7, 0, 7))
range(r$cov)
#> [1] 1 1
r$wkh
#> [1] 42
# five on, two off, 8-hour shifts, five squads staggered by a day
rotcov(runs = c(5, 2), len = 8, start = 8, off = 0:4, size = 2,
       need = 8)$hod
#>    hour min     mean max
#> 1     0   0 0.000000   0
#> 2     1   0 0.000000   0
#> 3     2   0 0.000000   0
#> 4     3   0 0.000000   0
#> 5     4   0 0.000000   0
#> 6     5   0 0.000000   0
#> 7     6   0 0.000000   0
#> 8     7   0 0.000000   0
#> 9     8   6 7.142857  10
#> 10    9   6 7.142857  10
#> 11   10   6 7.142857  10
#> 12   11   6 7.142857  10
#> 13   12   6 7.142857  10
#> 14   13   6 7.142857  10
#> 15   14   6 7.142857  10
#> 16   15   6 7.142857  10
#> 17   16   0 0.000000   0
#> 18   17   0 0.000000   0
#> 19   18   0 0.000000   0
#> 20   19   0 0.000000   0
#> 21   20   0 0.000000   0
#> 22   21   0 0.000000   0
#> 23   22   0 0.000000   0
#> 24   23   0 0.000000   0
```

``` r

plot(r)
```

![](police-operations-and-crashes_files/figure-html/rotcov-plot-1.png)

### Demand by hour of the week

[`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md):
The mean number of calls (incidents, arrests, stops) in each of the 168
hours of the week, Monday 00:00 first, with an exact Poisson interval,
each hour’s share of the week and its ratio to the average hour: the
profile from which shifts and dispatch staffing are planned
([`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)).

``` r

set.seed(1)
t0 <- as.POSIXct("2026-01-05", tz = "UTC") # a Monday
tt <- t0 + sort(runif(2000, 0, 8 * 7 * 86400))
p <- howprf(tt)
head(p$tab)
#>   how day hour  n expo  mean        lo       hi  share ratio
#> 1   0 Mon    0 12    8 1.500 0.7750719 2.620198 0.0060 1.008
#> 2   1 Mon    1  9    8 1.125 0.5144216 2.135600 0.0045 0.756
#> 3   2 Mon    2 21    8 2.625 1.6249164 4.012591 0.0105 1.764
#> 4   3 Mon    3  7    8 0.875 0.3517954 1.802834 0.0035 0.588
#> 5   4 Mon    4 15    8 1.875 1.0494233 3.092527 0.0075 1.260
#> 6   5 Mon    5 15    8 1.875 1.0494233 3.092527 0.0075 1.260
p$weeks
#> [1] 8
# the busiest hours of the week
p$tab[order(-p$tab$mean)[1:5], c("day", "hour", "mean", "lo", "hi")]
#>     day hour  mean       lo       hi
#> 133 Sat   12 2.875 1.822503 4.313912
#> 11  Mon   10 2.750 1.723410 4.163533
#> 3   Mon    2 2.625 1.624916 4.012591
#> 37  Tue   12 2.625 1.624916 4.012591
#> 155 Sun   10 2.625 1.624916 4.012591
```

``` r

plot(p)
```

![](police-operations-and-crashes_files/figure-html/howprf-plot-1.png)

### Response-time percentiles and the share within a target

[`rtpct()`](https://rootcoder007.github.io/crimlab/reference/rtpct.md):
Percentiles of response times (or of any durations: call answering,
travel, time to clear) by group, each with a distribution-free
confidence interval from order statistics, and the share of responses
within a target time with its exact interval: “the 90th percentile of
priority-1 response is 7.4 minutes (6.9 to 8.1)”, “82 per cent within 7
minutes”.

``` r

set.seed(2)
rt <- rgamma(400, shape = 4, rate = 0.6)
pr <- sample(c("P1", "P2"), 400, replace = TRUE)
rtpct(rt, p = c(0.5, 0.9), tgt = 7, grp = pr)
#> rtpct: percentiles with distribution-free 95% intervals (type 7)
#>  grp   p   n      q     lo     hi   l   u  cover
#>   P1 0.5 202  6.462  5.842  6.889  87 116 0.9590
#>   P1 0.9 202 12.219 11.067 13.542 173 191 0.9664
#>   P2 0.5 198  5.890  5.515  6.599  85 114 0.9610
#>   P2 0.9 198 11.446 10.686 12.880 170 187 0.9573
#> within 7:
#>  grp   n   k  share     lo     hi
#>   P1 202 118 0.5842 0.5129 0.6529
#>   P2 198 119 0.6010 0.5292 0.6698
```

### Holt-Winters forecasts of calls and incidents, with intervals

[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md):
Exponential smoothing of a seasonal count series (calls per hour with a
daily or weekly cycle, incidents per week with a yearly one) by the
additive or multiplicative Holt-Winters method, with its smoothing
parameters fixed or chosen to minimise the one-step squared error, and
forecasts with prediction intervals. The recursion, its start values and
the intervals are those of
[`stats::HoltWinters()`](https://rdrr.io/r/stats/HoltWinters.html) and
its `predict` method; the parameters are searched by a Nelder-Mead
simplex that this package runs the same way in every language.

``` r

set.seed(4)
hr <- 1:(24 * 21)
y <- 30 + 12 * sin(2 * pi * hr / 24) + rnorm(length(hr), 0, 3)
f <- hwfc(y, per = 24, h = 24)
f$par
#>      alpha       beta      gamma 
#> 0.02484778 0.04136519 0.13851580
head(f$fc)
#>   h      fit       lo       hi
#> 1 1 31.21591 24.93991 37.49191
#> 2 2 34.82231 28.54421 41.10042
#> 3 3 37.14227 30.86190 43.42264
#> 4 4 39.07662 32.79380 45.35944
#> 5 5 39.91129 33.62584 46.19673
#> 6 6 41.03330 34.74504 47.32156
```

``` r

plot(f)
```

![](police-operations-and-crashes_files/figure-html/hwfc-plot-1.png)

### Accuracy of forecasts: errors, scaled errors, intervals and quantiles

[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md):
How good a forecast of calls, incidents or traffic was once the actual
values are in: mean error (bias), mean absolute and root mean squared
error, the mean absolute percentage error, the mean absolute scaled
error against the seasonal naive forecast of the training series, the
coverage and interval score of prediction intervals, and the pinball
loss of quantile forecasts.

``` r

set.seed(6)
x <- 50 + 10 * sin(2 * pi * (1:96) / 24) + rnorm(96, 0, 3)
y <- x[73:96]
f <- x[49:72] # last day's values as the forecast
fcacc(y, f, ins = x[1:72], per = 24, lo = f - 6, hi = f + 6)
#> fcacc: accuracy of 24 forecasts
#>   n    me   mae  rmse  mape nzero  mase
#>  24 1.066 3.587 4.649 7.339     0 1.299
#>  level cover width score
#>   0.95 0.875    12 27.09
```

### Rolling-origin backtest of demand forecasts

[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md):
How well simple forecasting methods would have done on a series of
calls, incidents or traffic counts: from each of a sequence of forecast
origins, forecasts 1 to `h` steps ahead are made from the data up to the
origin and scored against what followed, by method and horizon. The
methods are the benchmarks any operational forecast should beat: the
naive and seasonal naive forecasts, the seasonal mean, the drift and the
additive Holt-Winters forecast of
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md).

``` r

set.seed(7)
y <- 50 + 10 * sin(2 * pi * (1:120) / 12) + rnorm(120, 0, 3)
b <- fcroll(y, per = 12, h = 6, mthd = c("naive", "snaive", "smean"))
b$all
#>     mthd  h   n         me      mae      rmse     mase
#> 1  naive NA 627 -0.4768205 8.905383 10.799575 7.343517
#> 2 snaive NA 627 -0.1039597 2.863343  3.723220 2.766343
#> 3  smean NA 627 -0.4675132 2.575942  3.221007 2.664149
```

``` r

plot(b)
```

![](police-operations-and-crashes_files/figure-html/fcroll-plot-1.png)

### Named settings of the operations functions: shipped and the user’s own

[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md):
Lists the named settings (“presets”) that
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
and
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
accept through their `pre` argument, with the values each sets and its
source, and checks a user’s file of settings. Every setting is only a
shorthand: the same call with the values given as arguments gives the
same result, and an argument given in the call always overrides the
preset’s value.

``` r

opspre("srfac")
#>   preset generic arg  value
#> 1    ww8   srfac len      8
#> 2    ww8   srfac off 1222.5
#> 3   ww10   srfac len     10
#> 4   ww10   srfac off 1950.5
#> 5   ww12   srfac len     12
#> 6   ww12   srfac off   2704
#> 7  pam93   srfac len      8
#> 8  pam93   srfac aww     40
#> 9  pam93   srfac off  413.9
#>                                                            note
#> 1                                     five 8-hour shifts weekly
#> 2       hours off per officer a year, regular days off included
#> 3                                    four 10-hour shifts weekly
#> 4       hours off per officer a year, regular days off included
#> 5                         12-hour shifts, 7 days off in each 14
#> 6       hours off per officer a year, regular days off included
#> 7                                                  shift length
#> 8                                paid hours of the average week
#> 9 275.2 benefit hours plus 138.7 hours of temporary assignments
#>                                                                   source    from
#> 1    Wilson and Weiss (2014), table 3.5 (notional data for illustration) shipped
#> 2    Wilson and Weiss (2014), table 3.5 (notional data for illustration) shipped
#> 3    Wilson and Weiss (2014), table 3.6 (notional data for illustration) shipped
#> 4    Wilson and Weiss (2014), table 3.6 (notional data for illustration) shipped
#> 5    Wilson and Weiss (2014), table 3.7 (notional data for illustration) shipped
#> 6    Wilson and Weiss (2014), table 3.7 (notional data for illustration) shipped
#> 7 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example) shipped
#> 8 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example) shipped
#> 9 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example) shipped
# a user's own rotation and relief settings
f <- tempfile(fileext = ".tsv")
writeLines(c("preset\tgeneric\targ\tvalue\tnote\tsource",
             "our223\trotcov\truns\t2,2,3,2,2,3\t14 days\tour roster",
             "our223\trotcov\tlen\t12\t12-hour shifts\tour roster"), f)
opspre("rotcov", pfile = f)
#>    preset generic  arg       value
#> 1  amd5x8  rotcov runs         5,2
#> 2  amd5x8  rotcov  len           8
#> 3   jax10  rotcov runs 5,4,5,4,6,4
#> 4   jax10  rotcov  len          10
#> 5   pd7x8  rotcov runs 7,2,7,2,7,3
#> 6   pd7x8  rotcov  len           8
#> 7  pd4x12  rotcov runs         4,4
#> 8  pd4x12  rotcov  len          12
#> 9  our223  rotcov runs 2,2,3,2,2,3
#> 10 our223  rotcov  len          12
#>                                                                                                              note
#> 1                                                         five consecutive 8-hour shifts followed by two days off
#> 2                                                                                                   8-hour shifts
#> 3                                      5 on, 4 off; 5 on, 4 off; 6 on, 4 off (Jacksonville, Florida, as reported)
#> 4                                                                                                  10-hour shifts
#> 5  7 consecutive 8-hour days, 2 off after two cycles, 3 off after the third (Pierce and Dunham 1992, as reported)
#> 6                                                                                                   8-hour shifts
#> 7                                 4 consecutive 12-hour days on, then 4 off (Pierce and Dunham 1992, as reported)
#> 8                                                                                                  12-hour shifts
#> 9                                                                                                         14 days
#> 10                                                                                                 12-hour shifts
#>                                                                                       source
#> 1  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
#> 2  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
#> 3   Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
#> 4   Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
#> 5  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 6  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 7  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 8  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 9                                                                                 our roster
#> 10                                                                                our roster
#>       from
#> 1  shipped
#> 2  shipped
#> 3  shipped
#> 4  shipped
#> 5  shipped
#> 6  shipped
#> 7  shipped
#> 8  shipped
#> 9     user
#> 10    user
rotcov(pre = "our223", pfile = f, start = c(7, 7, 19, 19),
       off = c(0, 7, 0, 7))$wkh
#> [1] 42
```

### Register, remove and write presets of the operations functions in code

[`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md),
[`opsdel()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md),
[`opswr()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md):
[`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
registers a named preset for this R session: the values it sets for one
of
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
or
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md),
used afterwards by name (`pre = "name"`) exactly as a preset of a file;
[`opsdel()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
removes one;
[`opswr()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)
writes the session’s presets to a file of the layout
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
reads, so that a team can share them (pfile =, the option
`crimlab.opsfile` or the environment variable `CRIMLAB_OPSFILE`). The
values are checked as a file’s rows are (see
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)).
A session preset with the name of a shipped or file preset takes its
place, with a message. Nothing is written outside the file named, and
the registry lives only in the package’s session state.

``` r

opsreg("our223", "rotcov", runs = c(2, 2, 3, 2, 2, 3), len = 12,
       start = 7, note = "the 14-day rotation", source = "our roster")
rotcov(pre = "our223")$wkh
#> [1] 42
f <- opswr(tempfile(fileext = ".tsv"))
rotcov(pre = "our223", pfile = f)$wkh
#> [1] 42
opsdel("our223")
```

### Traffic exposure, design volumes and collision rates of road sections

[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md):
From the annual volumes of road sections (the Ontario Ministry of
Transportation’s provincial volumes, read by
[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md),
or any agency’s counts): vehicle-kilometres travelled, the design-hour
and directional design-hour volumes, truck volumes, seasonal ratios and,
with collision counts, collision rates per million vehicle-kilometres;
for intersections, million entering vehicles and the rate per million
entering vehicles.

``` r

trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2024),
     dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8), n = c(3, 4))
#>    aadt  len days     vkt     mvkm dhvv   ddhv  aadtt      rate
#> 1 19800 0.23  366 1666764 1.666764 1980 1386.0 4316.4 1.7998949
#> 2  5200 4.10  366 7803120 7.803120  624  343.2  416.0 0.5126155
trfx(tev = 22000, n = 34, yrs = 3)
#>     tev   mev     rate
#> 1 22000 24.09 1.411374
```

### Critical crash rate: network screening of sites against their population

[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md):
Flags the road sections or intersections whose observed collision rate
is above the rate that chance alone would rarely reach given their
exposure, the critical rate method of network screening (Highway Safety
Manual, chapter 4): a first list of sites for a closer look and, for
police, for traffic enforcement.

``` r

crtrt(n = c(34, 12, 5, 20), expo = c(24.1, 10.9, 8.5, 21.3))
#>   grp  n expo      rate       ra       rc  flag     ratio       rel
#> 1 all 34 24.1 1.4107884 1.095679 1.467146 FALSE 0.9615870 1.2875928
#> 2 all 12 10.9 1.1009174 1.095679 1.663052 FALSE 0.6619861 1.0047810
#> 3 all  5  8.5 0.5882353 1.095679 1.745056 FALSE 0.3370867 0.5368683
#> 4 all 20 21.3 0.9389671 1.095679 1.492214 FALSE 0.6292445 0.8569728
```

``` r

res <- crtrt(n = c(34, 12, 5, 20), expo = c(24.1, 10.9, 8.5, 21.3))
plot(res)
```

![](police-operations-and-crashes_files/figure-html/crtrt-plot-1.png)

### Empirical Bayes safety: expected collisions and before-after effects

[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md):
The expected number of collisions at each site, the observed count
pulled toward what a safety performance function predicts for sites of
its kind (the empirical Bayes estimate that corrects regression to the
mean), with its variance, the final-year estimate and the excess over
the prediction used to rank sites; and with a before and an after
period, the index of effectiveness of a treatment (a camera, an
enforcement campaign, a redesign) over the treated sites.

``` r

d <- data.frame(site = rep(c("a", "b", "c"), each = 6),
                year = rep(2018:2023, 3),
                obs = c(9, 11, 10, 4, 3, 5, 2, 3, 1, 2, 2, 3,
                        6, 5, 7, 4, 4, 3),
                pred = c(rep(5, 6), rep(2, 6), rep(5, 6)))
ebsafe(d$obs, d$pred, k = 0.3, site = d$site, year = d$year,
       after = d$year >= 2021)
#> ebsafe: empirical Bayes estimates of 3 sites
#>  site pred obs      w    eb    var  last  vlast excess pa xa   lam   vlam
#>     a   15  30 0.1818 27.27 22.314 9.091 2.4793 12.273 15 12 27.27 22.314
#>     b    6   6 0.3571  6.00  3.857 2.000 0.4286  0.000  6  7  6.00  3.857
#>     c   15  18 0.1818 17.45 14.281 5.818 1.5868  2.455 15 11 17.45 14.281
#> index of effectiveness 0.5822 (0.3295 to 0.835), 41.8% change
```

``` r

res <- ebsafe(d$obs, d$pred, k = 0.3, site = d$site, year = d$year,
              after = d$year >= 2021)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/ebsafe-plot-1.png)

### Traffic growth per station, and forecasts of its volume

[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md):
The yearly growth of traffic at each counting station (or section), by a
log-linear trend with its interval and by the compound growth between
the first and last years, and the volume the trend projects for later
years with a prediction interval: exposure for enforcement plans and
collision rates of years not yet counted.

``` r

trfgr(c(19800, 20200, 22100, 23000, 23900), 1988:1992, h = 1995)
#> trfgr: growth of 1 stations
#>  grp n   y0   y1       b      se      gr      lo     hi    cagr miss
#>  all 5 1988 1992 0.05062 0.00556 0.05192 0.03347 0.0707 0.04817    0
```

``` r

res <- trfgr(c(19800, 20200, 22100, 23000, 23900), 1988:1992, h = 1995)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/trfgr-plot-1.png)

### Patrol interval: how often a patrol passes, and the officers it takes

[`ptintv()`](https://rootcoder007.github.io/crimlab/reference/ptintv.md):
The patrol interval of the Police Allocation Manual (Stenzel 1993): the
average time before a patrol unit on uncommitted (free) patrol passes a
given point of the road network (a stranded motorist, a resident’s
street), from the road length, the units on patrol, their speed and the
share of their time on free patrol; or the other way round, the units
and on-duty officers per day a target interval needs.

``` r

# 120 miles of arterials, 3 units at 20 mph on free patrol 40% of time
ptintv(120, units = 3, speed = 20, fu = 0.4)
#>   miles speed  fu units pi
#> 1   120    20 0.4     3  5
# units and officers per day for a 2-hour interval, 24/7
ptintv(120, speed = 20, fu = 0.4, pi = 2)
#>   miles speed  fu pi units  npp
#> 1   120    20 0.4  2   7.5 22.5
```

### Waiting by priority class in an M/M/c queue

[`erlpri()`](https://rootcoder007.github.io/crimlab/reference/erlpri.md):
The mean wait of each priority class of calls (emergency, urgent,
routine) when free units always take the waiting call of the highest
class first and do not interrupt a call in service (non-preemptive
priority), all classes needing the same mean service time: the closed
form of Cobham (1954).

``` r

erlpri(c(emergency = 2, urgent = 5, routine = 8), mu = 1.5, c = 12)
#> erlpri: non-preemptive priority, P(wait) = 0.4494; first-come first-served wait 0.1498
#>        cls lam    sig      wq
#>  emergency   2 0.1111 0.02809
#>     urgent   5 0.3889 0.04596
#>    routine   8 0.8333 0.24512
```

### Enforcement hours allocated in proportion to risk or exposure

[`enfal()`](https://rootcoder007.github.io/crimlab/reference/enfal.md):
Shares a total of enforcement hours (or shifts, or officers) among
sites, roads or districts in proportion to weights the analyst chooses:
expected collisions from
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
their excess over prediction, fatal and injury collisions,
vehicle-kilometres from
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md);
exact shares and whole units by largest remainders, with an optional
floor for every site.

``` r

enfal(c(a = 10.2, b = 9.6, c = 6.1, d = 4.5), total = 100, min = 5)
#>   site    w     share    exact int
#> 1    a 10.2 0.3355263 31.84211  32
#> 2    b  9.6 0.3157895 30.26316  30
#> 3    c  6.1 0.2006579 21.05263  21
#> 4    d  4.5 0.1480263 16.84211  17
```

### Read the Ontario Ministry of Transportation’s provincial traffic volumes

[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md):
Reads the CSV layout of the Ministry’s “Traffic volume” data for the
provincial highways (AADT, SADT, SAWDT, WADT, DHV, directional split,
trucks, by LHRS section and year) into short-named numeric columns that
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md),
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md),
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
and
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
take: numbers written with thousands commas are read as numbers, `N/A`
as missing, the rows of year 9999 (connecting links, transfers,
overlaps, non-assumed sections, which carry no volumes) are left out and
counted, and each section gets a key from its LHRS number and offset.

``` r

f <- system.file("extdata", "mtosamp.csv", package = "crimlab")
if (nzchar(f)) {
  m <- mtord(f)
  x <- trfx(m$tab$aadt, m$tab$len, year = m$tab$year)
  tapply(x$vkt, m$tab$year, sum, na.rm = TRUE)
}
#>     2021     2022     2023     2024 
#> 41239525 42359710 24883145 39985500
```

### Markovian queues with a waiting-room limit, a finite source or state-dependent service

[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md): The
stationary law of the birth-death queue M/M/c/K (a station that holds at
most `k` people), of the finite-source (machine-repair) queue M/M/c//M
(`src` units that each call for service at rate `lam` while working) and
of a queue whose servers work at a lower rate `mu0` while fewer than
`ks` people are present: blocking, numbers present and waiting, waits
and the share of the time each server is idle.

``` r

# Example 3.6: three stalls, room for seven cars, one car a minute,
# six-minute inspections
bdq(lam = 1, mu = 1 / 6, c = 3, k = 7)
#> bdq: M/M/3/7/Inf; rho = 2
#>      l    lq     w    wq   leff     pk   lost     idle
#>  6.063 3.092 12.24 6.244 0.4952 0.5048 0.5048 0.009641
# Example 3.9: five robots, two repairers
bdq(lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
#> bdq: M/M/2/Inf/5; rho = 0.05
#>       l      lq     w      wq   leff        pk lost   idle
#>  0.4648 0.01127 3.075 0.07458 0.1512 4.639e-05    0 0.7732
# Example 3.10: high speed from two cars present
bdq(lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
#> bdq: M/M/1/Inf/Inf, rate 0.025 below 2 present; rho = 0.6667
#>    l  lq  w wq    leff pk lost idle
#>  2.4 1.6 72 48 0.03333  0    0  0.2
```

### Cost-optimal number of servers of an M/M/c queue

[`erlcost()`](https://rootcoder007.github.io/crimlab/reference/erlcost.md):
The number of servers (call takers, officers on a desk) that minimises
the expected cost rate: a cost per server per unit time plus a cost per
customer present (or waiting) per unit time.

``` r

# 12 calls an hour, 15 min each; a call taker costs 30 an hour and a
# caller kept in the system is valued at 40 an hour
erlcost(lam = 12, mu = 4, cs = 30, cw = 40)
#> erlcost: c* = 5 servers, expected cost 284.169 per unit time (waiting charged on l)
#>   c     l        lq  cost
#>   4 4.528 1.5283019 301.1
#>   5 3.354 0.3542274 284.2
#>   6 3.099 0.0991432 304.0
#>   7 3.028 0.0282339 331.1
#>   8 3.008 0.0077692 360.3
#>   9 3.002 0.0020249 390.1
#>  10 3.000 0.0004960 420.0
#>  11 3.000 0.0001139 450.0
```

### Reliability of stationary staffing over a grid of cyclic demands

[`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md):
For each pair of relative amplitude and service rate on a grid, the day
of sinusoidal arrivals is staffed period by period by the stationary
(SIPP) rule, and the time-dependent probability of delay that staffing
achieves is computed by
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md):
the share of periods that meet the target (the reliability maps of
Green, Kolesar and Soares 2001, Sections 4-5).

``` r

m <- erlmap(lbar = 10, ra = c(0.1, 0.5, 0.9), mu = c(0.5, 2), tgt = 0.2)
m
#> erlmap: reliability of stationary staffing, mean rate 10, target P(delay) <= 0.2
#>   ra  mu    rel  pdmax  pdavg need
#>  0.1 0.5 0.6250 0.2468 0.1718  614
#>  0.5 0.5 0.4583 0.6321 0.2282  612
#>  0.9 0.5 0.3750 0.9783 0.2607  606
#>  0.1 2.0 1.0000 0.1897 0.1342  200
#>  0.5 2.0 0.8750 0.2258 0.1478  196
#>  0.9 2.0 0.8333 0.2466 0.1344  198
plot(m)
```

![](police-operations-and-crashes_files/figure-html/erlmap-1.png)

``` r

plot(m)
```

![](police-operations-and-crashes_files/figure-html/erlmap-plot-1.png)

### Transient M(t)/M/s(t) queue: the delay a staffing plan achieves

[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md):
The probability of delay and the queue length over a cyclic day when the
arrival rate and the number of servers change from period to period,
from the exact time-dependent law of the Markovian queue rather than the
stationary formula of each period (which
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) and
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
use): the reliability of a staffing plan, as tested by Green, Kolesar
and Soares (2001).

``` r

lam <- 10 * (1 + 0.5 * sin(2 * pi * (1:24 - 0.5) / 24))
e <- erltr(lam, mu = 2, c = ceiling(lam / 2) + 2, tgt = 0.2)
e
#> erltr: 24 periods; P(delay) max 0.3907, arrival-weighted 0.2545; reliability 0.375 at target 0.2
#>  per    lam  c      pd      lq    pst    ok
#>    1 10.653  8 0.16618 0.26472 0.2196  TRUE
#>    2 11.913  8 0.25010 0.48286 0.3469 FALSE
#>    3 13.044  9 0.23163 0.49696 0.2849 FALSE
#>    4 13.967  9 0.29912 0.73172 0.3812 FALSE
#>    5 14.619 10 0.25251 0.64645 0.2723 FALSE
#>    6 14.957 10 0.27636 0.72859 0.3026 FALSE
#>    7 14.957 10 0.29168 0.80668 0.3026 FALSE
#>    8 14.619 10 0.28585 0.80466 0.2723 FALSE
#>    9 13.967  9 0.37318 1.12815 0.3812 FALSE
#>   10 13.044  9 0.33866 1.05463 0.2849 FALSE
#>   11 11.913  8 0.39069 1.22531 0.3469 FALSE
#>   12 10.653  8 0.31486 0.94859 0.2196 FALSE
#>   13  9.347  7 0.33251 0.91129 0.2515 FALSE
#>   14  8.087  7 0.23491 0.57668 0.1413 FALSE
#>   15  6.956  6 0.24524 0.49871 0.1734 FALSE
#>   16  6.033  6 0.16271 0.28435 0.1013  TRUE
#>   17  5.381  5 0.20434 0.29309 0.1664 FALSE
#>   18  5.043  5 0.16307 0.21290 0.1342  TRUE
#>   19  5.043  5 0.14283 0.16438 0.1342  TRUE
#>   20  5.381  5 0.15156 0.16699 0.1664  TRUE
#>   21  6.033  6 0.09027 0.09276 0.1013  TRUE
#>   22  6.956  6 0.13030 0.14199 0.1734  TRUE
#>   23  8.087  7 0.10722 0.12497 0.1413  TRUE
#>   24  9.347  7 0.17705 0.24991 0.2515  TRUE
plot(e)
```

![](police-operations-and-crashes_files/figure-html/erltr-1.png)

``` r

plot(e)
```

![](police-operations-and-crashes_files/figure-html/erltr-plot-1.png)

### Deterministic fluid queue: cumulative arrival and departure curves

[`fluidq()`](https://rootcoder007.github.io/crimlab/reference/fluidq.md):
The queue of a road incident, a checkpoint or a signal treated as a
fluid: arrivals at a piecewise-constant rate, served at a
piecewise-constant capacity; the cumulative arrival and departure curves
A(t), D(t), the total and mean delay, the longest queue and the time the
queue clears, exactly.

``` r

# Example 8.5: a road of capacity 20 cars a minute and a rush hour
f <- fluidq(tb = c(0, 20, 40, 80), lam = c(10, 40, 5), mu = 20)
f
#> fluidq: 1200 arrivals; total delay 9333.33, mean 7.778; longest queue 400 at 40; clears at 66.67
plot(f)
```

![](police-operations-and-crashes_files/figure-html/fluidq-1.png)

``` r

# Example 8.6: red 5, green 10, arrivals 5, discharge 10
fluidq(tb = c(0, 5, 15), lam = 5, mu = c(0, 10))
#> fluidq: 75 arrivals; total delay 125, mean 1.667; longest queue 25 at 5; clears at 10
```

``` r

plot(f)
```

![](police-operations-and-crashes_files/figure-html/fluidq-plot-1.png)

### Closed Jackson network: a fixed population cycling through stages

[`jackcl()`](https://rootcoder007.github.io/crimlab/reference/jackcl.md):
The stationary law of a closed network of M/M/c nodes holding a fixed
number of customers (units that fail and are repaired, cars that patrol
and return to the depot), by Buzen’s convolution algorithm: the
distribution of the number at each node, throughputs, mean numbers and
times at each node.

``` r

# Example 5.4: two machines, local and specialist repair
rt <- rbind(c(0, 3 / 4, 1 / 4), c(2 / 3, 0, 1 / 3), c(1, 0, 0))
jackcl(rt, mu = c(2, 1, 3), c = c(2, 1, 1), n = 2)
#> jackcl: closed Jackson network of 3 nodes and 2 customers
#>  node    v c mu      x      l      w   util
#>     1 1.00 2  2 1.0909 0.5455 0.5000 0.2727
#>     2 0.75 1  1 0.8182 1.2513 1.5294 0.8182
#>     3 0.50 1  3 0.5455 0.2032 0.3725 0.1818
```

### Open Jackson network of service stages

[`jacknw()`](https://rootcoder007.github.io/crimlab/reference/jacknw.md):
Throughput and queue at each stage of an open network of M/M/c nodes
(for example intake, investigation and court), with probabilistic
routing between stages: the traffic equations, then each node as an
independent M/M/c queue (Jackson’s theorem).

``` r

# Example 5.2: menu, claims and policy service of a call centre (per h)
rt <- rbind(c(0, 0.55, 0.45), c(0, 0, 0.02), c(0, 0.01, 0))
jacknw(gam = c(35, 0, 0), rt = rt, mu = c(120, 10, 3), c = c(1, 3, 7))
#> jacknw: open Jackson network of 3 nodes; L = 9.899, W = 0.2828
#>  node gam   lam c  mu      r    rho     pw     lq      l       wq       w
#>     1  35 35.00 1 120 0.2917 0.2917 0.2917 0.1201 0.4118 0.003431 0.01176
#>     2   0 19.41 3  10 1.9411 0.6470 0.4172 0.7648 2.7059 0.039399 0.13940
#>     3   0 16.14 7   3 5.3794 0.7685 0.4222 1.4015 6.7809 0.086845 0.42018
```

### Waits with general service: M/G/1 exactly, G/G/c approximately

[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md): The
mean wait in queue, time in system and numbers waiting and present for a
queue whose service (and, optionally, arrival) times are not
exponential, from the first two moments only: the Pollaczek-Khinchine
formula for one server with Poisson arrivals, and the Allen-Cunneen
approximation (Kingman’s heavy-traffic form for one server) otherwise.

``` r

# Example 6.2: 10 calls an hour, mean 5.5 min, sd 4 min (one server)
mgq(lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
#> mgq: M/G/1, Pollaczek-Khinchine (exact); c = 1, rho = 0.9167
#>     wq     w    lq     l     pw
#>  46.25 51.75 7.708 8.625 0.9167
# three call takers, less variable arrivals
mgq(lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
#> mgq: G/G/c, Allen-Cunneen (approximate); c = 3, rho = 0.8333
#>     wq     w    lq     l     pw
#>  4.916 9.916 2.458 4.958 0.7022
```

### Preemptive-resume priority queue with one server

[`prepri()`](https://rootcoder007.github.io/crimlab/reference/prepri.md):
Mean numbers present and times in system by class when a call of a
higher class interrupts the service of a lower one, which later resumes
where it stopped: exponential, Erlang-k or any service with a given
squared coefficient of variation.

``` r

# trims (5 min) interrupt full cuts (12.5 min), 5 customers an hour
prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5))
#> prepri: preemptive-resume priority, 2 classes; L = 4.597, W = 0.9194
#>  cls   lam   mu cs2    rho    sig      l       w      wq
#>    1 1.667 12.0   1 0.1389 0.1389 0.1613 0.09677 0.01344
#>    2 3.333  4.8   1 0.6944 0.8333 4.4355 1.33065 1.12231
# Erlang-3 service for the lower class
prepri(lam = c(5 / 3, 10 / 3), mu = c(12, 24 / 5), cs2 = c(1, 1 / 3))
#> prepri: preemptive-resume priority, 2 classes; L = 3.477, W = 0.6953
#>  cls   lam   mu    cs2    rho    sig      l       w      wq
#>    1 1.667 12.0 1.0000 0.1389 0.1389 0.1613 0.09677 0.01344
#>    2 3.333  4.8 0.3333 0.6944 0.8333 3.3154 0.99462 0.78629
```

### Maximum-likelihood rates of an observed M/M/1 queue

[`qmlfit()`](https://rootcoder007.github.io/crimlab/reference/qmlfit.md):
The arrival and service rates and the traffic intensity of a
single-server exponential queue estimated from one observation period,
with exact intervals from the gamma and F laws.

``` r

# Example 7.7: 60 served in 400 hours, server busy 300 hours
qmlfit(na = 60, nc = 60, t = 400, tb = 300)
#> qmlfit: M/M/1 rates from 60 arrivals and 60 completions in 400 (busy 300); 95% intervals
#>  par  est     lo     hi
#>  lam 0.15 0.1145 0.1903
#>   mu 0.20 0.1526 0.2537
#>  rho 0.75 0.5235 1.0745
```

### Queue bookkeeping from observed arrival and service times

[`qsamp()`](https://rootcoder007.github.io/crimlab/reference/qsamp.md):
The waits, departures and server of every call of a log (for example a
dispatch log: time a call arrives, time it takes), served first come
first served by `c` servers, by Lindley’s recursion for one server and
its many-server form; the sample path N(t) of the number present and the
sample measures of a queue: mean waits, time-average numbers present and
waiting, arrival rate, utilisation.

``` r

# Table 1.4 of Shortle et al. (2018)
q <- qsamp(at = c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26),
           st = c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3))
q
#> qsamp: 12 customers, 1 server, horizon 29
#>     wq     w lq     l    lam  util  pwait wqmax
#>  2.417 4.667  1 1.931 0.4138 0.931 0.6667     6
plot(q)
```

![](police-operations-and-crashes_files/figure-html/qsamp-1.png)

``` r

plot(q)
```

![](police-operations-and-crashes_files/figure-html/qsamp-plot-1.png)

## Road safety and crash models

### Conway-Maxwell-Poisson regression of counts

[`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md):
Maximum likelihood fit of the Conway-Maxwell-Poisson (COM-Poisson)
generalised linear model in the mean-centred parameterisation of Guikema
and Coffelt (2008), with covariates on the centring parameter and,
optionally, on the shape: a count model for crash or call counts that
are under- as well as over-dispersed (Lord, Qin and Geedipally 2021,
section 3.6.1).

``` r

set.seed(2)
x <- runif(200)
y <- rbinom(200, 8, plogis(-1 + x))  # under-dispersed counts
cmpreg(y, x)
#> cmpreg: Conway-Maxwell-Poisson fit to 200 counts; log-likelihood -350.406 AIC 706.811 
#>  part        term    est     se      z         p     lo     hi
#>    mu (Intercept) 0.9126 0.0659 13.849 1.298e-43 0.7834 1.0417
#>    mu          x1 0.4516 0.1057  4.271 1.946e-05 0.2444 0.6589
#>    nu (Intercept) 0.4318 0.1097  3.936 8.286e-05 0.2168 0.6468
#> nu (shape) from 1.54 to 1.54 (1 = Poisson, < 1 over-dispersed)
```

### Zero-inflated and hurdle Poisson and negative binomial regression

[`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md):
Maximum likelihood fit of a count regression with an extra process for
the zeros: zero-inflated (a share of the units can only give 0) or
hurdle (every zero from one binary process, the positive counts from a
zero-truncated count model), with a Poisson or negative binomial (NB2)
count part: the models Lord, Qin and Geedipally (2021) list for crash
counts with many zeros, and use with the cautions below.

``` r

set.seed(1)
n <- 300
x <- runif(n)
y <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(0.5 + x)))
zicnt(y, x)
#> zicnt: zero-inflated poisson fit to 300 counts; log-likelihood -538.77 AIC 1083.54 
#>   part        term     est     se      z         p      lo      hi
#>  count (Intercept)  0.3726 0.1078  3.456 5.481e-04  0.1613  0.5839
#>  count          x1  1.2728 0.1605  7.928 2.225e-15  0.9581  1.5874
#>   zero (Intercept) -0.8896 0.1483 -5.998 1.998e-09 -1.1802 -0.5989
#> zeros: observed 105 expected 105.26
zicnt(y, x, dist = "negbin", type = "hurdle")$coef
#>    part        term       est        se        z            p        lo        hi
#> 1 count (Intercept) 0.3416676 0.1219505 2.801691 5.083548e-03 0.1026491 0.5806862
#> 2 count          x1 1.3085847 0.1788867 7.315158 2.570787e-13 0.9579731 1.6591962
#> 3  zero (Intercept) 0.6190392 0.1210455 5.114103 3.152351e-07 0.3817944 0.8562840
```

### Finite mixture of negative binomial regressions

[`nbmix()`](https://rootcoder007.github.io/crimlab/reference/nbmix.md):
Maximum likelihood fit of the finite mixture negative binomial model
(FMNB-K) of Park and Lord (2009): the counts of each unit come from one
of K unobserved subpopulations, each a negative binomial (NB2)
regression with its own coefficients and dispersion; the weights,
component coefficients, dispersions and each unit’s posterior component
probabilities are returned (Lord, Qin and Geedipally 2021, section
3.7.1).

``` r

set.seed(5)
x <- runif(400)
g <- runif(400) < 0.4
y <- rnbinom(400, mu = ifelse(g, exp(3 + x), exp(0.2 + x)), size = 3)
r <- nbmix(y, x)
r$w
#>   comp       est         se        lo        hi
#> 1    1 0.5864678 0.03085076 0.5249942 0.6453598
#> 2    2 0.4135322 0.03085076 0.3546402 0.4750058
r$coef
#>   comp        term        est        se          z             p         lo        hi
#> 1    1 (Intercept) 0.03002465 0.1574834  0.1906528  8.487976e-01 -0.2786372 0.3386865
#> 2    1          x1 1.38621798 0.2265831  6.1179236  9.480252e-10  0.9421233 1.8303127
#> 3    2 (Intercept) 2.94812807 0.1108170 26.6035758 6.171289e-156  2.7309308 3.1653254
#> 4    2          x1 0.99525650 0.1883423  5.2842963  1.261889e-07  0.6261124 1.3644006
```

### Nested logit for an unordered outcome (crash severity)

[`nstlgt()`](https://rootcoder007.github.io/crimlab/reference/nstlgt.md):
Full-information maximum likelihood fit of the nested logit model with
unit covariates and category-specific coefficients: the categories (the
severity levels of a crash, say) are grouped into nests whose members
share unobserved factors, which relaxes, between nests, the independence
of irrelevant alternatives of the multinomial logit
([`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md))
(Lord, Qin and Geedipally 2021, section 4.4.2). Reported are the
coefficients, each nest’s parameter with its test against 1 and the
check 0 \< lambda \<= 1, the likelihood-ratio test against the
multinomial logit, and the fitted probabilities.

``` r

set.seed(1)
x <- runif(500)
y <- sample(c("PDO", "C", "B", "AK"), 500, TRUE)
r <- nstlgt(y, x, nest = list(minor = c("PDO", "C")), ref = "PDO")
r$lambda
#>    nest     est       se          lo       hi         t         p   rum
#> 1 minor 43.8246 219.0912 0.002434037 789057.8 0.1954647 0.5774854 FALSE
```

### Mixed (random-parameters) logit for an unordered outcome

[`mxlgt()`](https://rootcoder007.github.io/crimlab/reference/mxlgt.md):
Maximum simulated likelihood fit of the mixed logit with unit covariates
and category-specific coefficients, some of them random across units
(normal or lognormal), the integral over their distribution simulated
with Halton draws: the random-parameters model Lord, Qin and Geedipally
(2021, section 4.4.3) use for crash severity when a covariate’s effect
varies from crash to crash.

``` r

set.seed(2)
n <- 400
x <- data.frame(spd = rnorm(n), dark = rbinom(n, 1, 0.3))
y <- sample(c("PDO", "inj", "KA"), n, TRUE)
mxlgt(y, x, rand = "spd", ndraw = 50)$coef
#>   cat        term  type dist         est        se           z         p         lo
#> 1  KA (Intercept) fixed       0.01877632 0.2077958  0.09035948 0.9280016 -0.3884959
#> 2  KA         spd  mean    n  0.06775565 0.1584058  0.42773462 0.6688443 -0.2427140
#> 3  KA        dark fixed       0.04076816 0.2936278  0.13884300 0.8895742 -0.5347317
#> 4 PDO (Intercept) fixed      -0.02149059 0.1537073 -0.13981506 0.8888061 -0.3227513
#> 5 PDO         spd  mean    n  0.07675519 0.1250063  0.61401076 0.5392082 -0.1682526
#> 6 PDO        dark fixed       0.11527890 0.2692161  0.42820214 0.6685040 -0.4123749
#> 7  KA         spd    sd    n  1.07054379 1.0356418  1.03370087 0.3012760 -0.9592768
#> 8 PDO         spd    sd    n  0.10452263 0.6329596  0.16513319 0.8688392 -1.1360554
#>          hi
#> 1 0.4260486
#> 2 0.3782254
#> 3 0.6162680
#> 4 0.2797701
#> 5 0.3217629
#> 6 0.6429327
#> 7 3.1003643
#> 8 1.3451006
```

### Predictive method: SPF times crash modification factors and calibration

[`spfprd()`](https://rootcoder007.github.io/crimlab/reference/spfprd.md):
The predicted average crash frequency of road sites from a safety
performance function (SPF) for base conditions, the crash modification
factors (CMFs) of the site’s departures from those conditions and a
local calibration factor, as in Part C of the Highway Safety Manual;
with observed collisions also the site-specific empirical Bayes expected
frequency and the calibration factor of a calibration sample.

``` r

n0 <- 10000 * 1.5 * 365 * 1e-6 * exp(-0.312)
spfprd(n0, cmf = c(1.17, 1.09, 1.01, 1.07), cal = 1.10)
#> spfprd: predicted crashes of 1 sites, C = 1.1 
#>   nspf   cmf npred
#>  4.008 1.378 6.076
spfprd(c(2.1, 3.4, 0.8), cmf = c(1, 1.2, 0.9), obs = c(4, 2, 1), k = 0.24)
#> spfprd: predicted crashes of 3 sites, C = 1 
#>  nspf cmf npred obs      w   nexp    var
#>   2.1 1.0  2.10   4 0.6649 2.7367 0.9171
#>   3.4 1.2  4.08   2 0.5053 3.0509 1.5094
#>   0.8 0.9  0.72   1 0.8527 0.7613 0.1122
#> calibration factor of these sites: 1.014
```

### Sliding-window and peak-searching screening along a route

[`slwin()`](https://rootcoder007.github.io/crimlab/reference/slwin.md):
Moves a window along one contiguous route (a road from one mile or
kilometre point to another), computes a screening measure in each window
from the positions of the collisions, and reports the window that
represents the route: the highest one (sliding window), or the highest
one whose measure is precise enough, with windows that grow until one is
(peak searching), the two methods of Highway Safety Manual section
4.2.2.

``` r

set.seed(1)
x <- c(runif(20, 1.2, 2), runif(8, 1.45, 1.55))
slwin(x, 1.2, 2, win = 0.3, step = 0.1)
#> slwin: sliding window from 1.2 to 2 
#>  len  lo  hi  n sum mean pred eb excess cv   ok
#>  0.3 1.2 1.5 12  12    1   NA NA     NA NA TRUE
#>  0.3 1.3 1.6 16  16    1   NA NA     NA NA TRUE
#>  0.3 1.4 1.7 14  14    1   NA NA     NA NA TRUE
#>  0.3 1.5 1.8 10  10    1   NA NA     NA NA TRUE
#>  0.3 1.6 1.9  7   7    1   NA NA     NA NA TRUE
#>  0.3 1.7 2.0 10  10    1   NA NA     NA NA TRUE
#> route represented by window 1.3-1.6: n = 16
slwin(x, 1.2, 2, win = 0.1, meth = "peak", spf = 12, k = 0.2, cv = 0.5)
#> slwin: peak searching from 1.2 to 2 
#>  len  lo  hi  n sum mean pred    eb   excess     cv    ok
#>  0.1 1.2 1.3  1   1    1  1.2 1.161 -0.03871     NA FALSE
#>  0.1 1.3 1.4  3   3    1  1.2 1.548  0.34839 1.5713 FALSE
#>  0.1 1.4 1.5  8   8    1  1.2 2.516  1.31613 0.5302 FALSE
#>  0.1 1.5 1.6  5   5    1  1.2 1.935  0.73548 0.8322 FALSE
#>  0.1 1.6 1.7  1   1    1  1.2 1.161 -0.03871     NA FALSE
#>  0.1 1.7 1.8  4   4    1  1.2 1.742  0.54194 1.0714 FALSE
#>  0.1 1.8 1.9  2   2    1  1.2 1.355  0.15484 3.3072 FALSE
#>  0.1 1.9 2.0  4   4    1  1.2 1.742  0.54194 1.0714 FALSE
#>  0.2 1.2 1.4  4   4    1  2.4 2.919  0.51892 1.8750 FALSE
#>  0.2 1.3 1.5 11  11    1  2.4 5.189  2.78919 0.4651  TRUE
#>  0.2 1.4 1.6 13  13    1  2.4 5.838  3.43784 0.4002  TRUE
#>  0.2 1.5 1.7  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#>  0.2 1.6 1.8  5   5    1  2.4 3.243  0.84324 1.2163 FALSE
#>  0.2 1.7 1.9  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#>  0.2 1.8 2.0  6   6    1  2.4 3.568  1.16757 0.9213 FALSE
#> route represented by window 1.4-1.6: excess = 3.438
```

``` r

res <- slwin(x, 1.2, 2, win = 0.1, meth = "peak", spf = 12, k = 0.2, cv = 0.5)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/slwin-plot-1.png)

### Probability that a crash type is over-represented, and its excess

[`pexcs()`](https://rootcoder007.github.io/crimlab/reference/pexcs.md):
Network screening by proportions (Highway Safety Manual, sections
4.4.2.9 and 4.4.2.10): for each site, the probability that the long-term
proportion of a target crash type (angle, rear-end, night, fatal and
injury, …) is above the proportion of its reference population, from a
beta-binomial model whose beta prior is fitted to the sites by moments;
and the excess proportion of the sites whose probability passes a limit.
Useful to direct enforcement at sites where one kind of collision is
unusually common.

``` r

x <- c(21, 2, 5, 2, 1, 2, 0, 12, 3, 9)
n <- c(35, 23, 34, 17, 17, 13, 11, 30, 20, 25)
pexcs(x, n, lim = 0.6)
#> pexcs: probability of a crash type above its threshold, 10 sites
#>  site grp  x  n      p pstar alpha beta   prob excess rank
#>     1 all 21 35 0.6000 0.253  1.65  4.9 1.0000  0.347    1
#>     8 all 12 30 0.4000 0.253  1.65  4.9 0.9407  0.147    2
#>    10 all  9 25 0.3600 0.253  1.65  4.9 0.8424  0.107    3
#>     6 all  2 13 0.1538 0.253  1.65  4.9 0.2087     NA    4
#>     9 all  3 20 0.1500 0.253  1.65  4.9 0.1438     NA    5
#>     4 all  2 17 0.1176 0.253  1.65  4.9 0.1018     NA    6
#>     3 all  5 34 0.1471 0.253  1.65  4.9 0.0729     NA    7
#>     2 all  2 23 0.0870 0.253  1.65  4.9 0.0310     NA    8
#>     5 all  1 17 0.0588 0.253  1.65  4.9     NA     NA   NA
#>     7 all  0 11 0.0000 0.253  1.65  4.9     NA     NA   NA
```

``` r

res <- pexcs(x, n, lim = 0.6)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/pexcs-plot-1.png)

### Shift of proportions of a target collision type after a treatment

[`shfpr()`](https://rootcoder007.github.io/crimlab/reference/shfpr.md):
Whether a treatment changed the share of one kind of collision (fatal
and injury, night, rear-end) among all collisions at the treated sites:
the average after-minus-before difference in proportions and the
Wilcoxon signed-rank test of the Highway Safety Manual’s shift of
proportions method (section 9.4.3, appendix 9A.3), with the exact
two-sided p-value in place of the manual’s table lookup.

``` r

shfpr(xb = c(9, 3, 2, 6, 1), nb = c(17, 6, 6, 17, 1),
      xa = c(3, 2, 2, 2, 1), na = c(3, 3, 3, 3, 2))
#> shfpr: shift of proportions at 5 sites
#> average shift 0.1569; T+ = 10 of n* = 5; exact p = 0.625 (not significant) at 90%
```

### Before-after evaluation with a comparison group

[`cgba()`](https://rootcoder007.github.io/crimlab/reference/cgba.md):
The safety effectiveness of a treatment (a camera, a campaign, a
redesign) from before and after collisions at treated sites, with the
change at untreated comparison sites standing for what would have
happened without it: the comparison-group method of the Highway Safety
Manual (section 9.4.2, appendix 9A.2), an odds ratio per treated site
pooled on the log scale with inverse-variance weights.

``` r

trt <- data.frame(xb = c(16, 6, 17, 9), xa = c(2, 2, 9, 5),
                  pb = c(13.2, 13.1, 8.3, 5.8), pa = c(5.3, 5.2, 3.3, 2.1))
cmp <- data.frame(xb = c(27, 5, 21, 26, 12), xa = c(4, 5, 2, 11, 4),
                  pb = c(19, 21, 13, 13, 8), pa = c(8, 9, 5, 5, 3))
cgba(trt, cmp, yrs = c(5, 2, 7, 3))
#> cgba: comparison-group before-after, 4 of 4 treated sites pooled
#>  xb xa    cb     ca      r   exa     or     lor     s2     w
#>  16  2 63.87 17.627 0.2760 4.416 0.4529 -0.7920 0.6349 1.575
#>   6  2 63.39 17.295 0.2728 1.637 1.2218  0.2003 0.7403 1.351
#>  17  9 40.16 10.976 0.2733 4.646 1.9373  0.6613 0.2859 3.497
#>   9  5 28.07  6.984 0.2489 2.240 2.2324  0.8031 0.4899 2.041
#> odds ratio 1.421 (0.7246 to 2.788); safety effectiveness -42.1% (SE 48.8, z -0.862)
```

``` r

res <- cgba(trt, cmp, yrs = c(5, 2, 7, 3))
plot(res)
```

![](police-operations-and-crashes_files/figure-html/cgba-plot-1.png)

### Cumulative residual (CURE) plot of a crash-frequency model

[`curepl()`](https://rootcoder007.github.io/crimlab/reference/curepl.md):
The cumulative residuals of a count model (a safety performance
function, a regression of collisions or calls) in increasing order of a
covariate or of the fitted values, with the limits a well-fitting
model’s cumulative residuals stay within: where the curve leaves the
band or drifts steadily, the model’s form in that variable is wrong.

``` r

set.seed(2)
f <- runif(200, 500, 20000)
y <- rpois(200, 0.002 * f^0.8)
r <- curepl(y, 0.002 * f^0.8, x = f)
plot(r)
```

![](police-operations-and-crashes_files/figure-html/curepl-1.png)

``` r

plot(r)
```

![](police-operations-and-crashes_files/figure-html/curepl-plot-1.png)

### Economic appraisal and priority of safety projects

[`safbc()`](https://rootcoder007.github.io/crimlab/reference/safbc.md):
Present value of the benefits of safety projects (collisions avoided
valued in money), net present value, benefit-cost ratio,
cost-effectiveness, and the priority order given by incremental
benefit-cost analysis, as in chapters 7 and 8 of the Highway Safety
Manual. Useful for ranking enforcement or engineering projects that
compete for one budget.

``` r

safbc(ben = c(1.8e6, 1.2e6, 2.9e6), cost = c(1e5, 2e5, 2.25e5),
      proj = c("a", "b", "c"))
#>   proj     pvb   cost     npv      bcr ceff rnpv rinc
#> 1    a 1800000 100000 1700000 18.00000   NA    2    2
#> 2    b 1200000 200000 1000000  6.00000   NA    3    3
#> 3    c 2900000 225000 2675000 12.88889   NA    1    1
safbc(ben = c(20000, 50000), cost = c(1e5, 3e5), i = 0.04, y = 20)
#>   proj      pvb  cost      npv      bcr ceff rnpv rinc
#> 1    1 271806.5 1e+05 171806.5 2.718065   NA    2    2
#> 2    2 679516.3 3e+05 379516.3 2.265054   NA    1    1
```

``` r

res <- safbc(ben = c(20000, 50000), cost = c(1e5, 3e5), i = 0.04, y = 20)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/safbc-plot-1.png)

### Time to collision and post-encroachment time (surrogate safety)

[`ttcpet()`](https://rootcoder007.github.io/crimlab/reference/ttcpet.md):
Surrogate measures of conflict severity from vehicle trajectories (video
or radar): the time to collision of a following vehicle at each time
step, its minimum, the time exposed (TET) and time integrated (TIT)
below a threshold; and, from the times two road users occupy a conflict
area, the post-encroachment time. Useful where collisions are too rare
to evaluate a site or an enforcement measure by counts.

``` r

g <- c(30, 25, 20, 15, 12, 10, 11, 13)
ttcpet(g, vf = c(20, 20, 20, 20, 19, 17, 15, 14), vl = rep(14, 8),
       dt = 0.5, thr = 3)
#> ttcpet: minimum TTC 2.4; below 3: TET 1, TIT 0.55
ttcpet(tout = c(10.2, 33.0), tin = c(11.5, 33.8))
#> PET of 2 events: 1.3 0.8
```

``` r

res <- ttcpet(g, vf = c(20, 20, 20, 20, 19, 17, 15, 14), vl = rep(14, 8),
              dt = 0.5, thr = 3)
plot(res)
```

![](police-operations-and-crashes_files/figure-html/ttcpet-plot-1.png)
