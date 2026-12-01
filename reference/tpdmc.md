# Decay chain of a body

A discrete-time Markov chain of decomposition: from each transient stage
(fresh, bloat, active and advanced decay, or the user's own stages) a
body advances to the next stage with probability `decay * (1 - pres)`
(after the last, to skeletal), mummifies with probability `mum * pres`,
and otherwise stays. `pres` is the strength of what preserves the body
(aridity, quicklime, a sealed casket), 0 for none. From the fundamental
matrix come the probability of ending skeletal or mummified from each
stage and the expected steps to get there. With no preservation nothing
mummifies, so the column `mummified` of `absorb` is also the change in
the chance of mummifying that the preservation makes. With `steps` above
0 one path is drawn from `start`.

## Usage

``` r
tpdmc(
  pres = 0,
  decay = 0.5,
  mum = 0.5,
  states = c("fresh", "bloat", "active", "advanced"),
  start = 1,
  steps = 0,
  seed = NULL
)
```

## Arguments

- pres:

  The preservation: one number from 0 to 1 (default 0).

- decay:

  The chance to advance a stage without preservation: one number above
  0, at most 1 (default 0.5).

- mum:

  The chance to mummify at full preservation: one number from 0 to 1
  (default 0.5).

- states:

  The names of the transient stages, in order (default
  `c("fresh", "bloat", "active", "advanced")`).

- start:

  The stage a drawn path starts from: a name of `states` or its number
  (default 1).

- steps:

  The longest path drawn (it stops when absorbed): one whole number from
  0 to 67108864 (2^26), 0 for none (default 0).

- seed:

  `NULL` (the draws follow
  [`set.seed()`](https://rdrr.io/r/base/Random.html)) or a whole number
  from 0.

## Value

A list: `P`, the transition matrix (stages, then `skeletal` and
`mummified`); `N`, the fundamental matrix of the transient stages;
`absorb`, the probability of ending `skeletal` or `mummified` from each
stage; `time`, the expected steps to absorption from each stage;
`start`; `path`, `NULL` or the states of the drawn path.

## Details

With \\k\\ transient stages, \\a = \mathrm{decay}(1 - \mathrm{pres})\\
and \\u = \mathrm{mum} \cdot \mathrm{pres}\\, each transient stage stays
with probability \\1 - a - u\\, advances with \\a\\ and mummifies with
\\u\\. With \\Q\\ the transient block of `P` and \\R\\ its columns into
the two absorbing states (Kemeny and Snell 1960), \$\$N = (I - Q)^{-1},
\qquad B = N R, \qquad t = N \mathbf{1},\$\$ so `N[i, j]` is the
expected visits to stage \\j\\ from \\i\\. The probabilities are chosen
by the user, not estimated from data: the chain is a way to reason about
the stages, not a dating method.

Errors: `pres` or `mum` outside 0 to 1; `decay` not above 0 or above 1;
\\a + u = 0\\ (no stage is ever left); `states` not distinct labels;
`start` not a stage; `steps` outside its range.

**Notation.** Transient stages \\1, \dots, k\\, the absorbing states
skeletal and mummified, \\P\\, \\Q\\, \\R\\, \\N\\ as above.

**Algorithm.** \\N\\ by solving \\(I - Q) N = I\\; the path is drawn
step by step from `P`, until absorption or `steps`.

**Assumptions.** A time-homogeneous Markov chain with the probabilities
given; not estimated, and not a dating method.

## References

Kemeny, J. G. and Snell, J. L. (1960). *Finite Markov Chains*. Van
Nostrand.

## Examples

``` r
tpdmc(pres = 0.4)$absorb
#>          skeletal mummified
#> fresh      0.1296    0.8704
#> bloat      0.2160    0.7840
#> active     0.3600    0.6400
#> advanced   0.6000    0.4000
tpdmc(pres = 0.4, steps = 50, seed = 1)$path
#> [1] "fresh"     "fresh"     "mummified"
```
