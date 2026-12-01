# Transition matrix between states

The moves of people between states (regions, institutions, security
levels) from their sequence of records: the counts and probabilities of
each move between consecutive records of the same person, the stationary
distribution of the chain (where the population would settle if the
probabilities held), the share of moves that stay in their state, and
the Theil index of the moves between states.

## Usage

``` r
trnmat(state, id, time = NULL)
```

## Arguments

- state:

  The state of each record: labels.

- id:

  The person (or sequence) of each record: labels. Give
  `paste(id, year)` to keep the moves within a year.

- time:

  `NULL` (the order of the rows) or the time of each record: numbers;
  ties keep the order of the rows.

## Value

An object of class `trnmat`, a list: `count` and `prob`, the matrices of
moves from (rows) and to (columns); `pi`, the stationary distribution
(`NA` when a state is never left or it is not unique); and `summ`
(`moves`, `stay`, `theil`).

## Details

With \\n\_{ab}\\ the moves from state \\a\\ to \\b\\, the probabilities
are \\p\_{ab} = n\_{ab} / \sum_c n\_{ac}\\, and the stationary
distribution solves \\\pi P = \pi\\ with \\\sum_a \pi_a = 1\\ (Kemeny
and Snell 1960). `stay` is \\\sum_a n\_{aa} / \sum\_{ab} n\_{ab}\\;
`theil` is the index given below. The chain assumes the next state
depends on the present one only.

**Notation.** States \\a, b = 1, \dots, k\\ (the sorted distinct
labels); a move is a pair of consecutive records of one `id`, in the
order of `time` (of the rows when `time` is `NULL`).

**Algorithm.** One pass counts the moves; \\\pi\\ solves \\\pi (P - I) =
0\\ with \\\sum_a \pi_a = 1\\ by Gaussian elimination with partial
pivoting on \\(P - I)^\top\\ with its last equation replaced by the sum;
it is `NA` when a state has no move out or the solution is not unique
(several closed classes).

**Assumptions.** A first-order, time-homogeneous Markov chain, the same
for every person; a stationary distribution describes the long run only
if the chain is irreducible and the probabilities do not change.

Errors: `state`, `id` or `time` of different lengths or missing; more
than 5000 states.

With \\s\_{ab}\\ the share of the moves between states that go from
\\a\\ to \\b \ne a\\ and \\k\\ the number of states, \$\$\mathrm{theil}
= \sum\_{a \ne b} s\_{ab} \log\left(k (k - 1) s\_{ab}\right),\$\$ over
all \\k (k - 1)\\ pairs, with \\0 \log 0 = 0\\ (Theil 1967): 0 when
every pair carries the same share, \\\log(k (k - 1))\\ when one pair
carries them all.

## References

Kemeny, J. G. and Snell, J. L. (1960). *Finite Markov Chains*. Van
Nostrand.

Theil, H. (1967). *Economics and Information Theory*. North-Holland.

## Examples

``` r
r <- trnmat(c("N", "N", "E", "N", "W", "W", "E", "E"),
            c(1, 1, 1, 2, 2, 2, 3, 3), time = c(1, 2, 3, 1, 2, 3, 1, 2))
r$prob
#>           E         N         W
#> E 1.0000000 0.0000000 0.0000000
#> N 0.3333333 0.3333333 0.3333333
#> W 0.0000000 0.0000000 1.0000000
r$pi
#>  E  N  W 
#> NA NA NA 
```
