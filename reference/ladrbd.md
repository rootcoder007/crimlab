# The Ladder leaderboard

Releases a submission's holdout loss only when it beats the best loss
released so far by more than a margin, rounded to that margin, and
otherwise releases the previous best again (Blum and Hardt 2015): the
mechanism that keeps a leaderboard, or a team comparing many versions of
a risk tool on one holdout set, from overfitting the holdout.

## Usage

``` r
ladrbd(loss, eta = 0.01)
```

## Arguments

- loss:

  The submissions' holdout losses, in order: finite numbers.

- eta:

  The margin: one positive number. Default `0.01`.

## Value

An object of class `ladrbd`, a list: `tab`, a data frame with one row
per submission (`t`, `loss`, `released`, `new`); `best`, the last
released value; `eta`.

## Mechanism

Losses \\L_1, \dots, L_T\\ of the submissions in order (`loss`, each
computed on the same holdout set) and a margin \\\eta \> 0\\ (`eta`).
With \\R_0 = \infty\\ and \\\[x\]\_\eta = \eta\\ \mathrm{round}(x /
\eta)\\, \$\$R_t = \begin{cases} \[L_t\]\_\eta & L_t \< R\_{t-1} - \eta,
\\ R\_{t-1} & \text{otherwise,} \end{cases}\$\$ and \\R_t\\ is released
after submission \\t\\ (`released`; `new` is `TRUE` when it changed).
The first submission is always released (rounded). Blum and Hardt (2015)
show that the released values track the best true loss among the
submissions with an error that grows only slowly with the number of
adaptive submissions.

## What is not done

The parameter-free variant of Blum and Hardt (which sets the margin by a
paired test on the per-case losses) is not implemented.
[`round()`](https://rdrr.io/r/base/Round.html) is R's (an exact half
goes to the even multiple).

## Algorithm

One pass over the submissions, the recursion above.

## Assumptions

The guarantee of Blum and Hardt assumes a holdout set drawn
independently of the submissions and losses bounded in \\\[0, 1\]\\; the
mechanism itself needs neither.

## References

Blum, A. and Hardt, M. (2015). The Ladder: a reliable leaderboard for
machine learning competitions. *Proceedings of the 32nd International
Conference on Machine Learning*, PMLR 37, 1006-1014.

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`ldasrc()`](https://rootcoder007.github.io/crimlab/reference/ldasrc.md).

## Examples

``` r
ladrbd(c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
#> ladrbd: 6 submissions, eta 0.01, best released 0.2
#>  t  loss released   new
#>  1 0.300     0.30  TRUE
#>  2 0.290     0.30 FALSE
#>  3 0.295     0.30 FALSE
#>  4 0.250     0.25  TRUE
#>  5 0.249     0.25 FALSE
#>  6 0.200     0.20  TRUE
```
