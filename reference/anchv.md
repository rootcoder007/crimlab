# Anchoring vignettes

The nonparametric DIF-corrected self-assessment \\C\\ of King et al.
(2004): each respondent's self-rating is placed relative to that
respondent's own ratings of the vignettes, taken in the order the
researcher assumes (the columns of `V`, lowest first). Ties and order
violations among the vignette ratings make \\C\\ an interval \\\[C_s,
C_e\]\\, as defined by Wand, King and Lau (2011).

## Usage

``` r
anchv(y, V, ncat = 5)
```

## Arguments

- y:

  Each respondent's self-rating, `NA` for missing.

- V:

  The respondents' ratings of the vignettes (respondents by vignettes,
  in the assumed order of increasing level), `NA` for missing.

- ncat:

  The number of ordered response categories: every rating must be a
  whole number from 1 to `ncat` (default 5).

## Value

A list of class `anchv`: `scores` (\\C\\, `NA` when it is an interval),
`cs` and `ce` (\\C_s\\ and \\C_e\\, integers from 1 to \\2J + 1\\),
`incons` (logical), `order` (the vignettes by mean rating), `n`
(respondents) and `nvig` (\\J\\).

## Details

**Definition.** For respondent \\i\\ with self-rating \\y_i\\ and
vignette ratings \\z\_{i1}, \dots, z\_{iJ}\\ (the columns of `V`, in the
assumed order of increasing level), the \\2J + 1\\ conditions are
\$\$\begin{aligned} c &= 1: && y_i \< z\_{i1}; \\ c &= 2j: && y_i =
z\_{ij}\\ (j = 1, \dots, J); \\ c &= 2j + 1: && z\_{ij} \< y_i \<
z\_{i,j+1}\\ (j = 1, \dots, J - 1); \\ c &= 2J + 1: && y_i \> z\_{iJ},
\end{aligned}\$\$ and \\C\_{s,i}\\ and \\C\_{e,i}\\ are the smallest and
the largest \\c\\ whose condition holds (at least one always holds).
When the vignette ratings are strictly increasing exactly one holds and
\\C_i = C\_{s,i} = C\_{e,i}\\; otherwise the interval may span several
values (for \\J = 2\\, \\z_2 \< y \< z_1\\ gives \\\[1, 5\]\\). `scores`
is \\C_i\\ when the interval is a single value and `NA` otherwise;
`incons` is `TRUE` when the ratings of respondent \\i\\ are not strictly
increasing across the columns (a tie or an order violation); `order`
lists the vignettes by increasing mean rating over the respondents who
rated them (ties in column order, a vignette rated by no one last), a
check on the assumed order.

**Missing values.** A respondent with a missing self-rating or any
missing vignette rating gets `NA` in `scores`, `cs`, `ce` and `incons`;
drop the vignette columns you do not want first.

**What is not done.** No allocation of interval values to scalar ones
(omission, uniform, censored ordered probit or minimum entropy, Wand,
King and Lau 2011, section 2) and no parametric model (the compound
hierarchical ordered probit).

**Notation.** As above: respondents \\i\\, self-rating \\y_i\\, vignette
ratings \\z\_{ij}\\, \\J\\ vignettes.

**Algorithm.** The conditions are checked for each respondent, a direct
count with no iteration.

## References

King, G., Murray, C. J. L., Salomon, J. A. and Tandon, A. (2004).
Enhancing the validity and cross-cultural comparability of measurement
in survey research. *American Political Science Review*, 98(1), 191-207.
[doi:10.1017/S000305540400108X](https://doi.org/10.1017/S000305540400108X)

Wand, J., King, G. and Lau, O. (2011). anchors: Software for anchoring
vignette data. *Journal of Statistical Software*, 42(3), 1-25.
[doi:10.18637/jss.v042.i03](https://doi.org/10.18637/jss.v042.i03)

## See also

Other scaling:
[`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md),
[`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md),
[`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md),
[`asymds()`](https://rootcoder007.github.io/crimlab/reference/asymds.md),
[`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md),
[`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md),
[`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md),
[`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md),
[`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md),
[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md),
[`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md),
[`cutlns()`](https://rootcoder007.github.io/crimlab/reference/cutlns.md),
[`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md),
[`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md),
[`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md),
[`gproc()`](https://rootcoder007.github.io/crimlab/reference/gproc.md),
[`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md),
[`ipsrec()`](https://rootcoder007.github.io/crimlab/reference/ipsrec.md),
[`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md),
[`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md),
[`irtpst()`](https://rootcoder007.github.io/crimlab/reference/irtpst.md),
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md),
[`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md),
[`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md),
[`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md),
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
[`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md),
[`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md),
[`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md),
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md),
[`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md),
[`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
[`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md),
[`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md),
[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md),
[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md),
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
[`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md),
[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md),
[`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md),
[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md),
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
set.seed(1)
a <- anchv(sample(1:5, 30, TRUE), matrix(sample(1:5, 90, TRUE), 30))
table(a$cs, a$ce)
#>    
#>     1 2 4 5 6 7
#>   1 8 0 1 1 4 1
#>   2 0 2 0 0 0 2
#>   3 0 0 0 0 0 1
#>   4 0 0 0 0 1 0
#>   5 0 0 0 3 0 0
#>   7 0 0 0 0 0 6
```
