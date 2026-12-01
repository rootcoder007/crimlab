# Paternity index

The weight of the DNA evidence that an alleged father is the father of a
child, against an unrelated man, locus by locus and overall. With the
mother's genotype the index uses the allele the child must have received
from the father; without it the index is the parent-child
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md).
Without `mu` there is no allowance for mutation, so one inconsistent
locus gives an index of 0; with `mu` such a locus gets the index of a
single mutation (below). See `proof("patidx")`.

## Usage

``` r
patidx(
  child,
  father,
  freq,
  mother = NULL,
  theta = 0,
  mu = NULL,
  mum = 0,
  steps = 0.9
)
```

## Arguments

- child, father:

  Genotypes: two-column matrices of allele labels, one row per locus, or
  two alleles for one locus.

- freq:

  The population frequencies of the child's alleles, same shape.

- mother:

  `NULL`, or the mother's genotype in the same form. When all the tables
  have row names, their rows are matched to `child` by locus name;
  otherwise by position.

- theta:

  The coancestry coefficient: one number from 0 up to, not including, 1
  (0, the default, ignores population structure).

- mu:

  `NULL` for no mutation, or the paternal mutation rate per locus (one
  value, or one per locus).

- mum:

  The maternal mutation rate per locus (0: maternal mutation not
  considered). Default `0`.

- steps:

  The shares \\s_1, s_2, \dots\\ of mutations of one, two, ... repeat
  steps (the book's example: 0.9 for single steps). Default `0.9`.

## Value

A list: `locus`, a data frame with `locus` and `idx` (`NaN` where the
mother's genotype rules her out as mother); `log10idx`; and `post`, the
probability of paternity at even prior odds.

## Details

With the mother typed, the index at a locus is \$\$\mathrm{PI} =
\frac{X}{Y}, \quad X = \tfrac{1}{4} \sum\_{g \in M} \sum\_{h \in F}
1(\\g, h\\ = C), \quad Y = \tfrac{1}{2} \sum\_{g \in M} p\_{C \setminus
g},\$\$ with \\M\\ and \\F\\ the two alleles of the mother and of the
alleged father, \\C\\ the child's genotype, and \\p\_{C \setminus g}\\
the frequency of the child's other allele when the mother passes \\g\\
(0 when \\g\\ is not in \\C\\). \\X\\ is the chance of the child's
genotype given the mother and the alleged father, \\Y\\ its chance given
the mother and an unrelated man. The combined index is the product over
loci and `post` is \\\mathrm{PI} / (1 + \mathrm{PI})\\, as for
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md).
A probability of paternity at prior odds of 1 is a convention, not a
finding: other priors give other values.

With \\\theta\\ = `theta` above 0 (Weir 2020, sec. 12.2.2.2, Table
12.4), \\X\\ is unchanged and the paternal allele of an unrelated father
is drawn after the four alleles of the mother and the alleged father, by
the sampling formula of
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md):
\$\$Y = \tfrac{1}{2} \sum\_{g \in M} 1(g \in C) \frac{n_y \theta + (1 -
\theta) p_y}{1 + 3\theta}, \quad y = C \setminus g,\$\$ with \\n_y\\ the
copies of \\y\\ among those four alleles. Every row of Table 12.4
follows; the row with mother \\uv\\, child \\uu\\ and alleged father
\\uv\\ prints \\\pi_v\\ where the derivation, and its value \\1/(2
p_u)\\ at \\\theta = 0\\, give \\\pi_u\\. Without the mother, `theta`
goes to
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md).

**Mutation.** With `mu` (and the mother typed), at a locus where the
trio is inconsistent (\\X = 0\\) the numerator counts every way with
exactly one mutation, either the alleged father's allele \\h\\ becoming
the child's paternal allele \\y\\ or the mother's \\g\\ becoming the
child's maternal one, while the denominator keeps its no-mutation value
(Buckleton, Bright and Taylor 2016, ch. 11, "Mutation", pp. 386-390):
\$\$X = \tfrac14 \sum\_{g \in M} \sum\_{h \in F} \big\[1(g = c_1)
\mu^P\_{h \to c_2} + 1(h = c_1) \mu^M\_{g \to c_2}\big\] + (c_1
\leftrightarrow c_2),\$\$ each term only when the allele changes (the
swap is not repeated for a homozygous child). Double mutations and the
\\(1 - \mu)\\ factors are left out, as the book does ("a lot to
complexity" for "very little to accuracy", p. 387); at consistent loci
the index is the one without mutation. The transition probabilities
follow the book's advice when allele-specific rates are unavailable (p.
390): the locus rate times the share of mutations of that step size,
half of it each way, \$\$\mu\_{x \to y} = \mu \\ s_k / 2, \quad k =
\|x - y\|,\$\$ with \\s_k\\ = `steps[k]` (\\k\\ a whole number of
repeats up to `length(steps)`; 0 otherwise, so a microvariant change has
no mutation route), \\\mu\\ = `mu` for the father and `mum` for the
mother. For mother \\A_M A_M\\, alleged father \\A_1 A_2\\ and child
\\A_M A_P\\ this is the book's \$\$\mathrm{PI} \approx \frac{\mu^P\_{A_1
\to A_P} + \mu^P\_{A_2 \to A_P}}{2 p\_{A_P}}\$\$ (p. 388), and for
mother \\ab\\, child \\ac\\, alleged father \\aa\\ its \\(\mu^M\_{a \to
c} + \mu^M\_{b \to c} + \mu^P\_{a \to c}) / p_c\\ (p. 388, after Dawid
et al.). The book's description of the uniform, proportional, decreasing
and stepwise-stationary models of Dawid et al. gives no formulas, so
they are not offered. Alleles must be repeat numbers when `mu` is given;
`mu` with `theta` above 0 is refused (the book's formulas have no
coancestry), and so is `mu` without the mother. The first edition of the
book (2005) was not available to check; the citation is to the second.

Dawid and Mortera (2020, ch. 8, sec. 8.5.2) work a disputed paternity
case at marker D7S820 (likelihood ratio 3.01, which this function
reproduces); Weir (2020, ch. 12, Table 12.4) gives the paternity index
for structured populations, with \\\theta\\.

## Setting and notation

At each locus \\C\\, \\M\\, \\F\\ the genotypes of the child, the mother
(`mother`) and the alleged father (`father`), \\p_y\\ the frequency of
allele \\y\\ (`freq`, of the child's alleles), \\\theta\\; \\X\\, \\Y\\
and \\\mathrm{PI} = X / Y\\ as above.

## Algorithm

A closed form at each locus (the sums run over the two alleles of each
parent); the product as a sum of base-10 logarithms.

## Assumptions

The mother is the child's mother; the alternative father is unrelated to
the alleged one; Mendelian transmission without mutation; independent
loci and frequencies known without error.

## References

Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence:
Statistical Genetics for Forensic Scientists*. Sinauer Associates,
Sunderland, MA. Chapter 7.

Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
*Handbook of Forensic Statistics*, chapter 8. Chapman and Hall/CRC, Boca
Raton.
[doi:10.1201/9780367527709-8](https://doi.org/10.1201/9780367527709-8)

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman
and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

Buckleton, J. S., Bright, J.-A. and Taylor, D. (eds.) (2016). *Forensic
DNA Evidence Interpretation*, 2nd ed. CRC Press, Boca Raton. Chapter 11,
Parentage testing: "Mutation", pp. 386-390. ISBN 978-1-4822-5892-9
(eBook).

## See also

[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md).

## Examples

``` r
patidx(child = c(12, 14), father = c(14, 15), freq = c(0.1, 0.2),
       mother = c(12, 12))
#> $locus
#>   locus idx
#> 1     1 2.5
#> 
#> $log10idx
#> [1] 0.39794
#> 
#> $post
#> [1] 0.7142857
#> 
patidx(child = c(12, 12), father = c(12, 12), freq = c(0.1, 0.1),
       mother = c(12, 12), theta = 0.03)$locus
#>   locus      idx
#> 1     1 5.023041
# an apparent one-step paternal mutation, rate 0.002
patidx(child = c(12, 14), father = c(15, 16), freq = c(0.1, 0.2),
       mother = c(12, 12), mu = 0.002)$locus
#>   locus     idx
#> 1     1 0.00225
```
