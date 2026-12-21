# Seal the folder of a case and check it

`custkey()` makes a signing key, `custseal()` signs a list of every file
in a folder, `custchk()` checks the folder against its seal, and
`custrep()` writes that check as a page for the case file.

## Usage

``` r
custkey(tool = NULL)

custseal(dir, key, tables = NULL, inputs = NULL)

custchk(dir, pub, inputs = NULL)

custrep(path, dir, pub, inputs = NULL, title = "Record of a case")
```

## Arguments

- tool:

  `NULL` for the first that is installed, or `"noqtis"` or
  `"rmoriebricklayer"`.

- dir:

  the folder.

- key:

  the key of `custkey()`, to be kept secret and outside the folder.

- tables:

  `NULL`, or a list of tables that carry the record of what was read
  (the attribute `"prov"`).

- inputs:

  `NULL`, or the paths of the sealed folders this one was made from. For
  `custchk()`, the current locations of every folder in the lineage.
  Each is matched to a record by basename and seal hash; one that is not
  given is reported as not checked, which fails the check.

- pub:

  the public key the seal must be by: `key$pub`, or the key. It is given
  to the verifier separately from the folder.

- path:

  the file to write, outside the folder.

- title:

  the title of the page.

## Value

`custkey()` a list of `tool`, `pub` (the public key as text) and the
secret; printing it shows no secret. `custseal()` the paths of the files
written, invisibly. `custchk()` a data frame with a row per check,
`check`, `ok` and `detail`; its attribute `"ok"` is `TRUE` only when
every row is. `custrep()` the same, invisibly. The page holds no time of
its own: the same folder gives the same page.

## Details

The signing is done by the package noqtis or, where that is not
installed, by rmoriebricklayer: each writes its own seal, with the same
algorithm (ML-DSA-65 of FIPS 204), into the folder. `custchk()` uses the
package that made the seal it finds, and stops when that one is not
installed.

`custseal()` first writes `crimlab.csv` into the folder, so that the
seal covers it: a line for each of `tables` (tables read by
[`ingcsv()`](https://rootcoder007.github.io/crimlab/reference/ingcsv.md),
[`ingjdx()`](https://rootcoder007.github.io/crimlab/reference/ingjdx.md)
or
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md),
which carry the SHA-256 of the bytes they came from), naming the file in
the folder that has those bytes, and a line for each of `inputs`
(folders sealed before), holding the SHA-256 of its seal. It refuses a
table whose file is not in the folder, and a folder that has a seal
already. Later work goes into a new folder that names the sealed one in
`inputs`.

Each recorded input is checked recursively with that same public key.
Every generation must be among `inputs`; a missing, ambiguous or cyclic
lineage fails the check. A passed check shows that the files are those
the holder of the key signed. A seal carries no proof of time; both
packages support timestamps from an external authority. Custody of
physical items is outside its scope. The HTML report is informational
only: it is not itself signed or authenticated unless separately
protected.

## References

National Institute of Standards and Technology (2024).
*Module-Lattice-Based Digital Signature Standard*. FIPS 204.
[doi:10.6028/NIST.FIPS.204](https://doi.org/10.6028/NIST.FIPS.204)

## See also

[`ingcsv()`](https://rootcoder007.github.io/crimlab/reference/ingcsv.md),
[`ingjdx()`](https://rootcoder007.github.io/crimlab/reference/ingjdx.md)

## Examples

``` r
if (requireNamespace("rmoriebricklayer", quietly = TRUE)) {
d <- tempfile("case")
dir.create(d)
f <- file.path(d, "scores.csv")
writeLines(c("id,score", "1,0.5", "2,0.7"), f)
x <- ingcsv(f)
k <- custkey()
custseal(d, k, tables = list(x))
attr(custchk(d, k$pub), "ok")
# a changed file fails the check
writeLines(c("id,score", "1,0.5", "2,0.9"), f)
r <- custchk(d, k$pub)
r[!r$ok, ]
}
#>               check    ok                                          detail
#> 16      noqtis:file FALSE                      scores.csv: sha256 differs
#> 24 table:scores.csv FALSE the file is not the one the table was read from
```
