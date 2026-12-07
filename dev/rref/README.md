# The R reference of the C++ port

`R/` here holds, for every file of `R/` that the C++ port changed, the file
as it was on main before the port (main at 48157edc). These are the pure-R
implementations the C++ replaced. They are not part of the package:
`^dev$` in `.Rbuildignore` keeps them out of every tarball, CRAN's
included, so they cost nothing at check time.

They are kept for two reasons:

- **A fallback.** If a C++ kernel is ever wrong on a platform, the R of the
  same function is here, reviewed and tested, to put back while the kernel
  is fixed.
- **A reference.** `dev/rdiff.R` replays every call that the tests and
  examples make to an exported function on two builds and compares the
  results: main's R (a build of main, or of these files) against the C++.
  Any difference is listed per function and must be explained or fixed
  before a port lands.

```sh
Rscript dev/rdiff.R record LIB_R  cases.rds tests/testthat
Rscript dev/rdiff.R run    LIB_R  cases.rds r.rds
Rscript dev/rdiff.R run    LIB_CPP cases.rds cpp.rds
Rscript dev/rdiff.R cmp    r.rds cpp.rds
```

Do not edit these files to follow later changes to the package: they record
what the C++ was checked against.
