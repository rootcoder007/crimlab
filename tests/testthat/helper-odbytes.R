# .odbytes(): the bytes of a gzip file, inflated whole by the package's
# inflater (C_clab_r_gunz, src/gunz.h) and refused in odtab()'s words. The
# package reads a table in one pass (.odread()); the tests check the
# inflater itself through this.
.odbytes <- function(b, key, fn) {
  r <- .Call(C_clab_r_gunz, b)
  if (is.integer(r)) .odgzbad(r, key, fn)
  r
}
