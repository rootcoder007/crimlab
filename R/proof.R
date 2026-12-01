#' Machine-checked proofs behind the package
#'
#' Names the 'Lean' theorem each function rests on. The theorems ship with
#' the package: `file` is the path below `system.file(package = "crimlab")`, and
#' each file compiles against 'Mathlib'.
#'
#' A function may rest on several theorems, one row each. The table is
#' fixed in the package (`nrow(proof())` gives the number of theorems of
#' this release); nothing is compiled or checked when it is called.
#'
#' @param fn `NULL` (the default) for every function, or a character
#'   vector of function names; a name with no recorded proof is an error
#'   naming it.
#' @return A data frame of three character columns, one row per theorem,
#'   in the order of the package's table (not of `fn`): `fn` (the
#'   function), `theorem` (the theorem's full Lean name, such as
#'   `Crimlab.Veil.share_sign`) and `file` (the Lean source, as
#'   `lean/Veil.lean`; `system.file(file, package = "crimlab")` gives its path).
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' proof("vodtst")
#' @export
proof <- function(fn = NULL) {
  .Call(C_clab_r_proof, fn)
}
