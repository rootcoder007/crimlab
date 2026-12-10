#' @srrstats {G1.4} Every exported function is documented with roxygen2.
#' @section Notice of a newer release:
#' Attaching the package in an interactive session says in one line when a
#' newer release exists, with the address to get it from. The page of the
#' latest release is asked for at most once a day, with a limit of two
#' seconds, and the answer is kept in
#' `tools::R_user_dir("crimlab", "cache")`; nothing is sent but that
#' request, nothing about the user or the session is collected, and a
#' failure is silent. A session that is not interactive (a script, a check,
#' a test) never asks. [updchk()] asks once, when called.
#' `options(crimlab.update = FALSE)` (in `.Rprofile`, say), or the
#' environment variable `CRIMLAB_NO_UPDATE_CHECK` set to anything, turns the
#' notice off.
#' @section Data and the network:
#' The package ships no data set beyond fixed reference tables (the
#' carbon intensities of [co2int()], the TRIPOD items, the catalogues of
#' [srchfig()], [trcind()] and [proof()], the presets of [clprep()]) and
#' simulated examples ([polex()], [synfix()]). Requests are made only by
#' the functions that say so on their pages, when called: [fbiget()] and
#' [fbiblk()] (the Crime Data Explorer), [ckanres()] and its companions
#' (publishers' portals), [odls()], [odtab()], [indtabs()] and
#' [indiex()] (the project's open data service), [ovrget()] (one
#' oversight report), [otpyr()] given a key, and [updchk()]. Downloaded
#' tables are cached in `tools::R_user_dir("crimlab", "cache")`; nothing
#' else is written outside the paths the user names.
#'
#' @section Options and environment variables:
#' Every setting that changes what the package does, in one place:
#' \itemize{
#'   \item `FBI_API_KEY`: the api.data.gov key of [fbiget()] and [fbiblk()]
#'     when `key` is not given (sent to api.usa.gov only).
#'   \item `options(crimlab.data = )`: the address of the project's open
#'     data service ([odls()], [odtab()], [indtabs()], [indiex()]).
#'   \item `options(crimlab.dl.dir = )`: the folder the parts of ranged
#'     downloads are kept in between calls (by default `dl` in
#'     `tools::R_user_dir("crimlab", "cache")`, which `R_USER_CACHE_DIR`
#'     moves); it must be the user's own and closed to others (mode 0700).
#'   \item `options(crimlab.opsfile = )` or `CRIMLAB_OPSFILE`: a file of
#'     operations presets ([opspre()]).
#'   \item `options(crimlab.plot = )`: the plotting defaults, set by
#'     [plotopt()].
#'   \item `options(crimlab.examples = TRUE)`: run the examples that are
#'     long or reach the network (off by default).
#'   \item `options(crimlab.update = FALSE)`, `CRIMLAB_NO_UPDATE_CHECK` or
#'     `CRIMLAB_UPDATE_CHECK`: the update notice ([updchk()]).
#'   \item `CRIMLAB_LOCATION` and `CODECARBON_COUNTRY_ISO_CODE`: the place
#'     [dtctloc()] reports.
#'   \item `CRIMLAB_ASCII_ONLY`: set and not empty, text is printed in
#'     ASCII only.
#' }
#' `crimlab.drawblock` and `crimlab.opsship` exist for the package's own
#' tests (a smaller block of draws, another shipped presets file).
#'
#' @keywords internal
#' @useDynLib crimlab, .registration = TRUE
"_PACKAGE"
