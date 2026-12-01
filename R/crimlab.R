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
#' @keywords internal
#' @useDynLib crimlab, .registration = TRUE
"_PACKAGE"
