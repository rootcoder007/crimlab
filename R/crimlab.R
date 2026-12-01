#' @srrstats {G1.4} Every exported function is documented with roxygen2.
#' @section Notice of a newer release:
#' The package makes no request on its own. [updchk()] asks the release
#' page once, when called. A notice at attach is off unless turned on
#' with `options(crimlab.update = TRUE)` before the package is attached
#' (in `.Rprofile`, say), or with the environment variable
#' `CRIMLAB_UPDATE_CHECK` set to `1`, `true`, `yes` or `on`. An
#' interactive session then says in one line when a newer release exists.
#' The page of the latest release is asked for at most once a day, with a
#' limit of two seconds, and the
#' answer is kept in `tools::R_user_dir("crimlab", "cache")`; nothing is
#' sent but that request, and a failure is silent. A session that is not
#' interactive (a script, a check, a test) never asks.
#' `options(crimlab.update = FALSE)`, unsetting the variable, or setting
#' `CRIMLAB_NO_UPDATE_CHECK` turns the notice off again.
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
