# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Named settings of the operations functions: shipped and the user's own
#'
#' Lists the named settings ("presets") that [srfac()], [ptstaf()],
#' [erlstf()] and [rotcov()] accept through their `pre` argument, with the
#' values each sets and its source, and checks a user's file of settings.
#' Every setting is only a shorthand: the same call with the values given
#' as arguments gives the same result, and an argument given in the call
#' always overrides the preset's value.
#'
#' @section The files:
#' The shipped settings are the rows of `ops.tsv` in the installed
#' package's `presets` folder; a user's own are rows of a file of the same
#' layout, named by the argument `pfile` of each function, or else by the
#' option `crimlab.opsfile` (R) or the environment variable
#' `CRIMLAB_OPSFILE` (R and every other language). The layout is
#' tab-separated text with the header `preset`, `generic`, `arg`, `value`,
#' `note`, `source` and one row per preset and argument; lines starting
#' with `#` are comments. A `value` is a number, numbers separated by
#' commas (a vector: the on and off run lengths of a rotation, say), or a
#' word (`by` of [erlstf()]). Checked on loading, each refused in words
#' naming the file and line: the header; a `generic` that is not one of
#' the four; an `arg` that the generic does not take; a value that is not
#' numbers where the argument takes numbers; for `runs` of [rotcov()],
#' numbers that are not whole and positive or are not an even count (on
#' and off runs alternate, so the cycle closes after an off run); the same
#' preset and argument twice in one file. A user's preset with the name of
#' a shipped one replaces it (all its rows), with a message.
#'
#' @section What is shipped, and why:
#' Only settings that a source defines. [srfac()]: `ww8`, `ww10`, `ww12`
#' (shift length and hours off of Wilson and Weiss 2014, tables 3.5 to
#' 3.7, notional data the report gives for illustration) and `pam93` (the
#' Police Allocation Manual's worksheet 8.2 example). [ptstaf()]: `iacp`
#' (one third of time on calls, the IACP model as Wilson and Weiss 2014,
#' p. 35 report it), `delaware` (25 per cent and a relief factor of 1.8,
#' their Delaware, Ohio example), `icma60` (the 60 per cent saturation
#' index and the 25 per cent of officers unavailable of McCabe's ICMA
#' paper). [erlstf()]: `nena15` and `nena20` (90 per cent of 9-1-1 calls
#' answered within 15 seconds, 95 per cent within 20, of
#' NENA-STA-020.2-2026, with `t` in hours: rates per hour). [rotcov()]:
#' `amd5x8`, `jax10`, `pd7x8`, `pd4x12`, schedules described in Amendola
#' et al. (2011) (patterns and pages on the [rotcov()] page). Names such as
#' "Pitman", "2-2-3", "DuPont" or "Panama" are used for different patterns
#' by different agencies and no source at hand defines them: they are not
#' shipped, and [rotcov()]'s help shows them as explicit patterns.
#'
#' Errors: `generic` not one of the four; the refusals of loading above.
#'
#' @param generic `NULL` (all), or the function whose settings to list.
#' @param pfile `NULL`, or a user's file of settings (see the section);
#'   left `NULL`, the option `crimlab.opsfile` or the environment variable
#'   `CRIMLAB_OPSFILE` names it when set.
#' @return A data frame with a row per preset and argument: `preset`,
#'   `generic`, `arg`, `value` (as text), `note`, `source`, `from`
#'   (`"shipped"` or `"user"`).
#' @references
#'   Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
#'   Police Staffing and Allocation*. Office of Community Oriented Policing
#'   Services, U.S. Department of Justice. ISBN 978-1-932582-60-4.
#'
#'   Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
#'   Guide*, version M3.0. National Highway Traffic Safety
#'   Administration. NCJ 154019.
#'
#'   McCabe, J. (undated; the ICMA file is dated November 2013). *An
#'   Analysis of Police Department Staffing: How Many
#'   Officers Do You Really Need?* ICMA Center for Public Safety
#'   Management white paper.
#'
#'   Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka,
#'   M. (2011). *The Impact of Shift Length in Policing on Performance,
#'   Health, Quality of Life, Sleep, Fatigue, and Extra-Duty Employment*.
#'   Final report, NIJ award 2005-FS-BX-0057. Police Foundation. NCJ 237330.
#'
#'   National Emergency Number Association (2026). *NENA Standard for 9-1-1
#'   Call Processing*, NENA-STA-020.2-2026.
#' @seealso [srfac()], [ptstaf()], [erlstf()], [rotcov()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' opspre("srfac")
#' # a user's own rotation and relief settings
#' f <- tempfile(fileext = ".tsv")
#' writeLines(c("preset\tgeneric\targ\tvalue\tnote\tsource",
#'              "our223\trotcov\truns\t2,2,3,2,2,3\t14 days\tour roster",
#'              "our223\trotcov\tlen\t12\t12-hour shifts\tour roster"), f)
#' opspre("rotcov", pfile = f)
#' rotcov(pre = "our223", pfile = f, start = c(7, 7, 19, 19),
#'        off = c(0, 7, 0, 7))$wkh
#' @export
opspre <- function(generic = NULL, pfile = NULL) {
  fn <- "opspre"
  if (!is.null(generic) && !(is.character(generic) && length(generic) == 1L &&
                              generic %in% names(.opsargs()))) {
    .ckstop(fn, "`generic` must be one of %s",
            toString(dQuote(names(.opsargs()), FALSE)))
  }
  d <- .opstab(pfile, fn)
  if (!is.null(generic)) d <- d[d$generic == generic, , drop = FALSE]
  rownames(d) <- NULL
  d
}

# the presets registered in this session by opsreg()
.opsenv <- new.env(parent = emptyenv())

#' Register, remove and write presets of the operations functions in code
#'
#' `opsreg()` registers a named preset for this R session: the values it
#' sets for one of [srfac()], [ptstaf()], [erlstf()] or [rotcov()], used
#' afterwards by name (`pre = "name"`) exactly as a preset of a file;
#' `opsdel()` removes one; `opswr()` writes the session's presets to a
#' file of the layout [opspre()] reads, so that a team can share them
#' (`pfile =`, the option `crimlab.opsfile` or the environment variable
#' `CRIMLAB_OPSFILE`). The values are checked as a file's rows are (see
#' [opspre()]). A session preset with the name of a shipped or file preset
#' takes its place, with a message. Nothing is written outside the file
#' named, and the registry lives only in the package's session state.
#'
#' The same preset can be given four ways with the same result: by its
#' values in the call (the arguments themselves, or `pre =` a named list
#' of them); for one call by `presets =` (a named list of such lists) and
#' `pre =` its name; registered by `opsreg()`; or in a file. In the
#' command line and the other languages, `pre` takes the name or the
#' object of values, `presets` an object of named objects and `pfile` a
#' file (Python keeps a registry of its own, `crimlab.opsreg()`, passed on
#' as `presets`).
#'
#' Errors: `name` not one word; `generic` not one of the four; no values,
#' or a value the generic does not take or that is not numbers (or a word
#' where the argument takes text); `runs` not an even count of whole
#' positive numbers; for `opsdel()`, a name that is not registered; for
#' `opswr()`, nothing registered.
#'
#' @param name The name of the preset: one word.
#' @param generic The function it is for: `"srfac"`, `"ptstaf"`,
#'   `"erlstf"` or `"rotcov"`.
#' @param ... The values, named by argument (`runs = c(2, 2, 3, 2, 2, 3)`,
#'   `len = 12`).
#' @param note,source Free text kept with the preset (one line each).
#' @param file The file to write.
#' @return `opsreg()` and `opsdel()`: the session's presets as
#'   [opspre()] lists them, invisibly; `opswr()`: the file, invisibly.
#' @seealso [opspre()] to list every preset with its values and sources.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' opsreg("our223", "rotcov", runs = c(2, 2, 3, 2, 2, 3), len = 12,
#'        start = 7, note = "the 14-day rotation", source = "our roster")
#' rotcov(pre = "our223")$wkh
#' f <- opswr(tempfile(fileext = ".tsv"))
#' rotcov(pre = "our223", pfile = f)$wkh
#' opsdel("our223")
#' @export
opsreg <- function(name, generic, ..., note = "", source = "") {
  fn <- "opsreg"
  .opsregck(name, generic, note, source, fn)
  d <- .opslist(name, generic, list(...), note, source, fn, "session")
  old <- .opstab(NULL, fn)
  if (name %in% old$preset) {
    message(fn, ": the session's preset ", name, " replaces the ",
            old$from[match(name, old$preset)], " one")
  }
  r <- .opsenv$rows
  .opsenv$rows <- rbind(r[!r$preset %in% name, , drop = FALSE], d)
  invisible(.opsenv$rows)
}

#' @rdname opsreg
#' @export
opsdel <- function(name) {
  r <- .opsenv$rows
  if (!is.character(name) || length(name) != 1L || is.null(r) ||
        !name %in% r$preset) {
    .ckstop("opsdel", "no preset %s is registered in this session",
            if (is.character(name)) paste(name) else "of that name")
  }
  .opsenv$rows <- r[r$preset != name, , drop = FALSE]
  invisible(.opsenv$rows)
}

#' @rdname opsreg
#' @export
opswr <- function(file) {
  r <- .opsenv$rows
  if (is.null(r) || !nrow(r)) .ckstop("opswr", "no preset is registered")
  writeLines(c("preset\tgeneric\targ\tvalue\tnote\tsource",
               paste(r$preset, r$generic, r$arg, r$value, r$note, r$source,
                     sep = "\t")), file)
  invisible(file)
}

#' The arguments a preset may set, by function; TRUE for those that take text.
#' @noRd
.opsargs <- function() {
  list(srfac = c(len = FALSE, off = FALSE, aww = FALSE, days = FALSE,
                 cover = FALSE, posts = FALSE, wage = FALSE, otx = FALSE,
                 short = FALSE),
       ptstaf = c(tpc = FALSE, bkup = FALSE, plen = FALSE, days = FALSE,
                  share = FALSE, srf = FALSE),
       erlstf = c(mu = FALSE, tgt = FALSE, t = FALSE, by = TRUE,
                  pat = FALSE, cmax = FALSE),
       rotcov = c(pat = FALSE, runs = FALSE, len = FALSE, start = FALSE,
                  off = FALSE, size = FALSE, need = FALSE))
}

#' The shipped file: in the installed package, or (a source tree) the
#' option crimlab.opsship.
#' @noRd
.opsship <- function() {
  f <- system.file("presets", "ops.tsv", package = "crimlab")
  if (!nzchar(f)) f <- getOption("crimlab.opsship", "")
  f
}

#' The user's file: the argument, else the option, else the environment.
#' @noRd
.opsuser <- function(pfile) {
  if (!is.null(pfile)) return(pfile)
  o <- getOption("crimlab.opsfile", "")
  if (nzchar(o)) return(o)
  e <- Sys.getenv("CRIMLAB_OPSFILE", "")
  if (nzchar(e)) e else NULL
}

#' The path of a settings file: one string, of a file that exists.
#' @noRd
.opsfile <- function(f, fn) {
  if (!is.character(f) || length(f) != 1L || is.na(f)) {
    .ckstop(fn, "`pfile` must be the path of one settings file")
  }
  if (!file.exists(f)) .ckstop(fn, "the settings file %s does not exist", f)
  invisible(f)
}

#' Rows of one settings file, checked.
#' @noRd
.opsread <- function(f, fn, who) {
  .opsfile(f, fn)
  ln <- readLines(f, warn = FALSE, encoding = "UTF-8")
  keep <- nzchar(ln) & !startsWith(ln, "#")
  no <- which(keep)
  ln <- ln[keep]
  hd <- c("preset", "generic", "arg", "value", "note", "source")
  if (!length(ln) || !identical(strsplit(ln[1L], "\t", fixed = TRUE)[[1L]],
                                hd)) {
    .ckstop(fn, "%s: the first line must be the header %s", f,
            paste(hd, collapse = " "))
  }
  rows <- lapply(seq_along(ln)[-1L], function(i) {
    v <- strsplit(ln[i], "\t", fixed = TRUE)[[1L]]
    where <- sprintf("%s, line %d", f, no[i])
    if (length(v) > 6L || !length(v) || !nzchar(v[1L])) {
      .ckstop(fn, "%s: a row must have a preset name and at most 6 fields",
              where)
    }
    .opsrow(c(v, rep("", 6L - length(v))), where, fn, who)
  })
  .opsbind(rows, f, fn)
}

#' One row (preset, generic, arg, value, note, source) checked; `where`
#' names it in a refusal.
#' @noRd
.opsrow <- function(v, where, fn, who) {
  ag <- .opsargs()
  if (!v[2L] %in% names(ag)) {
    .ckstop(fn, "%s: `generic` must be one of %s", where,
            toString(names(ag)))
  }
  a <- ag[[v[2L]]]
  if (!v[3L] %in% names(a)) {
    .ckstop(fn, "%s: %s takes no argument `%s` from a preset", where,
            v[2L], v[3L])
  }
  if (!a[[v[3L]]]) {
    x <- .num17(v[4L])
    if (!length(x) || anyNA(x)) {
      .ckstop(fn, "%s: the value of `%s` must be numbers", where, v[3L])
    }
    if (v[3L] == "runs" && (any(x <= 0 | x != round(x)) ||
                              length(x) %% 2L != 0L)) {
      .ckstop(fn, paste("%s: `runs` must be an even number of whole",
                        "positive numbers (on and off runs that close",
                        "the cycle)"), where)
    }
  }
  data.frame(preset = v[1L], generic = v[2L], arg = v[3L], value = v[4L],
             note = v[5L], source = v[6L], from = who,
             stringsAsFactors = FALSE)
}

#' Rows bound into a table, refusing a preset that sets an argument twice.
#' @noRd
.opsbind <- function(rows, f, fn) {
  d <- do.call(rbind, rows)
  if (is.null(d)) {
    d <- data.frame(preset = character(0), generic = character(0),
                    arg = character(0), value = character(0),
                    note = character(0), source = character(0),
                    from = character(0))
  }
  k <- paste(d$preset, d$arg)
  if (anyDuplicated(k)) {
    .ckstop(fn, "%s: preset %s sets `%s` twice", f,
            d$preset[anyDuplicated(k)], d$arg[anyDuplicated(k)])
  }
  d
}

#' Shipped, user-file and session rows together; a later source replaces
#' an earlier one's preset of the same name.
#' @noRd
.opstab <- function(pfile, fn) {
  s <- .opsship()
  d <- if (nzchar(s)) .opsread(s, fn, "shipped") else .opsbind(list(), "", fn)
  u <- .opsuser(pfile)
  if (!is.null(u)) {
    du <- .opsread(u, fn, "user")
    rep <- intersect(unique(du$preset), d$preset)
    if (length(rep)) {
      message(fn, ": the user's preset ", toString(rep),
              " replaces the shipped one")
    }
    d <- rbind(d[!d$preset %in% du$preset, , drop = FALSE], du)
  }
  ds <- .opsenv$rows
  if (!is.null(ds) && nrow(ds)) {
    d <- rbind(d[!d$preset %in% ds$preset, , drop = FALSE], ds)
  }
  d
}

#' Rows of a preset given in code: a named list of values for generic g.
#' @noRd
.opslist <- function(name, g, v, note, source, fn, who) {
  if (!is.list(v) || !length(v) || is.null(names(v)) ||
        !all(nzchar(names(v)))) {
    .ckstop(fn, "preset %s must be a named list of values", name)
  }
  rows <- lapply(names(v), function(k) {
    x <- v[[k]]
    if (!(is.numeric(x) || is.character(x)) || !length(x) || anyNA(x)) {
      .ckstop(fn, "preset %s: `%s` must be numbers or a word", name, k)
    }
    .opsrow(c(name, g, k, paste(format(x, digits = 17, trim = TRUE),
                                collapse = ","), note, source),
            sprintf("preset %s", name), fn, who)
  })
  .opsbind(rows, sprintf("preset %s", name), fn)
}

#' The values a preset sets for generic fn, as a named list (numbers, or
#' text for the arguments that take it).
#' @noRd
.opsvals <- function(pre, pfile, fn, presets = NULL) {
  if (is.list(pre)) {
    d <- .opslist("(inline)", fn, pre, "", "", fn, "inline")
  } else {
    if (!is.character(pre) || length(pre) != 1L || is.na(pre)) {
      .ckstop(fn, "`pre` must be the name of a preset or a named list")
    }
    if (!is.null(presets) && !(is.list(presets) && !is.null(names(presets)))) {
      .ckstop(fn, "`presets` must be a named list of named lists")
    }
    d <- if (pre %in% names(presets)) {
      .opslist(pre, fn, presets[[pre]], "", "", fn, "call")
    } else {
      .opstab(pfile, fn)
    }
  }
  nm <- if (is.list(pre)) "(inline)" else pre
  d <- d[d$preset == nm & d$generic == fn, , drop = FALSE]
  if (!nrow(d)) {
    .ckstop(fn, "there is no preset %s for %s (opspre() lists them)", pre,
            fn)
  }
  ag <- .opsargs()[[fn]]
  v <- lapply(seq_len(nrow(d)), function(i) {
    if (ag[[d$arg[i]]]) d$value[i] else
      .num17(d$value[i])
  })
  stats::setNames(v, d$arg)
}

#' Fill the arguments of the calling function that the call did not give
#' from preset pre.
#' @noRd
.opsset <- function(pre, pfile, fn, given, env, presets = NULL) {
  if (is.null(pre)) return(invisible(NULL))
  v <- .opsvals(pre, pfile, fn, presets)
  for (k in setdiff(names(v), given)) assign(k, v[[k]], envir = env)
  invisible(NULL)
}

#' The name, generic, note and source of opsreg() checked.
#' @noRd
.opsregck <- function(name, generic, note, source, fn) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
        !grepl("^[A-Za-z0-9._-]+$", name)) {
    .ckstop(fn, "`name` must be one word (letters, digits, . _ -)")
  }
  if (!is.character(generic) || length(generic) != 1L ||
        !generic %in% names(.opsargs())) {
    .ckstop(fn, "`generic` must be one of %s",
            toString(dQuote(names(.opsargs()), FALSE)))
  }
  one <- function(x, w) {
    if (!is.character(x) || length(x) != 1L || is.na(x) ||
          grepl("[\t\n]", x)) {
      .ckstop(fn, "`%s` must be one line of text", w)
    }
  }
  one(note, "note")
  one(source, "source")
  invisible(NULL)
}

#' Numbers written with 17 significant digits, comma-separated, read back
#' as the doubles they were written from: through the package's JSON
#' reader, which keeps the last bit where R's own reading of such text
#' (Windows on arm64) can miss it; NA where an element is not a number.
#' @noRd
.num17 <- function(s) {
  v <- strsplit(s, ",", fixed = TRUE)[[1L]]
  r <- tryCatch(unlist(.odjson(paste0("[", paste(v, collapse = ","), "]"))),
                error = function(e) NULL)
  if (is.numeric(r) && length(r) == length(v)) {
    return(as.numeric(r))
  }
  suppressWarnings(as.numeric(v))
}
