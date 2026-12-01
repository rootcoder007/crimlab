# Risk-assessment family (rsk): the TRIPOD reporting checklist.

#' The TRIPOD checklist for a risk tool
#'
#' Lists the 37 items of the TRIPOD statement for reporting a
#' multivariable prediction model (Collins, Reitsma, Altman and Moons
#' 2015) that apply to a development study, a validation study or both,
#' records where each is reported, and lists those not yet reported. It
#' is a bookkeeping aid for a report on a risk tool (Fazel et al. 2016
#' follow it); it does not judge whether an item is reported adequately.
#'
#' @section The checklist:
#' Each item has an identifier (`"1"` to `"22"`, some split as `"3a"`,
#' `"3b"`), a section of the report, a topic (paraphrased here; the
#' wording of the statement and its explanation and elaboration paper
#' govern), and the studies it applies to: `"D"` (development only:
#' items 10a, 10b, 14a, 14b, 15a, 15b), `"V"` (validation only: 10c,
#' 10e, 12, 13c, 17, 19a) or `"DV"` (both). An item is needed when it
#' applies to `type`; a study that both develops and validates (`"DV"`)
#' needs all 37. An item is reported when `ans` gives it a value other
#' than `NA`, `""` or `FALSE` (the value, such as a page or section,
#' is kept as text; `TRUE` is kept as `"yes"`).
#'
#' @section Conventions:
#' Identifiers in `ans` are matched exactly (case does not matter); an
#' unknown identifier is refused by name. Items in `ans` that do not apply
#' to `type` are kept and marked as not needed.
#'
#' @section What it does not do:
#' It does not read the report, score its quality, or cover the
#' extensions of the statement (for clustered data, for machine learning
#' models, or the 2024 update), whose items differ.
#'
#' @param ans `NULL`, or where each item is reported: a named character
#'   vector or list, names the item identifiers.
#' @param type The study: `"D"` (development, the default), `"V"`
#'   (validation) or `"DV"` (both).
#' @return A list of class `"tripod"`:
#'   \item{tab}{A data frame of 37 rows, one per item in the statement's
#'     order: `item`, `section`, `topic` and `study` (character, as in the
#'     section above), `need` (logical: the item applies to `type`),
#'     `where` (character, the value from `ans`; `NA` when not reported)
#'     and `done` (logical, `!is.na(where)`, whether or not `need`).}
#'   \item{miss}{Character: the identifiers of the items needed and not
#'     reported, in the statement's order.}
#'   \item{type}{As given (one string).}
#'   Worked case: with `type = "D"` and `ans` naming items 1, 10b and 16,
#'   `miss` holds the other 28 of the 31 development items.
#' @references Collins, G. S., Reitsma, J. B., Altman, D. G. and Moons,
#'   K. G. M. (2015). Transparent reporting of a multivariable prediction
#'   model for individual prognosis or diagnosis (TRIPOD): the TRIPOD
#'   statement. *Annals of Internal Medicine*, 162(1), 55-63.
#'   \doi{10.7326/M14-0697}
#'
#'   Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
#'   Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending
#'   on release from prison: derivation and external validation of a
#'   scalable tool. *The Lancet Psychiatry*, 3(6), 535-543.
#'   \doi{10.1016/s2215-0366(16)00103-6}
#' @seealso [optbs()], [lrncmp()], [rskslm()] for the analyses items 10b,
#'   10d and 16 ask about.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' r <- tripod(c("1" = "title", "10b" = "sec. 2.3", "16" = "Table 2"),
#'             type = "D")
#' r$miss
#' @export
tripod <- function(ans = NULL, type = c("D", "V", "DV")) {
  fn <- "tripod"
  type <- .ckmarg("type", fn)
  tb <- .rktpdi()
  wh <- .rktpda(ans, tb$item, fn)
  tb$need <- grepl(type, tb$study, fixed = TRUE) | type == "DV"
  tb$where <- wh
  tb$done <- !is.na(wh)
  out <- list(tab = tb, miss = tb$item[tb$need & !tb$done], type = type)
  class(out) <- "tripod"
  out
}

#' @param x A result of `tripod()`.
#' @inheritParams ctrhon
#' @rdname tripod
#' @export
print.tripod <- function(x, ...) {
  t <- x$tab[x$tab$need, ]
  cat(sprintf("TRIPOD (%s): %d of %d items reported\n", x$type,
              sum(t$done), nrow(t)))
  print(t[, c("item", "section", "topic", "where")], row.names = FALSE)
  invisible(x)
}

#' The items of the TRIPOD checklist: id, section, short topic (in words
#' of this package, not the statement's), and the studies it applies to.
#' @noRd
.rktpdi <- function() {
  i <- c(
    "1", "Title", "development or validation, population, outcome", "DV",
    "2", "Abstract", "summary of objectives, design, results", "DV",
    "3a", "Introduction", "medical or other context and rationale", "DV",
    "3b", "Introduction", "objectives", "DV",
    "4a", "Methods", "design or source of the data", "DV",
    "4b", "Methods", "dates of accrual, follow-up", "DV",
    "5a", "Methods", "setting and number of centres", "DV",
    "5b", "Methods", "eligibility of participants", "DV",
    "5c", "Methods", "treatments or interventions received", "DV",
    "6a", "Methods", "outcome: definition and timing", "DV",
    "6b", "Methods", "blinding of the outcome assessment", "DV",
    "7a", "Methods", "predictors: definition and timing", "DV",
    "7b", "Methods", "blinding of the predictor assessment", "DV",
    "8", "Methods", "how the sample size was arrived at", "DV",
    "9", "Methods", "handling of missing data", "DV",
    "10a", "Methods", "handling of predictors in the analysis", "D",
    "10b", "Methods", "model type, building, internal validation", "D",
    "10c", "Methods", "how predictions were computed", "V",
    "10d", "Methods", "measures of model performance", "DV",
    "10e", "Methods", "model updating", "V",
    "11", "Methods", "risk groups", "DV",
    "12", "Methods", "differences from the development data", "V",
    "13a", "Results", "flow of participants, outcome events", "DV",
    "13b", "Results", "characteristics of participants, missing data", "DV",
    "13c", "Results", "comparison with the development data", "V",
    "14a", "Results", "participants and events in each analysis", "D",
    "14b", "Results", "unadjusted associations", "D",
    "15a", "Results", "the full model", "D",
    "15b", "Results", "how to use the model", "D",
    "16", "Results", "model performance with intervals", "DV",
    "17", "Results", "results of model updating", "V",
    "18", "Discussion", "limitations", "DV",
    "19a", "Discussion", "validation results against development", "V",
    "19b", "Discussion", "overall interpretation", "DV",
    "20", "Discussion", "implications and use", "DV",
    "21", "Other information", "supplementary material", "DV",
    "22", "Other information", "funding", "DV"
  )
  m <- matrix(i, ncol = 4L, byrow = TRUE)
  data.frame(item = m[, 1L], section = m[, 2L], topic = m[, 3L],
             study = m[, 4L], stringsAsFactors = FALSE)
}

#' Where each item is reported (NA when not), from `ans` of tripod().
#' @noRd
.rktpda <- function(ans, items, fn) {
  wh <- rep(NA_character_, length(items))
  if (is.null(ans)) {
    return(wh)
  }
  if (!(is.character(ans) || is.list(ans) || is.logical(ans)) ||
        is.null(names(ans)) || anyNA(names(ans))) {
    .ckstop(fn, "`ans` must be named by the item identifiers")
  }
  k <- match(tolower(names(ans)), items)
  if (anyNA(k)) {
    .ckstop(fn, "`ans` names an item TRIPOD does not have: %s",
            names(ans)[is.na(k)][1L])
  }
  if (anyDuplicated(k)) {
    .ckstop(fn, "`ans` names item %s twice", items[k[duplicated(k)][1L]])
  }
  if (any(lengths(ans) != 1L)) {
    .ckstop(fn, "`ans` must give one value per item")
  }
  v <- vapply(ans, function(a) {
    if (is.na(a) || isFALSE(a)) return(NA_character_)
    if (isTRUE(a)) "yes" else as.character(a)
  }, "")
  v[!is.na(v) & !nzchar(v)] <- NA_character_
  wh[k] <- v
  wh
}
