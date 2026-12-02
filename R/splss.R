# splfit(type = "ss"): the exact cubic smoothing spline (src/splss.cpp).

#' splfit() for type "ss": the kernel's fit with the intervals of splfit().
#' @noRd
.splss <- function(y, x, lambda, df, newx, level, fn) {
  if (!is.null(df)) {
    if (!is.null(lambda)) .ckstop(fn, "give `lambda` or `df`, not both")
    df <- .cknum(df, "df", fn, min = 2)
  }
  r <- .sv("splss", list(x = x, y = y, lambda = lambda, df = df,
                         newx = newx))
  n <- length(y)
  rdf <- n - r$df
  s2 <- if (rdf > 1e-8) r$rss / rdf else NA_real_
  tq <- if (rdf > 1e-8) stats::qt(1 - (1 - level) / 2, rdf) else NA_real_
  se <- sqrt(s2 * r$lev)
  fit <- data.frame(x = x, y = y, fit = r$fit, se = se, lo = r$fit - tq * se,
                    hi = r$fit + tq * se)
  pred <- if (!is.null(newx)) {
    data.frame(x = newx, fit = r$pred, se = NA_real_, lo = NA_real_,
               hi = NA_real_)
  }
  gcv <- if (is.null(lambda) && is.null(df)) {
    data.frame(lambda = r$grid$lambda, edf = r$grid$df, gcv = r$grid$gcv)
  }
  list(fit = fit, pred = pred, coef = r$f, edf = r$df, sigma = sqrt(s2),
       lambda = r$lambda, gcv = gcv, knots = r$knots, type = "ss")
}
