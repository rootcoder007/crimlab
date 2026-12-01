#' Candidates for accidentals and wear on a shoeprint
#'
#' Proposes candidate randomly acquired characteristics (accidentals) and
#' wear on a binary shoeprint image in the way of the early
#' ElementAccidentalSensor of Wiesner, Kaplan-Damary, Eltzner and
#' Huckemann (2020, sec. 17.7.3): pixels where a region and the element
#' fitted to it disagree (holes and notches in an element, parts sticking
#' out of it) are accidental candidates; irregularly shaped regions are
#' wear candidates. All are proposals for an examiner to confirm or
#' reject, as the chapter insists. The plot overlays the candidates on the
#' image.
#'
#' @section Setting and notation:
#' Regions \eqn{R_1, \dots, R_K}{R_1, ..., R_K} ([cclab()]). The element
#' \eqn{E_l}{E_l} of region \eqn{R_l}{R_l} is (`shape = "hull"`) the
#' convex hull of its unit pixel squares, or (`"ellipse"`) the ellipse
#' \deqn{E_l = \{p : (p - m_l)^\top S_l^{-1} (p - m_l) \le 4\},}{E_l = {p :
#' (p - m_l)' S_l^-1 (p - m_l) <= 4},}
#' \eqn{m_l}{m_l} the centroid and \eqn{S_l}{S_l} the second moments of
#' the pixel squares (covariance of the centres plus \eqn{I/12}{I / 12}):
#' the ellipse of uniform density with the region's moments. Pixel
#' centres \eqn{p}{p} are tested. Missing pixels \eqn{\{p \in E_l : p
#' \text{ black}\}}{{p in E_l: p black}} and excess pixels \eqn{R_l
#' \setminus E_l}{R_l minus E_l}; each 8-connected group of either kind
#' with at least `minpx` pixels is a candidate, described by its region,
#' type, area, centroid, orientation
#' \deqn{\theta = \tfrac{1}{2} \operatorname{atan2}(2 s_{xy}, s_{xx} -
#' s_{yy})}{theta = atan2(2 s_xy, s_xx - s_yy) / 2}
#' (degrees, counter-clockwise from the rows, \eqn{x}{x} to the right and
#' \eqn{y}{y} upwards) and elongation \eqn{\sqrt{\lambda_1/\lambda_2}}{sqrt(l1
#' / l2)} of its second moments (pixel squares). Location, type and
#' orientation are the features of accidentals the chapter's references
#' record (Stone 2006; Yekutieli et al. 2016). Wear candidates: regions
#' of solidity (area over hull area, [cclab()]) below `swear` and area at
#' least `minwear`.
#'
#' @section Algorithm:
#' Per region, the box of its extent (and of the ellipse) is scanned once
#' and its candidate groups found by flood fill: \eqn{O(\sum_l
#' |\mathrm{box}_l| \cdot |H_l|)}{O(sum of box sizes times hull sizes)}.
#' A black pixel inside the elements of two regions goes to the first.
#'
#' @section Assumptions and limits:
#' This is the coarse first step the chapter describes, which "tends to
#' produce too many tentative accidentals": designed holes, textures and
#' noise are proposed with real damage, and with `"hull"` every concave
#' element (an L, a chevron) yields missing candidates by design. The
#' chapter's element fitting (BoofCV polygon and ellipse fits, the Line
#' Sensor, a library of shape templates) is not reproduced; the hull and
#' moment ellipse are stated simplifications. Nothing here estimates how
#' rare an accidental is or how strongly a match supports a common
#' source: the chapter reports that no validated model or population data
#' exist for that, and that independence assumptions between accidentals
#' and their features are not justified (Kaplan Damary et al. 2018).
#'
#' @param x A [cclab()] result, or a binary image (labelled with `conn`).
#'   For `print()` and `plot()`, a `shacc` result.
#' @param shape `"hull"` or `"ellipse"`, the element fitted to a region
#'   (default `"hull"`).
#' @param minpx Least pixels of a candidate (default 4).
#' @param swear Solidity below which a region is a wear candidate (default 0.8).
#' @param minwear Least area (pixels) of a wear candidate (default 50).
#' @param conn Adjacency used to label a binary image (default 8).
#' @return An object of class `"shacc"`: `acc` (data frame `id`, `region`,
#'   `type` (`"missing"`, `"excess"`), `area`, `row`, `col` (1-based),
#'   `orient`, `elong`), `wear` (the [cclab()] rows of the wear
#'   candidates), `cand` (integer image of candidate ids), `lab`, `shape`.
#' @references
#'   Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
#'   Shoeprints: the path from practice to science. In Banks, D., Kafadar,
#'   K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
#'   Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Sections
#'   17.5-17.7. \doi{10.1201/9780367527709-17}
#'
#'   Kaplan Damary, N., Mandel, M., Wiesner, S., Yekutieli, Y., Shor, Y.
#'   and Spiegelman, C. (2018). Dependence among randomly acquired
#'   characteristics on shoeprints and their features. *Forensic Science
#'   International*, 283, 173-179. \doi{10.1016/j.forsciint.2017.11.038}
#'
#'   Stone, R. S. (2006). Footwear examinations: mathematical
#'   probabilities of theoretical individual characteristics. *Journal of
#'   Forensic Identification*, 56(4), 577-599.
#' @seealso [cclab()], [rgsl()], [shprep()], [thrbin()]
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' # a synthetic tread: two bars, one with a nick and a hole
#' b <- matrix(FALSE, 30, 40)
#' b[5:12, 5:35] <- TRUE
#' b[18:25, 5:35] <- TRUE
#' b[8:9, 15:16] <- FALSE
#' b[18:19, 28:30] <- FALSE
#' a <- shacc(b)
#' a
#' plot(a)
#' @export
shacc <- function(x, shape = c("hull", "ellipse"), minpx = 4, swear = 0.8,
                  minwear = 50, conn = 8) {
  fn <- "shacc"
  shape <- .ckmarg("shape", fn)
  if (!inherits(x, "cclab")) x <- cclab(.shbin(x, "x", fn), conn)
  minpx <- .cknum(minpx, "minpx", fn, whole = TRUE, min = 1, max = 1e9)
  swear <- .cknum(swear, "swear", fn, min = 0, max = 1)
  minwear <- .cknum(minwear, "minwear", fn, min = 0)
  r <- .Call(C_clab_r_shacc, x$lab, nrow(x$reg),
             as.integer(shape == "ellipse"), as.integer(minpx))
  st <- r$st
  acc <- data.frame(id = seq_len(nrow(st)), region = st[, 1],
                    type = c("missing", "excess")[st[, 2]],
                    area = st[, 3], row = st[, 4] + 1, col = st[, 5] + 1,
                    orient = st[, 6], elong = st[, 7])
  g <- x$reg
  wear <- g[g$solid < swear & g$area >= minwear, , drop = FALSE]
  structure(list(acc = acc, wear = wear, cand = r$cand, lab = x$lab,
                 shape = shape), class = "shacc")
}

#' @rdname shacc
#' @inheritParams print.cclab
#' @export
print.shacc <- function(x, ...) {
  cat(sprintf(paste0("%d accidental candidates (%d missing, %d excess; ",
                     "element = %s), %d wear candidates\n"), nrow(x$acc),
              sum(x$acc$type == "missing"), sum(x$acc$type == "excess"),
              x$shape, nrow(x$wear)))
  cat("Candidates only: each must be confirmed or rejected by an examiner.\n")
  if (nrow(x$acc)) print(utils::head(x$acc, 10L), digits = 4)
  invisible(x)
}

#' @rdname shacc
#' @export
plot.shacc <- function(x, ...) {
  .pck(x, "shacc", "lab")
  z <- (x$lab > 0) + 0
  if (nrow(x$acc)) {
    t <- match(x$acc$type, c("missing", "excess"))
    z[x$cand > 0] <- 1 + t[x$cand[x$cand > 0]]
  }
  .shimg(z, col = c("black", "grey70", "red", "dodgerblue"),
         zlim = c(0, 3), ...)
  h <- nrow(x$lab)
  if (nrow(x$acc)) {
    graphics::text(x$acc$col, h + 1 - x$acc$row, x$acc$id, cex = 0.6,
                   col = "yellow", pos = 3)
  }
  if (nrow(x$wear)) {
    graphics::rect(x$wear$cmin - 0.5, h + 0.5 - x$wear$rmax, x$wear$cmax + 0.5,
                   h + 1.5 - x$wear$rmin, border = "orange", lwd = 2)
  }
  invisible(x)
}
