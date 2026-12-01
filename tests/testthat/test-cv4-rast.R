# svgpng(): stroking in the rasteriser (src/rast.cpp): dashes, caps,
# joins and closed subpaths.

doc <- function(body, w = 10, h = 10) {
  paste0('<svg xmlns="http://www.w3.org/2000/svg" width="', w,
         '" height="', h, '" viewBox="0 0 ', w, " ", h, '">',
         '<rect width="100%" height="100%" fill="#FFFFFF"/>', body, "</svg>")
}
grey <- function(s) {
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  svgpng(s, f, scale = 1)
  pngrd(f)$img
}
ln <- '<path d="M0 5.5H10" stroke="#000000" stroke-width="1"'

test_that("a dash offset past the first dash starts in the gap", {
  g <- grey(doc(paste0(ln, ' stroke-dasharray="2 2" ',
                       'stroke-dashoffset="3"/>')))
  expect_equal(g[6, ], c(1, 0, 0, 1, 1, 0, 0, 1, 1, 0), tolerance = 0)
})

test_that("dashes too short to draw leave the line solid", {
  g <- grey(doc(paste0(ln, ' stroke-dasharray="0.001 0.001"/>')))
  expect_equal(g, grey(doc(sprintf("%s/>", ln))), tolerance = 0)
})

test_that("a square cap extends the line by half its width", {
  sq <- paste0('<path d="M3 5H7" stroke="#000000" stroke-width="2" ',
               'stroke-linecap="square"/>')
  bt <- '<path d="M2 5H8" stroke="#000000" stroke-width="2"/>'
  expect_equal(grey(doc(sq)), grey(doc(bt)), tolerance = 0)
})

test_that("a zero-length subpath draws only with a round or square cap", {
  z <- '<path d="M5 5L5 5" stroke="#000000" stroke-width="2"'
  expect_equal(grey(doc(sprintf("%s/>", z))), matrix(1, 10, 10), tolerance = 0)
  # a round cap: a dot centred on the point
  g <- grey(doc(paste0(z, ' stroke-linecap="round"/>')))
  expect_lt(min(g), 1)
  expect_equal(g, g[, 10:1], tolerance = 1e-12)
  expect_equal(g, g[10:1, ], tolerance = 0.02)  # rows sampled at 1/16
  # a square cap: the 2r by 2r square centred on the point
  s <- grey(doc(paste0(z, ' stroke-linecap="square"/>')))
  expect_equal(s, grey(doc('<rect x="4" y="4" width="2" height="2"/>')),
               tolerance = 0)
})

test_that("a bevel join covers less than a miter join", {
  pl <- '<path d="M1 8L5 2L9 8" fill="none" stroke="#000000" stroke-width="2"'
  mi <- grey(doc(sprintf("%s/>", pl)))
  bv <- grey(doc(paste0(pl, ' stroke-linejoin="bevel"/>')))
  expect_gt(sum(bv), sum(mi))
})

test_that("a closed subpath ending on its start is the same polygon", {
  a <- '<path d="M2 3H6V8H2V3Z" fill="none" stroke="#000000"/>'
  b <- '<path d="M2 3H6V8H2Z" fill="none" stroke="#000000"/>'
  expect_equal(grey(doc(a)), grey(doc(b)), tolerance = 0)
})
