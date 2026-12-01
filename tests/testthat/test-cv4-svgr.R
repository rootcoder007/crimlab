# svgpng(): the reader of the SVG subset (src/svgr.cpp), parts that other
# tests do not draw: numbers with exponents, transforms, style keys,
# polylines, entities, comments, CDATA and deep nesting.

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
blk <- '<rect x="2" y="3" width="4" height="5" fill="#000000"/>'
white <- matrix(1, 10, 10)

test_that("numbers with exponents read as their values", {
  g <- grey(doc('<rect x="2e0" y="0.3E+1" width="40e-1" height="5"/>'))
  expect_equal(g, grey(doc(blk)), tolerance = 0)
})

test_that("matrix() and scale() transforms place the rectangle", {
  m <- '<g transform="matrix(1 0 0 1 2 3)"><rect width="4" height="5"/></g>'
  expect_equal(grey(doc(m)), grey(doc(blk)), tolerance = 0)
  s <- paste0('<g transform="scale(2)"><rect x="1" y="1.5" width="2" ',
              'height="2.5"/></g>')
  expect_equal(grey(doc(s)), grey(doc(blk)), tolerance = 0)
  s2 <- paste0('<g transform="scale(2 2)"><rect x="1" y="1.5" width="2" ',
               'height="2.5"/></g>')
  expect_equal(grey(doc(s2)), grey(doc(blk)), tolerance = 0)
})

test_that("an unknown transform function leaves the rest unread", {
  k <- '<g transform="skewX(10)"><rect x="2" y="3" width="4" height="5"/></g>'
  expect_equal(grey(doc(k)), grey(doc(blk)), tolerance = 0)
})

test_that("opacity 0 and stroke-opacity 0 draw nothing", {
  o <- '<rect x="2" y="3" width="4" height="5" style="opacity:0"/>'
  expect_equal(grey(doc(o)), white, tolerance = 0)
  l <- paste0('<path d="M0 5.5H10" stroke="#000000" stroke-width="1" ',
              'style="stroke-opacity:0"/>')
  expect_equal(grey(doc(l)), white, tolerance = 0)
})

test_that("a negative dash turns the dashes off", {
  a <- '<path d="M0 5.5H10" stroke="#000000" stroke-width="1"'
  g <- grey(doc(paste0(a, ' stroke-dasharray="2 -1"/>')))
  expect_equal(g, grey(doc(sprintf("%s/>", a))), tolerance = 0)
  d <- grey(doc(paste0(a, ' style="stroke-dasharray:2 2;',
                       'stroke-dashoffset:1;stroke-miterlimit:8"/>')))
  expect_true(any(d[6, ] == 1))
  expect_true(any(d[6, ] == 0))
})

test_that("polygon, polyline and line draw as the path of their points", {
  pg <- '<polygon points="2,3 6,3 6,8 2,8"/>'
  expect_equal(grey(doc(pg)), grey(doc(blk)), tolerance = 0)
  pl <- '<polyline points="0,5.5 10,5.5" stroke="#000000" fill="none"/>'
  ln <- '<line x1="0" y1="5.5" x2="10" y2="5.5" stroke="#000000"/>'
  expect_equal(grey(doc(pl)), grey(doc(ln)), tolerance = 0)
  expect_equal(grey(doc(ln))[6, ], rep(0, 10), tolerance = 0)
})

test_that("a path stops at a command it does not read", {
  p <- '<path d="M2 3H6V8H2ZQ1 1 2 2"/>'
  expect_equal(grey(doc(p)), grey(doc(blk)), tolerance = 0)
})

test_that("comments, CDATA, processing and DOCTYPE parts are skipped", {
  s <- paste0("<?xml version=\"1.0\"?><!DOCTYPE svg>",
              sub("<svg", "<!-- a -->\n<svg", doc(paste0("<!-- x -->", blk)),
                  fixed = TRUE))
  expect_equal(grey(s), grey(doc(blk)), tolerance = 0)
})

test_that("entities in text read as their characters", {
  tx <- function(s) {
    grey(doc(paste0('<text x="0" y="8" font-size="8">', s, "</text>"),
             w = 40))
  }
  expect_equal(tx("&amp;&lt;&gt;&quot;&apos;"),
               tx("<![CDATA[&<>\"']]>"), tolerance = 0)
  expect_equal(tx("&foo; & b"), tx("<![CDATA[&foo; & b]]>"),
               tolerance = 0)
  expect_equal(tx("&#x1F600;"), tx("&#128512;"), tolerance = 0)
  expect_equal(tx("a \n  b"), tx("a b"), tolerance = 0)
})

test_that("elements nested past 256 levels are not drawn", {
  g <- paste0(strrep("<g>", 260), blk, strrep("</g>", 260))
  expect_equal(grey(doc(g)), white, tolerance = 0)
  # the document is read on after the deep part closes
  expect_equal(grey(doc(paste0(g, blk))), grey(doc(blk)), tolerance = 0)
})
