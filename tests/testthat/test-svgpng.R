# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

doc <- function(body, w = 10, h = 10, bg = TRUE) {
  paste0('<svg xmlns="http://www.w3.org/2000/svg" width="', w,
         '" height="', h, '" viewBox="0 0 ', w, " ", h, '">',
         if (bg) '<rect width="100%" height="100%" fill="#FFFFFF"/>',
         body, "</svg>")
}
# the grey image (pngrd: BT.601 luma in [0, 1]) of a document
grey <- function(s, scale = 1) {
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  svgpng(s, f, scale = scale)
  pngrd(f)$img
}
u32 <- function(b, at) sum(as.integer(b[at + 0:3]) * 256^(3:0))
chunk <- function(b, t) {
  i <- which(b == charToRaw(substr(t, 1, 1)))
  i <- i[vapply(i, function(k) identical(rawToChar(b[k + 0:3]), t), NA)]
  i[1L] + 4L  # the data
}

test_that("the header, pHYs and colour type are as documented", {
  b <- svgpng(doc("", 30, 20), scale = 2)
  expect_identical(b[1:8], as.raw(c(137, 80, 78, 71, 13, 10, 26, 10)))
  expect_identical(attr(b, "size"), c(60L, 40L))
  expect_identical(c(u32(b, 17), u32(b, 21)), c(60, 40))
  expect_identical(as.integer(b[25:26]), c(8L, 2L))  # 8 bits, RGB
  p <- chunk(b, "pHYs")
  expect_identical(c(u32(b, p), u32(b, p + 4), as.integer(b[p + 8])),
                   c(round(192 / 0.0254), round(192 / 0.0254), 1))
  # without a page some pixels are transparent: RGBA
  t <- svgpng(doc('<rect x="1" y="1" width="2" height="2"/>', bg = FALSE))
  expect_identical(as.integer(t[26]), 6L)
  q <- svgpng(doc(""), dpi = 300)
  expect_identical(u32(q, chunk(q, "pHYs")), round(300 / 0.0254))
})

test_that("a filled rectangle covers exactly its pixels", {
  g <- grey(doc('<rect x="2" y="3" width="4" height="5" fill="#000000"/>'))
  want <- matrix(1, 10, 10)
  want[4:8, 3:6] <- 0
  expect_identical(dim(g), c(10L, 10L))
  expect_equal(g, want, tolerance = 0)
})

test_that("a 1-pixel line on a pixel row is one dark row", {
  g <- grey(doc('<path d="M0 5.5H10" stroke="#000000" stroke-width="1"/>'))
  expect_equal(g[6, ], rep(0, 10), tolerance = 0)
  expect_equal(g[-6, ], matrix(1, 9, 10), tolerance = 0)
})

test_that("edge coverage is the area inside, to 1/16 across rows", {
  # half a pixel column: alpha 128/255 over white gives 127/255
  g <- grey(doc('<rect x="2.5" y="0" width="5" height="10"/>'))
  expect_equal(g[5, 3], 127 / 255, tolerance = 1e-12)
  expect_equal(g[5, 8], 127 / 255, tolerance = 1e-12)
  # a line between two rows: half of each
  h <- grey(doc('<path d="M0 5H10" stroke="#000000" stroke-width="1"/>'))
  expect_equal(h[5:6, 4], rep(127 / 255, 2), tolerance = 1e-12)
  # the triangle below the diagonal of pixel (1, 1): area 1/2, within
  # the 1/32 of the 16 sub-scanlines and the rounding to 8 bits
  d <- grey(doc('<path d="M0 0L1 1L0 1Z"/>'))
  expect_lt(abs(d[1, 1] - 0.5), 1 / 32 + 1 / 255)
  expect_equal(d[1, 2], 1)
})

test_that("even-odd and non-zero rules differ on a ring", {
  ring <- 'M1 1H9V9H1Z M3 3H7V7H3Z'
  nz <- grey(doc(paste0('<path d="', ring, '"/>')))
  eo <- grey(doc(paste0('<path d="', ring, '" fill-rule="evenodd"/>')))
  expect_equal(nz[5, 5], 0)
  expect_equal(eo[5, 5], 1)
  expect_equal(eo[2, 2], 0)
})

test_that("text is drawn at its anchor, rotated when asked", {
  ink <- function(g) which(g < 0.5, arr.ind = TRUE)
  m <- ink(grey(doc('<text x="50" y="30" text-anchor="middle"
    font-size="20">Hd</text>', 100, 40)))
  expect_gt(nrow(m), 20)
  expect_lt(abs(mean(range(m[, 2])) - 50.5), 2)  # centred on x = 50
  expect_lte(max(m[, 1]), 31)                     # above the baseline
  e <- ink(grey(doc('<text x="90" y="30" text-anchor="end"
    font-size="20">Hd</text>', 100, 40)))
  expect_lt(abs(max(e[, 2]) - 90), 3)
  r <- ink(grey(doc('<text transform="translate(20 50) rotate(-90)"
    text-anchor="middle" font-size="16">Rate</text>', 40, 100)))
  expect_gt(diff(range(r[, 1])), 2 * diff(range(r[, 2])))  # runs up
  expect_lt(abs(mean(range(r[, 1])) - 50.5), 3)
  # bold is thicker; a character outside ASCII is a box, not nothing
  n1 <- nrow(ink(grey(doc('<text x="5" y="30" font-size="20">l</text>',
                           40, 40))))
  n2 <- nrow(ink(grey(doc(paste0('<text x="5" y="30" font-size="20"',
    ' font-weight="bold">l</text>'), 40, 40))))
  expect_gt(n2, n1)
  expect_gt(nrow(ink(grey(doc('<text x="5" y="30" font-size="20">&#955;</text>',
                              40, 40)))), 10)
})

test_that("dashes leave gaps, clip paths cut, opacity mixes", {
  g <- grey(doc(paste0('<path d="M0 5.5H40" stroke="#000000"',
    ' stroke-width="1" stroke-dasharray="4 4"/>'), 40, 10))
  expect_equal(g[6, 1:4], rep(0, 4))
  expect_equal(g[6, 5:8], rep(1, 4))
  expect_equal(g[6, 9:12], rep(0, 4))
  c <- grey(doc(paste0('<clipPath id="k"><rect x="0" y="0" width="5"',
    ' height="10"/></clipPath><g clip-path="url(#k)"><rect width="10"',
    ' height="10"/></g>')))
  expect_equal(c[5, 1:5], rep(0, 5))
  expect_equal(c[5, 6:10], rep(1, 5))
  o <- grey(doc('<rect width="10" height="10" fill-opacity="0.5"/>'))
  expect_equal(o[5, 5], 127 / 255, tolerance = 1e-12)
})

test_that("the image reads back the same with png::readPNG", {
  skip_if_not_installed("png")
  s <- doc(paste0('<rect x="2" y="2" width="12" height="6" fill="#2f72b8"/>',
    '<circle cx="15" cy="12" r="4" fill="#c9661f"/>',
    '<text x="2" y="18" font-size="6">ab</text>'), 20, 20)
  b <- svgpng(s, scale = 1)
  a <- png::readPNG(as.vector(b))
  expect_identical(dim(a), c(20L, 20L, 3L))
  expect_equal(a[5, 5, ], c(0x2f, 0x72, 0xb8) / 255)
  expect_equal(a[12, 15, ], c(0xc9, 0x66, 0x1f) / 255)
  luma <- 0.299 * a[, , 1] + 0.587 * a[, , 2] + 0.114 * a[, , 3]
  expect_equal(grey(s), luma, tolerance = 1e-12)
})

test_that("bytes are the same every time; files and refusals", {
  s <- doc('<path d="M1 9L5 1L9 9" fill="none" stroke="#000" stroke-width="1.5"
    stroke-linejoin="round" stroke-linecap="round"/>')
  expect_identical(svgpng(s), svgpng(s))
  f <- tempfile(fileext = ".svg")
  writeLines(s, f)
  expect_identical(svgpng(f), svgpng(s))
  unlink(f)
  expect_error(svgpng(s, scale = 0), "scale")
  expect_error(svgpng(s, dpi = 0), "dpi")
  expect_error(svgpng("<p>no svg</p>"), "no <svg> root")
  expect_error(svgpng(doc("", 4000, 4000), scale = 2), "2\\^25")
  expect_error(svgpng(c("<svg/>", "<svg/>")), "one string")
  expect_error(svgpng("nosuchfile.svg"), "neither")
})
