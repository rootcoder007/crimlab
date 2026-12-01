# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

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
  expect_equal(d[1, 2], 1, tolerance = testthat_tolerance())
})

test_that("even-odd and non-zero rules differ on a ring", {
  ring <- "M1 1H9V9H1Z M3 3H7V7H3Z"
  nz <- grey(doc(paste0('<path d="', ring, '"/>')))
  eo <- grey(doc(paste0('<path d="', ring, '" fill-rule="evenodd"/>')))
  expect_equal(nz[5, 5], 0, tolerance = testthat_tolerance())
  expect_equal(eo[5, 5], 1, tolerance = testthat_tolerance())
  expect_equal(eo[2, 2], 0, tolerance = testthat_tolerance())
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
  expect_equal(g[6, 1:4], rep(0, 4), tolerance = testthat_tolerance())
  expect_equal(g[6, 5:8], rep(1, 4), tolerance = testthat_tolerance())
  expect_equal(g[6, 9:12], rep(0, 4), tolerance = testthat_tolerance())
  c <- grey(doc(paste0('<clipPath id="k"><rect x="0" y="0" width="5"',
    ' height="10"/></clipPath><g clip-path="url(#k)"><rect width="10"',
    ' height="10"/></g>')))
  expect_equal(c[5, 1:5], rep(0, 5), tolerance = testthat_tolerance())
  expect_equal(c[5, 6:10], rep(1, 5), tolerance = testthat_tolerance())
  o <- grey(doc('<rect width="10" height="10" fill-opacity="0.5"/>'))
  expect_equal(o[5, 5], 127 / 255, tolerance = 1e-12)
})

test_that("the image reads back with the package's own reader", {
  # pngrd() decodes the file svgpng() wrote: the fills come back as their
  # BT.601 luma, 0.299 R + 0.587 G + 0.114 B of the 8-bit values over 255
  s <- doc(paste0('<rect x="2" y="2" width="12" height="6" fill="#2f72b8"/>',
    '<circle cx="15" cy="12" r="4" fill="#c9661f"/>',
    '<text x="2" y="18" font-size="6">ab</text>'), 20, 20)
  g <- grey(s)
  expect_identical(dim(g), c(20L, 20L))
  lum <- function(v) sum(c(0.299, 0.587, 0.114) * v) / 255
  expect_equal(g[5, 5], lum(c(0x2f, 0x72, 0xb8)), tolerance = 1e-12)
  expect_equal(g[12, 15], lum(c(0xc9, 0x66, 0x1f)), tolerance = 1e-12)
  expect_true(all(g >= 0 & g <= 1))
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

# one line of text at font size 14 (1 font unit = 1 pixel), baseline 20
# (s raw: its bytes as they are, through a file, as R strings must be
# valid UTF-8)
txt <- function(s, bold = FALSE, anc = "start", x = 5, w = 40) {
  d <- doc(paste0('<text x="', x, '" y="20" font-size="14" text-anchor="',
                  anc, '"', if (bold) ' font-weight="bold"', ">\001",
                  "</text>"), w, 26)
  if (!is.raw(s)) return(grey(sub("\001", s, d, fixed = TRUE)))
  p <- strsplit(d, "\001", fixed = TRUE)[[1]]
  f <- tempfile(fileext = ".svg")
  on.exit(unlink(f))
  writeBin(c(charToRaw(p[1]), s, charToRaw(p[2])), f)
  grey(f)
}
hx <- function(u) paste0("&#x", sprintf("%X", u), ";", collapse = "")
# the code points the stroke font covers beyond ASCII (spaces apart)
fcov <- c(0xA1:0x17F, setdiff(0x391:0x3C9, 0x3A2), 0x2010:0x2015,
          0x2018:0x201A, 0x201C:0x201E, 0x2020:0x2022, 0x2026, 0x2030,
          0x2032, 0x2033, 0x2039, 0x203A, 0x2070, 0x2071, 0x2074:0x207F,
          0x2080:0x208E, 0x20AC, 0x2190:0x2194, 0x2202, 0x2206:0x2208,
          0x220F, 0x2211, 0x2212, 0x2215, 0x2217, 0x2219, 0x221A, 0x221E,
          0x222B, 0x2248, 0x2260, 0x2261, 0x2264, 0x2265, 0x22C5)

test_that("every covered code point has its own glyph in the em box", {
  box <- txt(hx(0xFFFF))
  for (b in c(FALSE, TRUE)) {
    for (u in fcov) {
      g <- txt(hx(u), bold = b)
      ink <- which(g < 0.9, arr.ind = TRUE)
      expect_gt(nrow(ink), 0, label = sprintf("U+%04X ink", u))
      expect_false(identical(g, box), label = sprintf("U+%04X box", u))
      # rows: cap accents reach 14.5 units over the baseline, tails 3.6
      expect_true(all(ink[, 1] >= 20 - 15 & ink[, 1] <= 20 + 4),
                  label = sprintf("U+%04X rows", u))
    }
  }
})

# letters with a mark above (base -> composed) and below
above <- list(
  A = c(0xC0:0xC5, 0x100, 0x102), a = c(0xE0:0xE5, 0x101, 0x103),
  C = c(0x106, 0x108, 0x10A, 0x10C), c = c(0x107, 0x109, 0x10B, 0x10D),
  D = 0x10E, E = c(0xC8:0xCB, 0x112, 0x114, 0x116, 0x11A),
  e = c(0xE8:0xEB, 0x113, 0x115, 0x117, 0x11B),
  G = c(0x11C, 0x11E, 0x120), g = c(0x11D, 0x11F, 0x121, 0x123),
  H = 0x124, h = 0x125, I = c(0xCC:0xCF, 0x128, 0x12A, 0x12C, 0x130),
  J = 0x134, L = 0x139, l = 0x13A, N = c(0xD1, 0x143, 0x147),
  n = c(0xF1, 0x144, 0x148), O = c(0xD2:0xD6, 0x14C, 0x14E, 0x150),
  o = c(0xF2:0xF6, 0x14D, 0x14F, 0x151), R = c(0x154, 0x158),
  r = c(0x155, 0x159), S = c(0x15A, 0x15C, 0x160),
  s = c(0x15B, 0x15D, 0x161), T = 0x164,
  U = c(0xD9:0xDC, 0x168, 0x16A, 0x16C, 0x16E, 0x170),
  u = c(0xF9:0xFC, 0x169, 0x16B, 0x16D, 0x16F, 0x171), W = 0x174,
  w = 0x175, Y = c(0xDD, 0x176, 0x178), y = c(0xFD, 0xFF, 0x177),
  Z = c(0x179, 0x17B, 0x17D), z = c(0x17A, 0x17C, 0x17E))
below <- list(C = 0xC7, c = 0xE7, S = 0x15E, s = 0x15F, T = 0x162,
              t = 0x163, A = 0x104, a = 0x105, E = 0x118, e = 0x119,
              I = 0x12E, i = 0x12F, U = 0x172, u = 0x173, G = 0x122,
              K = 0x136, k = 0x137, L = 0x13B, l = 0x13C, N = 0x145,
              n = 0x146, R = 0x156, r = 0x157)
# rows 1..k of a and b differ somewhere, rows past k are the same
split <- function(a, b, k, lab) {
  expect_false(identical(a[1:k, ], b[1:k, ]), label = paste(lab, "mark"))
  expect_identical(a[-(1:k), ], b[-(1:k), ], label = paste(lab, "base"))
}

test_that("marks sit clear of the letter: only rows above it change", {
  for (b in c(FALSE, TRUE)) {
    for (l in names(above)) {
      tall <- grepl("[A-Zbdhklt]", l)
      # caps: ink to 10.9 units, marks from 11.3; small: 7.9 and 8.3
      k <- if (tall) 20 - 11 else 20 - 8
      for (u in above[[l]]) split(txt(hx(u), b), txt(l, b), k,
                                  sprintf("U+%04X", u))
    }
    for (l in names(below)) {
      for (u in below[[l]]) {
        g <- txt(hx(u), b)
        e <- txt(l, b)
        expect_identical(g[1:18, ], e[1:18, ], label = sprintf("U+%04X", u))
        expect_false(identical(g, e), label = sprintf("U+%04X", u))
      }
    }
  }
  # dotless i and j carry the marks of i and j
  split(txt(hx(0xED)), txt(hx(0x131)), 12, "U+00ED")
  split(txt(hx(0x135)), txt(hx(0x237)), 12, "U+0135")
})

test_that("e and é differ only above the x-height; widths agree", {
  split(txt(hx(0xE9)), txt("e"), 12, "e acute")
  m <- paste0("M", hx(0xE9), "tis")
  for (b in c(FALSE, TRUE)) {
    # set from the right end: same advance, same pixels below the marks
    split(txt(m, b, "end", 70, 80), txt("Metis", b, "end", 70, 80), 12,
          "Metis")
    split(txt(m, b, "middle", 40, 80), txt("Metis", b, "middle", 40, 80),
          12, "Metis")
  }
})

test_that("ill-formed UTF-8 draws one box per maximal bad part", {
  raw <- function(...) as.raw(c(...))
  bx <- function(k) txt(paste0("a", strrep(hx(0xFFFD), k), "b"), w = 80)
  cases <- list(
    list(c(0xC0, 0xAF), 2),             # overlong: C0 never starts
    list(c(0xE0, 0x80, 0xAF), 3),       # overlong 3-byte form
    list(c(0xED, 0xA0, 0x80), 3),       # a surrogate
    list(c(0xF4, 0x90, 0x80, 0x80), 4), # over 10FFFF
    list(c(0xF5, 0x80), 2),             # F5 never starts
    list(0x80, 1),                   # stray continuation
    list(c(0xE2, 0x82), 1),             # truncated tail
    list(c(0xF0, 0x9F, 0x98), 1),       # truncated tail
    list(c(0xE2, 0x82, 0x41), 1))       # tail cut by an ASCII byte
  for (k in cases) {
    s <- c(charToRaw("a"), raw(k[[1]]), charToRaw("b"))
    want <- if (k[[1]][length(k[[1]])] == 0x41) {
      txt(paste0("a", hx(0xFFFD), "Ab"), w = 80)
    } else {
      bx(k[[2]])
    }
    expect_identical(txt(s, w = 80), want,
                     label = paste(as.character(as.raw(k[[1]])),
                                   collapse = " "))
  }
  # a truncated tail at the very end of the text reads no further
  expect_identical(txt(raw(0x61, 0xF0, 0x9F), w = 80),
                   txt(paste0("a", hx(0xFFFD)), w = 80))
  # well formed: the same as the entity
  expect_identical(txt(raw(0xE2, 0x82, 0xAC)), txt(hx(0x20AC)))
  # an entity for a surrogate is a box too
  expect_identical(txt(hx(0xD800)), txt(hx(0xFFFD)))
})

test_that("<style> rules: names, classes, order, and what is left out", {
  sty <- function(css, body) {
    grey(doc(paste0("<style>", css, "</style>", body)))
  }
  r <- '<rect class="a b" x="2" y="3" width="4" height="5"/>'
  want <- grey(doc('<rect x="2" y="3" width="4" height="5" fill="#000000"/>'))
  white <- matrix(1, 10, 10)
  expect_equal(sty(".a{fill:#000}", r), want, tolerance = 0)
  expect_equal(sty(".b{fill:#000}", r), want, tolerance = 0)
  expect_equal(sty(".c{fill:#000}", r), sty("", r),
      tolerance = testthat_tolerance())  # no class c: black
  # the class over the element name over "*", whatever their order;
  # style="" over the class; the class over the attribute
  expect_equal(sty(".a{fill:none} rect{fill:#000} *{fill:#000}", r), white,
               tolerance = 0)
  expect_equal(sty(".a{fill:none}",
                   sub("/>", ' style="fill:#000"/>', r, fixed = TRUE)),
               want, tolerance = 0)
  expect_equal(sty(".a{fill:none}",
                   sub("/>", ' fill="#000"/>', r, fixed = TRUE)),
               white,
               tolerance = 0)
  # selector lists, comments, CDATA, !important
  expect_equal(sty("<![CDATA[/* x */ p, .a {fill:#000 !important}]]>", r),
               want, tolerance = 0)
  # left out: ids, descendants, pseudo-classes, @-rules with their blocks,
  # unknown properties; the light scheme is drawn
  for (css in c("#q{fill:none}", "g .a{fill:none}", ".a:hover{fill:none}",
                "@media (prefers-color-scheme:dark){.a{fill:none}}",
                "@import url(x.css); .a{font-family:serif;zz:1}")) {
    expect_equal(sty(css, r), sty("", r), tolerance = 0, label = css)
  }
  # a sheet applies to what follows it; broken sheets end quietly
  expect_equal(grey(doc(paste0(r, "<style>.a{fill:none}</style>"))),
               sty("", r), tolerance = 0)
  for (css in c(".a{fill:none", ".a{", "{}}}", "@media{", ".a{{fill:x}}",
                "/*", "<![CDATA[")) {
    expect_identical(dim(sty(css, r)), c(10L, 10L))
  }
  expect_identical(dim(grey(doc("<style>.a{fill:none}"))), c(10L, 10L))
})

test_that("equivalent spellings of one drawing give the same pixels", {
  same <- function(a, b, w = 20) {
    expect_identical(grey(doc(a, w, w)), grey(doc(b, w, w)), label = a)
  }
  # numbers with exponents and signs
  same("<rect x=\"2e0\" y=\"+2\" width=\"0.1e2\" height=\"1E1\"/>",
       "<rect x=\"2\" y=\"2\" width=\"10\" height=\"10\"/>")
  # a line, a polyline and a polygon as their paths
  same("<line x1=\"2\" y1=\"3\" x2=\"17\" y2=\"15\" stroke=\"#000\"/>",
       "<path d=\"M2 3L17 15\" stroke=\"#000\"/>")
  same("<polyline points=\"2,3 17,15 4,16\" fill=\"none\" stroke=\"red\"/>",
       "<path d=\"M2 3L17 15L4 16\" fill=\"none\" stroke=\"red\"/>")
  same("<polygon points=\"2,3 17,15 4,16\"/>", "<path d=\"M2 3 17 15 4 16Z\"/>")
  # a scale as a matrix, and a one-number scale
  r5 <- "<rect width=\"5\" height=\"5\"/>"
  same(paste0("<g transform=\"matrix(2 0 0 2 0 0)\">", r5, "</g>"),
       paste0("<g transform=\"scale(2)\">", r5, "</g>"))
  # opacities multiply; dash offset and miter limit are read
  same("<rect width=\"10\" height=\"10\" fill-opacity=\".5\" opacity=\".5\"/>",
       "<rect width=\"10\" height=\"10\" fill-opacity=\"0.25\"/>")
  same(paste0("<path d=\"M2 10H18\" stroke=\"#000\" stroke-width=\"2\" ",
              "stroke-dasharray=\"4 2\" stroke-dashoffset=\"0\" ",
              "stroke-miterlimit=\"10\" stroke-opacity=\"1\"/>"),
       paste0("<path d=\"M2 10H18\" stroke=\"#000\" stroke-width=\"2\" ",
              "stroke-dasharray=\"4 2\"/>"))
  # comments, processing instructions, CDATA and entities in text
  same("<!-- a note --><?pi x?><text x=\"2\" y=\"15\"><![CDATA[a<b]]></text>",
       "<text x=\"2\" y=\"15\">a&lt;b</text>", w = 40)
  same("<text x=\"2\" y=\"15\">&amp;&quot;&apos;&gt;</text>",
       "<text x=\"2\" y=\"15\">&#38;&#34;&#39;&#62;</text>", w = 40)
  same("<text x=\"2\" y=\"15\">a  \n b</text>",
       "<text x=\"2\" y=\"15\">a b</text>", w = 40)
  # an unknown element is skipped whole, with its children
  same("<foo><rect width=\"9\" height=\"9\"/></foo>", "")
})
