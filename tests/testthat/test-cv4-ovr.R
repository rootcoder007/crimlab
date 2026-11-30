# ovrtxt(), ovrpar() and ovrsoc(): the parts of the report reader
# (src/ovr.cpp) that the report fixtures do not reach.

sc <- function(rule, cue, alt = "") {
  data.frame(name = "v", rule = rule, cue = cue, alt = alt, sect = "")
}

test_that("numeric entities decode to one to four UTF-8 bytes", {
  expect_identical(ovrtxt("&#65;&#233;&#x4E2D;&#x1F600;", html = TRUE),
                   "Aé中\U0001F600")
})

test_that("a '<' that opens no tag is kept as text", {
  expect_identical(ovrtxt("<p>a < b</p>", html = TRUE), "a < b")
  expect_identical(ovrtxt("<p>a < b > c</p>", html = TRUE), "a < b > c")
})

test_that("a no-break space reads as a space, in HTML and in plain text", {
  expect_identical(ovrtxt("<p>a b</p>", html = TRUE), "a b")
  expect_identical(ovrtxt("a b", html = FALSE), "a b")
})

test_that("the tag rule reads no., n-degree and n-ordinal numbers", {
  x <- "Case no. 12 and Case n° 30 and Case nº 9."
  expect_identical(ovrpar(x, sc("tag", "Case"))$v, 30L)
})

test_that("the num rule reads number words and refuses other words", {
  expect_identical(ovrpar("Officers: three", sc("num", "Officers"))$v, 3L)
  expect_identical(ovrpar("Officers: several", sc("num", "Officers"))$v,
                   NA_integer_)
})

test_that("the prev rule finds nothing above a cue on the first line", {
  expect_identical(ovrpar("Findings\nmore", sc("prev", "Findings"))$v,
                   NA_character_)
})

test_that("the name rule drops a leading article", {
  r <- ovrpar("The Toronto Police Service said", sc("name", "Police Service"))
  expect_identical(r$v, "Toronto Police Service")
})

test_that("the flag rule is TRUE on the cue and NA without it", {
  s <- sc("flag", "injured", "not injured")
  expect_true(ovrpar("he was injured", s)$v)
  expect_identical(ovrpar("nothing here", s)$v, NA)
})

test_that("ovrsoc() counts no subject officials as none", {
  r <- ovrsoc("There were no subject officials in this case.")
  expect_identical(r$count, 0L)
  expect_identical(r$rule, 5L)
  expect_match(r$reason, "no subject officials", fixed = TRUE)
})
