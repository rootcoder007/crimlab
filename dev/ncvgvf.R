# The GVF parameters and 2-year correlations of the NCVS, transcribed from
# the text of the published reports into inst/presets/gvf.tsv and
# inst/presets/gvfrho.tsv (cli/gvf.sh makes cli/gvf.inc of them):
#   Rscript dev/ncvgvf.R GUIDE_APPENDICES TSL_GUIDE TECHDOC16
# GUIDE_APPENDICES: the appendices of Couzens et al., Users' Guide to the
# NCVS Generalized Variance Functions (appendix B, parameters 1993-2014;
# appendix C, tables C-1 to C-4, correlations 1993-2014); TSL_GUIDE:
# Shook-Sa, Couzens and Berzofsky (2015), NCJ 249474 (appendix B.4, the
# parameters 1993-2012, the second printing, checked against the first);
# TECHDOC16: NCVS, 2016: Technical Documentation, NCJ 251442 (appendix G,
# the correlations 2013-2014, 2012-2014, 2014-2015 and 2013-2015). The
# text is the pdftotext -layout output of the reports. Run from the
# package root.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3L)
num <- function(s) as.numeric(gsub(",", "", sub("\\*$", "", s)))
sets <- c("person", "pdom", "property", "propdom")

# Appendix B: "YYYY Parameter Sets", then four rows "k. ... a b c".
pars <- function(f) {
  l <- readLines(f, warn = FALSE)
  yr <- NA
  out <- list()
  for (x in l) {
    m <- regmatches(x, regexec("^\\s*([0-9]{4}) Parameter Sets", x))[[1L]]
    if (length(m)) {
      yr <- as.integer(m[[2L]])
      next
    }
    re <- paste0("^\\s*([1-4])\\. (Overall|Person|Property) .*estimates\\s+",
                 "(-?[0-9.]+)\\s+(-?[0-9,]+)\\s+(-?[0-9.]+)\\s*$")
    m <- regmatches(x, regexec(re, x, ignore.case = TRUE))[[1L]]
    if (length(m)) {
      out[[length(out) + 1L]] <- data.frame(
        year = yr, set = sets[[as.integer(m[[2L]])]], a = m[[4L]],
        b = num(m[[5L]]), c = m[[6L]])
    }
  }
  do.call(rbind, out)
}
g <- pars(a[[1L]])
t2 <- pars(a[[2L]])
stopifnot(nrow(g) == 22L * 4L, identical(sort(unique(g$year)), 1993:2014),
          all(table(g$year) == 4L), nrow(t2) == 20L * 4L)
# every a is negative; with 8 decimals but 2013's domain value (-0.001118)
stopifnot(all(num(g$a) < 0), sum(nchar(sub(".*\\.", "", g$a)) != 8L) == 1L)
k <- merge(g, t2, by = c("year", "set"), suffixes = c("", ".t"))
d <- k[k$a != k$a.t | k$b != k$b.t | k$c != k$c.t, ]
cat("disagreements between the two printings:", nrow(d), "\n")
if (nrow(d)) print(d)
g$a <- num(g$a)
g$c <- num(g$c)

# The row names of the correlation tables, in their order.
rper <- c("personal", "violent", "vcomp", "vatt", "rsa", "rape", "rapec",
          "rapea", "sexasl", "robbery", "robc", "robci", "robcn", "roba",
          "robai", "roban", "assault", "aggasl", "aggci", "agga", "smpasl",
          "smpci", "smpa", "ptheft", "ptc", "pta")
rpro <- c("property", "burglary", "burc", "burf", "buru", "bura", "mvt",
          "mvtc", "mvta", "theft", "thc", "th50", "th249", "th250", "thna",
          "tha")
# A table: its header of year pairs, then rows of a label and numbers
# (a label that wraps continues on a line without numbers).
cors <- function(l, from, to) {
  l <- l[from:to]
  h <- grep("[0-9]{4}1?-[0-9]{4}", l)[[1L]]
  pr <- regmatches(l[[h]], gregexpr("[0-9]{4}1?-[0-9]{4}", l[[h]]))[[1L]]
  pr <- sub("^([0-9]{4})1-", "\\1-", pr)
  rows <- list()
  for (x in l[-seq_len(h)]) {
    v <- regmatches(x, gregexpr("(?<=\\s)-?[0-9]*\\.?[0-9]+\\*?(?=\\s|$)",
                                x, perl = TRUE))[[1L]]
    if (length(v) == length(pr)) {
      rows[[length(rows) + 1L]] <- num(v)
    }
  }
  m <- do.call(rbind, rows)
  colnames(m) <- pr
  m
}
ap <- readLines(a[[1L]], warn = FALSE)
at <- function(p) grep(p, ap)[[1L]]
c1 <- cors(ap, at("Table C-1\\."), at("Table C-2\\.") - 1L)
c2 <- cors(ap, at("Table C-2\\."), at("Table C-3\\.") - 1L)
c3 <- cors(ap, at("Table C-3\\."), at("Table C-4\\.") - 1L)
c4 <- cors(ap, at("Table C-4\\."), length(ap))
stopifnot(nrow(c1) == 26L, nrow(c2) == 26L, nrow(c3) == 16L, nrow(c4) == 16L,
          ncol(c1) == 10L, ncol(c2) == 11L, ncol(c3) == 10L, ncol(c4) == 11L)
td <- readLines(a[[3L]], warn = FALSE)
gi <- grep("^\\f?Appendix G\\. NCVS year-to-year", td)
ge <- grep("^\\*No attempted purse", td)
cg <- cors(td, gi, ge - 1L)
stopifnot(nrow(cg) == 42L, identical(colnames(cg), c("2013-2014",
          "2012-2014", "2014-2015", "2013-2015")))
# the 2013-2014 column printed twice: appendix C and appendix G
dd <- c(c2[, "2013-2014"], c4[, "2013-2014"]) - cg[, "2013-2014"]
cat("2013-2014 correlations differing between appendices C and G:",
    sum(abs(dd) > 1e-12), "\n")
if (any(abs(dd) > 1e-12)) {
  print(data.frame(row = c(rper, rpro), C = c(c2[, "2013-2014"],
        c4[, "2013-2014"]), G = cg[, "2013-2014"])[abs(dd) > 1e-12, ])
}
# appendix G: the later document; its other columns are added
cg <- cg[, c("2012-2014", "2014-2015", "2013-2015")]
m <- rbind(cbind(c1, c2, cg[1:26, ]), cbind(c3, c4, cg[27:42, ]))
stopifnot(!anyDuplicated(colnames(m)), all(abs(m) <= 1), ncol(m) == 24L)
r <- data.frame(crime = c(rper, rpro), m, check.names = FALSE)
cat(nrow(g), "parameter rows,", length(m), "correlations\n")
fmt <- function(x) as.character(signif(x, 15))
w <- function(d, f) {
  d[] <- lapply(d, function(v) if (is.numeric(v)) fmt(v) else v)
  writeLines(c(paste(names(d), collapse = "\t"),
               do.call(paste, c(d, sep = "\t"))), f, useBytes = TRUE)
}
w(g[c("year", "set", "a", "b", "c")], "inst/presets/gvf.tsv")
w(r, "inst/presets/gvfrho.tsv")
