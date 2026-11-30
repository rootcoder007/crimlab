# Synthetic inputs of the voice and shoeprint tests (no recordings, no
# photographs): WAV and PNM files written byte by byte.

# A WAV file of the codes `v` (frames by channels), written little-endian.
wp7wav <- function(v, rate = 8000, bits = 16, fmt = 1L, data = TRUE,
                   cut = 0L) {
  v <- as.matrix(v)
  ch <- ncol(v)
  by <- bits %/% 8
  con <- rawConnection(raw(0), "wb")
  w4 <- function(x) writeBin(as.integer(x), con, size = 4, endian = "little")
  w2 <- function(x) writeBin(as.integer(x), con, size = 2, endian = "little")
  body <- as.vector(t(v))
  if (fmt == 3L) {
    pay <- writeBin(as.double(body), raw(), size = by, endian = "little")
  } else if (bits == 8) {
    pay <- as.raw(body + 128)
  } else if (bits == 24) {
    u <- ifelse(body < 0, body + 2^24, body)
    pay <- as.raw(rbind(u %% 256, (u %/% 256) %% 256, u %/% 65536))
  } else {
    pay <- writeBin(as.integer(body), raw(), size = by, endian = "little")
  }
  writeBin(charToRaw("RIFF"), con)
  w4(36 + length(pay))
  writeBin(charToRaw("WAVEfmt "), con)
  w4(16)
  w2(c(fmt, ch))
  w4(c(rate, rate * by * ch))
  w2(c(by * ch, bits))
  if (data) {
    writeBin(charToRaw("data"), con)
    w4(length(pay))
    writeBin(pay[seq_len(length(pay) - cut)], con)
  }
  b <- rawConnectionValue(con)
  close(con)
  f <- tempfile(fileext = ".wav")
  writeBin(b, f)
  f
}

# A PNM file: magic "P2", "P3", "P5" or "P6"; m a matrix (grey) or an
# array rows x cols x 3 (colour) of codes 0..mx.
wp7pnm <- function(m, magic = "P5", mx = 255) {
  d <- dim(m)
  hd <- sprintf("%s\n# synthetic\n%d %d\n%d\n", magic, d[2], d[1], mx)
  if (length(d) == 3L) {
    v <- as.vector(aperm(m, c(3, 2, 1)))
  } else {
    v <- as.vector(t(m))
  }
  f <- tempfile(fileext = ".pnm")
  if (magic %in% c("P2", "P3")) {
    writeLines(c(sub("\n$", "", hd), paste(v, collapse = " ")), f)
  } else {
    pay <- if (mx > 255) {
      as.raw(rbind(v %/% 256, v %% 256))
    } else {
      as.raw(v)
    }
    writeBin(c(charToRaw(hd), pay), f)
  }
  f
}
