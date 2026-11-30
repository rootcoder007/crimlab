# PNG files written byte by byte for the tests: CRC-32 and Adler-32 in
# plain R, the zlib stream by memCompress() or as stored blocks.
wp7crc <- function(r) {
  tab <- vapply(0:255, function(i) {
    c <- i
    for (k in 1:8) {
      k0 <- as.integer(0xEDB88320 - 2^32)
      c <- if (c %% 2 == 1) bitwXor(k0, bitwShiftR(c, 1)) else bitwShiftR(c, 1)
    }
    c
  }, 0L)
  c <- -1L
  for (b in as.integer(r)) {
    c <- bitwXor(tab[bitwAnd(bitwXor(c, b), 255L) + 1L], bitwShiftR(c, 8))
  }
  c <- bitwNot(c)
  v <- if (c < 0) c + 2^32 else c
  as.raw(c(v %/% 2^24, (v %/% 2^16) %% 256, (v %/% 256) %% 256, v %% 256))
}

wp7be <- function(v) as.raw(c(v %/% 2^24, (v %/% 2^16) %% 256,
                             (v %/% 256) %% 256, v %% 256))

wp7adler <- function(r) {
  a <- 1
  b <- 0
  for (x in as.integer(r)) {
    a <- (a + x) %% 65521
    b <- (b + a) %% 65521
  }
  wp7be(b * 65536 + a)
}

wp7chunk <- function(type, data) {
  t <- c(charToRaw(type), data)
  c(wp7be(length(data)), t, wp7crc(t))
}

# A PNG of the raw scanlines `rows` (filter byte + data per row), header
# fields given; zlib by memCompress (stored = FALSE) or one stored block.
wp7png <- function(rows, w, h, bd, ct, plte = NULL, stored = FALSE,
                   il = 0L) {
  z <- if (stored) {
    n <- length(rows)
    c(as.raw(c(0x78, 0x01, 0x01, n %% 256, n %/% 256, 255 - n %% 256,
               255 - n %/% 256)), rows, wp7adler(rows))
  } else {
    memCompress(rows, "gzip")
  }
  hdr <- c(wp7be(w), wp7be(h), as.raw(c(bd, ct, 0, 0, il)))
  c(as.raw(c(137, 80, 78, 71, 13, 10, 26, 10)), wp7chunk("IHDR", hdr),
    if (!is.null(plte)) wp7chunk("PLTE", plte), wp7chunk("IDAT", z),
    wp7chunk("IEND", raw(0)))
}

# Rows of an 8-bit grey matrix with filter 0.
wp7rows8 <- function(m) {
  as.raw(as.vector(rbind(0, t(m))))
}

# Filter the byte rows of B (rows x row bytes) with filter f[r] (0-4),
# bpp bytes per pixel (at least 1), as a PNG encoder does.
wp7filt <- function(B, f, bpp) {
  nb <- ncol(B)
  prev <- integer(nb)
  out <- NULL
  for (r in seq_len(nrow(B))) {
    x <- as.integer(B[r, ])
    a <- c(rep(0L, bpp), x)[seq_len(nb)]
    cc <- c(rep(0L, bpp), prev)[seq_len(nb)]
    pr <- switch(f[r] + 1, 0L, a, prev, (a + prev) %/% 2L, {
      p <- a + prev - cc
      pa <- abs(p - a)
      pb <- abs(p - prev)
      pc <- abs(p - cc)
      ifelse(pa <= pb & pa <= pc, a, ifelse(pb <= pc, prev, cc))
    })
    out <- c(out, f[r], (x - pr) %% 256L)
    prev <- x
  }
  as.raw(out)
}

# Pack integer samples (rows x samples per row) of `bd` bits into bytes.
wp7pack <- function(S, bd) {
  if (bd == 8) return(S)
  if (bd == 16) {
    return(t(apply(S, 1, function(v) as.vector(rbind(v %/% 256, v %% 256)))))
  }
  per <- 8 %/% bd
  t(apply(S, 1, function(v) {
    v <- c(v, rep(0, (-length(v)) %% per))
    m <- matrix(v, per)
    colSums(m * 2^(8 - bd * seq_len(per)))
  }))
}
