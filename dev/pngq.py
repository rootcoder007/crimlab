#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Shrinks the PNG figures of the CRAN copy of the guides, in place (run by the
# knitr plot hook that dev/cran_merge_vignettes.py writes, when
# dev/cran_build.sh sets CRIMLAB_PNGQ): the colours of an 8-bit palette PNG
# are rounded to multiples of 17 per channel (16 levels: no channel moves by
# more than 8 of 255), equal colours are merged, the palette keeps the
# colours used, the bit depth falls to 1, 2 or 4 where the palette allows,
# and each row takes the filter that compresses best. A full-colour PNG
# (RGB, or opaque RGBA) is rounded the same way and becomes a palette PNG
# when that leaves 256 colours or fewer. Same width, height and figure;
# any other PNG is left as it is.
#   python3 dev/pngq.py FILE.png ...
import struct
import sys
import zlib


def chunks(b):
    i = 8
    while i < len(b):
        n = struct.unpack(">I", b[i:i + 4])[0]
        yield b[i + 4:i + 8], b[i + 8:i + 8 + n]
        i += 12 + n


def mk(t, d):
    return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)


def paeth(a, b, c):
    p = a + b - c
    pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
    return a if pa <= pb and pa <= pc else (b if pb <= pc else c)


def unfilter(raw, h, rowlen, bpp=1):
    out, prev, i = [], bytearray(rowlen), 0
    for _ in range(h):
        f, row = raw[i], bytearray(raw[i + 1:i + 1 + rowlen])
        i += 1 + rowlen
        for x in range(rowlen):
            a = row[x - bpp] if x >= bpp else 0
            b = prev[x]
            c = prev[x - bpp] if x >= bpp else 0
            row[x] = (row[x] + (0, a, b, (a + b) >> 1, paeth(a, b, c))[f]) & 255
        out.append(bytes(row))
        prev = row
    return out


def refilter(rows, best):
    out, prev = bytearray(), bytes(len(rows[0]))
    for row in rows:
        cands = []
        for f in ((0, 1, 2, 3, 4) if best else (0,)):
            r = bytearray(len(row))
            for x in range(len(row)):
                a = row[x - 1] if x else 0
                b = prev[x]
                c = prev[x - 1] if x else 0
                r[x] = (row[x] - (0, a, b, (a + b) >> 1, paeth(a, b, c))[f]) & 255
            cands.append((sum(v if v < 128 else 256 - v for v in r), f, bytes(r)))
        _, f, r = min(cands)
        out.append(f)
        out += r
        prev = row
    return bytes(out)


def shrink(png):
    ch = list(chunks(png))
    d = dict(ch)
    w, h, bd, ct, _, _, il = struct.unpack(">IIBBBBB", d[b"IHDR"])
    if bd != 8 or ct not in (2, 3, 6) or il != 0 or b"tRNS" in d:
        return png
    q = lambda v: min(255, round(v / 17) * 17)  # noqa: E731
    data = zlib.decompress(b"".join(x for t, x in ch if t == b"IDAT"))
    if ct == 3:
        pl = d[b"PLTE"]
        cols = [bytes(q(v) for v in pl[3 * i:3 * i + 3])
                for i in range(len(pl) // 3)]
        prows = unfilter(data, h, w)
        rows = [[cols[v] for v in r] for r in prows]
    else:
        # a full-colour figure (RGB, or RGBA that is opaque everywhere): the
        # same rounding, and a palette only if it leaves 256 colours or fewer
        bpp = 3 if ct == 2 else 4
        rows = []
        for r in unfilter(data, h, w * bpp, bpp):
            if bpp == 4 and any(r[x + 3] != 255 for x in range(0, len(r), 4)):
                return png
            rows.append([bytes((q(r[x]), q(r[x + 1]), q(r[x + 2])))
                         for x in range(0, len(r), bpp)])
    used = {}
    for r in rows:
        for c in r:
            used[c] = used.get(c, 0) + 1
    order = sorted(used, key=lambda c: (-used[c], c))
    if len(order) > 128:
        # more shades than a palette holds (anti-aliased edges, which some
        # graphics devices draw with many more shades than others): the 128
        # most used stay, every other is drawn with the nearest of them
        order = order[:128]
        top = set(order)
        near = {c: c if c in top else min(
            order, key=lambda o: (o[0] - c[0]) ** 2 + (o[1] - c[1]) ** 2
            + (o[2] - c[2]) ** 2) for c in used}
        rows = [[near[c] for c in r] for r in rows]
    idx = {c: i for i, c in enumerate(order)}
    k = len(order)
    nbd = 1 if k <= 2 else 2 if k <= 4 else 4 if k <= 16 else 8
    per = 8 // nbd
    prow = []
    for r in rows:
        b = bytearray((w + per - 1) // per)
        for x, c in enumerate(r):
            b[x // per] |= idx[c] << (8 - nbd * (x % per + 1))
        prow.append(bytes(b))
    z = min((zlib.compress(refilter(prow, best), 9) for best in (False, True)), key=len)
    out = (png[:8] + mk(b"IHDR", struct.pack(">IIBBBBB", w, h, nbd, 3, 0, 0, 0))
           + mk(b"PLTE", b"".join(order)) + mk(b"IDAT", z) + mk(b"IEND", b""))
    return out if len(out) < len(png) else png


if __name__ == "__main__":
    for f in sys.argv[1:]:
        if f.endswith(".png"):
            b = open(f, "rb").read()
            open(f, "wb").write(shrink(b))
