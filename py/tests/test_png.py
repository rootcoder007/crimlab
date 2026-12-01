# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
"""plotpng(): the PNG of a plot, checked with Python's own zlib."""

import hashlib
import struct
import zlib

import pytest

from crimlab import plotpng


def chunks(b):
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    p, out = 8, []
    while p < len(b):
        n, t = struct.unpack(">I4s", b[p:p + 8])
        d = b[p + 8:p + 8 + n]
        assert struct.unpack(">I", b[p + 8 + n:p + 12 + n])[0] == zlib.crc32(t + d)
        out.append((t, d))
        p += 12 + n
    return out


def pixels(b):
    """The rows of an 8-bit RGB/RGBA PNG, unfiltered."""
    cs = chunks(b)
    w, h, bd, ct = struct.unpack(">IIBB", cs[0][1][:10])
    bpp = 3 if ct == 2 else 4
    raw = zlib.decompress(b"".join(d for t, d in cs if t == b"IDAT"))
    rb, rows, up = w * bpp, [], bytearray(w * bpp)
    for y in range(h):
        f, r = raw[y * (rb + 1)], bytearray(raw[y * (rb + 1) + 1:(y + 1) * (rb + 1)])
        for i in range(rb):
            a = r[i - bpp] if i >= bpp else 0
            c = up[i - bpp] if i >= bpp else 0
            if f == 1:
                r[i] = (r[i] + a) & 255
            elif f == 2:
                r[i] = (r[i] + up[i]) & 255
            elif f == 4:
                p = a + up[i] - c
                pa, pb, pc = abs(p - a), abs(p - up[i]), abs(p - c)
                r[i] = (r[i] + (a if pa <= pb and pa <= pc else up[i] if pb <= pc else c)) & 255
            else:
                assert f == 0
        rows.append(bytes(r))
        up = r
    return w, h, bpp, rows


def test_plot_png_header_and_pixels():
    r = plotpng("plotlrnz", {"x": [5, 1, 3, 0, 8]}, width=360, height=240, scale=1)
    b = r["png"]
    assert (r["width"], r["height"], r["dpi"], r["bytes"]) == (360, 240, 96, len(b))
    assert r["sha256"] == hashlib.sha256(b).hexdigest()
    cs = dict(chunks(b))
    assert struct.unpack(">IIB", cs[b"pHYs"]) == (3780, 3780, 1)
    w, h, bpp, rows = pixels(b)
    assert (w, h, bpp) == (360, 240, 3)
    assert rows[0][:3] == b"\xff\xff\xff"  # the white page
    assert any(min(r) < 64 for r in rows)  # the black box and the text
    assert r["data"]["share"][-1] == 1.0


def test_scale_dpi_file(tmp_path):
    f = tmp_path / "p.png"
    r = plotpng("plotlrnz", {"x": [5, 1, 3]}, width=300, height=200,
                scale=1.5, dpi=300, file=str(f))
    assert r["png"] == str(f) and (r["width"], r["height"]) == (450, 300)
    assert struct.unpack(">IIB", dict(chunks(f.read_bytes()))[b"pHYs"])[0] == 11811
    # the same picture every time
    assert plotpng("plotlrnz", {"x": [5, 1, 3]}, width=300, height=200,
                   scale=1.5, dpi=300)["sha256"] == r["sha256"]


def test_refusals():
    with pytest.raises(Exception, match="scale"):
        plotpng("plotlrnz", {"x": [1, 2]}, scale=0)
    with pytest.raises(Exception, match="2\\^25"):
        plotpng("plotlrnz", {"x": [1, 2]}, width=4000, height=4000, scale=2)
    with pytest.raises(Exception, match="plot"):
        plotpng("nope", {"x": [1, 2]})


def test_svgpng_classes_and_tip_ece():
    from crimlab import eceplt, svgpng, tipplt
    s = ('<svg xmlns="http://www.w3.org/2000/svg" width="4" height="2">'
         '<style>rect{fill:#fff}.k{fill:#000}</style>'
         '<rect width="4" height="2"/><rect class="k" width="2" height="2"/>'
         '</svg>')
    r = svgpng(s, scale=1)
    assert (r["width"], r["height"]) == (4, 2) and "data" not in r
    w, h, bpp, rows = pixels(r["png"])
    assert rows[0] == b"\x00" * 6 + b"\xff" * 6  # the class over the name
    same, diff = [3.1, 12.0, 0.8, 45.0, 7.5], [0.2, 0.05, 1.4, 0.6, 0.01]
    for x in (tipplt(same, diff), eceplt(same, diff)):
        p = x.png(scale=1)
        assert (p["width"], p["height"]) == (640, 400)
        _, _, _, rows = pixels(p["png"])
        # the blue of the first curve (.c0 in the sheet) is drawn
        px = {r[i:i + 4] for r in rows for i in range(0, len(r), 4)}
        assert any(q[:3] == b"\x2f\x72\xb8" and q[3] == 255 for q in px)
    with pytest.raises(Exception, match="svg"):
        svgpng("no document")
    with pytest.raises(Exception, match="root"):
        svgpng("<p>x</p>")
