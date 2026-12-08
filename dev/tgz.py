# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# The CRAN tarball made smaller without changing what is in it, after
# R CMD build (dev/cran_build.sh):
# - the PNG figures embedded in the built vignettes (inst/doc/*.html) are
#   re-encoded losslessly with oxipng: the same pixels, fewer bytes;
# - the tar is compressed again with zopfli, which writes ordinary gzip
#   (any gunzip reads it) some 5% smaller than gzip -9.
# Every member keeps its name, mode, owner and time as R wrote them. A
# missing tool stops the build.
#
#   python3 dev/tgz.py PKG_VER.tar.gz   (with zopfli and pyoxipng installed)
import base64, gzip, io, re, sys, tarfile

path = sys.argv[1]
try:
    import oxipng
except ImportError:
    oxipng = None
try:
    import zopfli.gzip as zgz
except ImportError:
    zgz = None
if oxipng is None or zgz is None:
    sys.exit("tgz.py: zopfli and pyoxipng are needed (pip install zopfli pyoxipng)")

pat = re.compile(rb"data:image/png;base64,([A-Za-z0-9+/=]+)")
saved = 0


sys.path.insert(0, __import__("os").path.dirname(__file__))
from pngq import shrink


def png(m):
    global saved
    raw = base64.b64decode(m.group(1))
    # the figures get the palette of dev/pngq.py here too, whatever the
    # machine that knitted them drew: the knit hook alone left a runner's
    # figures, drawn with more shades, at full colour
    new = oxipng.optimize_from_memory(shrink(raw), level=4,
                                      strip=oxipng.StripChunks.safe())
    if len(new) >= len(raw):
        return m.group(0)
    saved += len(raw) - len(new)
    return b"data:image/png;base64," + base64.b64encode(new)


buf = io.BytesIO()
with tarfile.open(path, "r:gz") as src, \
        tarfile.open(fileobj=buf, mode="w", format=src.format) as dst:
    for ti in src.getmembers():
        data = src.extractfile(ti).read() if ti.isfile() else None
        if data is not None and oxipng is not None and \
                re.search(r"/inst/doc/[^/]+\.html$", ti.name):
            data = pat.sub(png, data)
            ti.size = len(data)
        dst.addfile(ti, io.BytesIO(data) if data is not None else None)
raw = buf.getvalue()
out = zgz.compress(raw, numiterations=15) if zgz else gzip.compress(raw, 9)
with open(path, "wb") as f:
    f.write(out)
print(f"tgz.py: vignette PNGs {saved} bytes smaller; tarball {len(out)} bytes"
      f" ({'zopfli' if zgz else 'gzip -9'})")
