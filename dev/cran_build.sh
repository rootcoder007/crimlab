#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Builds the CRAN tarball of crimlab: a copy of the tracked tree without the
# animated README demo (CRAN takes no such file), with the guides of
# vignettes/ combined into five (dev/cran_merge_vignettes.py), built with
# NOT_CRAN set so the five are rendered in full into the tarball; CRAN's own
# check then re-builds only their first chunk. The size is printed at the end.
#   dev/cran_build.sh [output directory, default /tmp/cran]
set -eu
src=$(cd "$(dirname "$0")/.." && pwd)
pkg=$(sed -n 's/^Package: //p' "$src/DESCRIPTION")
out=${1:-/tmp/cran}
rm -rf "${out:?}/${pkg:?}"
mkdir -p "$out/$pkg"
# only what git tracks: a stray log or object file never reaches the tarball
git -C "$src" archive HEAD | tar -xf - -C "$out/$pkg"
cd "$out/$pkg"
rm -f man/figures/demo.svg
python3 - <<'PY'
s = open("README.md", encoding="utf-8").read().split("\n")
keep = [l for l in s if "man/figures/demo.svg" not in l]
assert len(keep) == len(s) - 1, "README.md: the demo line was not found once"
open("README.md", "w", encoding="utf-8").write("\n".join(keep))
PY
# CRAN's URL check cannot reach crimlab.dev (from its network the TLS
# handshake of every crimlab.dev name is reset): the CRAN copy names the
# site without a link. The repository keeps its links.
python3 - <<'PY'
import glob
import re
dev = r"https?://(?:www\.|data\.)?crimlab\.dev[^\s,)>}\]]*"
d = open("DESCRIPTION", encoding="utf-8").read()
m = re.search(r"(?m)^URL:.*(?:\n[ \t]+.*)*", d)
urls = [u for u in re.split(r"[,\s]+", m.group(0)[4:]) if u and not re.fullmatch(dev, u)]
d = d[:m.start()] + "URL: " + ",\n    ".join(urls) + d[m.end():]
open("DESCRIPTION", "w", encoding="utf-8").write(d)
for f in glob.glob("man/*.Rd"):
    s = open(f, encoding="utf-8").read()
    t = re.sub(r"\\url\{(" + dev + r")\}", r"\\code{\1}", s)
    if t != s:
        open(f, "w", encoding="utf-8").write(t)
for f in ["README.md", "NEWS.md"] + glob.glob("vignettes/*.Rmd"):
    s = open(f, encoding="utf-8").read()
    t = "\n".join(l for l in s.split("\n") if not (l.startswith("[![") and re.search(dev, l)))
    t = re.sub(r"\[([^\]]*)\]\(" + dev + r"\)", r"\1", t)
    t = re.sub(r"<(" + dev + r")>", r"`\1`", t)
    if t != s:
        open(f, "w", encoding="utf-8").write(t)
PY
python3 "$src/dev/cran_merge_vignettes.py"
# the CRAN copy is byte-compiled
sed -i '/^ByteCompile:/d' DESCRIPTION
printf 'ByteCompile: yes\n' >> DESCRIPTION
cd "$out"
NOT_CRAN=true CRIMLAB_PNGQ="$src/dev/pngq.py" R CMD build "$pkg" > "$out/build_$pkg.log" 2>&1 || { tail -20 "$out/build_$pkg.log" >&2; exit 1; }
if tar tzf "$out"/${pkg}_*.tar.gz | grep -E '[.](o|so|dll|gcno|gcda|gcov)$|demo[.]svg$'; then
  echo "cran_build.sh: build artifacts or the demo in the tarball (above)" >&2
  exit 1
fi
# a hidden file or folder at the top, or a CI file, is a NOTE on CRAN
# (.githooks and codecov.yml were, until .Rbuildignore named them)
if tar tzf "$out"/${pkg}_*.tar.gz | grep -E '^[^/]+/([.][^/]+|codecov[.]yml)(/|$)'; then
  echo "cran_build.sh: a hidden or CI file in the tarball (above); add it to .Rbuildignore" >&2
  exit 1
fi
ls -la "$out"/${pkg}_*.tar.gz | awk '{printf "%s %.2f MiB\n", $9, $5/1048576}'
tar tzf "$out"/${pkg}_*.tar.gz | grep -c 'inst/doc/.*[.]html$' | sed 's/^/vignettes in the tarball: /'
