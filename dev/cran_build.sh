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
ver=$(sed -n 's/^Version: //p' "$src/DESCRIPTION")
out=${1:-/tmp/cran}
mkdir -p "$out"
out=$(cd "$out" && pwd)
# the tarball by its name: a glob would be left unexpanded in a redirection
# under POSIX sh (dash, bash as sh), and would match an older build too
tgz="$out/${pkg}_$ver.tar.gz"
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
# each paragraph of the help pages on one line: the same pages, which R CMD
# check reads faster (dev/rdjoin.R proves every page renders the same)
Rscript "$src/dev/rdjoin.R" man
# every equation's HTML written in as MathML, so that the browser need not
# draw 18,000 equations with KaTeX (dev/rdmath.py); KaTeX at the version
# CRAN's pages load
npm install --silent --no-audit --no-fund --prefix "$out/.katex" katex@0.15.3
Rscript -e 'e <- tools:::.Rd_get_equations_from_Rd_db(tools::Rd_db(dir = "."))
  writeLines(jsonlite::toJSON(unname(lapply(seq_len(nrow(e)), function(i)
    list(e[i, 1], e[i, 3], e[i, 2] == "\\deqn"))), auto_unbox = TRUE), "../eq.json")'
python3 "$src/dev/rdmath.py" man "$out/eq.json" "$out/.katex"
# and the PDF and text of each inline equation as R writes them, so that
# R CMD check does not send 17,000 equations through KaTeX again, one V8
# call each (dev/rdeqn.py; every page must render as before)
python3 "$src/dev/rdeqn.py" man "$out/rdeqn"
# the CRAN copy is byte-compiled
sed -i '/^ByteCompile:/d' DESCRIPTION
printf 'ByteCompile: yes\n' >> DESCRIPTION
cd "$out"
NOT_CRAN=true CRIMLAB_PNGQ="$src/dev/pngq.py" R CMD build "$pkg" > "$out/build_$pkg.log" 2>&1 || { tail -20 "$out/build_$pkg.log" >&2; exit 1; }
if tar tzf "$tgz" | grep -E '[.](o|so|dll|gcno|gcda|gcov)$|demo[.]svg$'; then
  echo "cran_build.sh: build artifacts or the demo in the tarball (above)" >&2
  exit 1
fi
# a hidden file or folder at the top, or a CI file, is a NOTE on CRAN
# (.githooks and codecov.yml were, until .Rbuildignore named them)
if tar tzf "$tgz" | grep -E '^[^/]+/([.][^/]+|codecov[.]yml)(/|$)'; then
  echo "cran_build.sh: a hidden or CI file in the tarball (above); add it to .Rbuildignore" >&2
  exit 1
fi
# smaller without changing what is in it: the vignettes' PNGs re-encoded
# losslessly, the tar compressed with zopfli (dev/tgz.py); CRAN notes a
# tarball over 10,000,000 bytes
# (the two tools are fetched by uv, itself fetched where it is missing,
# into a Python for which both have wheels)
uv=$(command -v uv || true)
if [ -z "$uv" ]; then
  python3 -m venv "$out/.uv"
  "$out/.uv/bin/python" -m pip install --quiet --disable-pip-version-check uv
  uv="$out/.uv/bin/uv"
fi
"$uv" run --quiet --python 3.12 --with zopfli --with pyoxipng python "$src/dev/tgz.py" "$tgz"
ls -la "$tgz" | awk '{printf "%s %.2f MiB\n", $9, $5/1048576}'
sz=$(wc -c < "$tgz")
if [ "$sz" -ge 10000000 ]; then
  echo "cran_build.sh: the tarball is $sz bytes, over CRAN's 10,000,000" >&2
  # where the bytes are, compressed on their own, largest first
  python3 - "$tgz" >&2 <<'SZ'
import collections, gzip, sys, tarfile
by = collections.defaultdict(list)
with tarfile.open(sys.argv[1]) as t:
    for m in t.getmembers():
        if m.isfile():
            p = m.name.split("/")
            by["/".join(p[1:3]) if len(p) > 3 else p[1]].append(t.extractfile(m).read())
rows = sorted(((len(gzip.compress(b"".join(v), 6)), sum(map(len, v)), len(v), k)
               for k, v in by.items()), reverse=True)
for z, u, n, k in rows[:15]:
    print(f"{z:>10} gz {u:>11} raw {n:>5} files  {k}")
SZ
  exit 1
fi
tar tzf "$tgz" | grep -c 'inst/doc/.*[.]html$' | sed 's/^/vignettes in the tarball: /'
# every image a help page shows is in the tarball's man/figures: CRAN's
# reference manual serves the figures from there (refman/figures/), and a
# figure missing from it shows as an empty box with its alt text
tar tzf "$tgz" > "$out/files.txt"
miss=0
for f in $(grep -oh '\\figure{[^}]*}' "$out/$pkg"/man/*.Rd | sed 's/\\figure{\(.*\)}/\1/' | sort -u); do
  grep -qx "$pkg/man/figures/$f" "$out/files.txt" || { echo "help pages show man/figures/$f, which is not in the tarball" >&2; miss=1; }
done
[ $miss -eq 0 ] || exit 1
echo "figures of the help pages: all in the tarball"
