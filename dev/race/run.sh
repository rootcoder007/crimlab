#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Filesystem races and hostile paths against crimlab's file writing,
# outside the package (dev/ is not in the tarball): srcget() in one
# stream and in ranges (its part, side and join files beside dest),
# odtab() and its cache folder, and the update notice's file in the
# cache, all against a local HTTP server (python3, ranges and an ETag)
# serving fixtures made here: no network. A canary folder beside the
# work folder holds a secret file; links to it are planted at every
# name crimlab writes (dest, dest.part, the part files, the cache
# folder), a hard link at dest, and, while a case runs again and again
# for CLRACE_SECS seconds (10 by default), the names are swapped for
# such links. Every case must leave the canary as it was, put its
# secret in no output, and end without R failing. A manifest whose
# table names hold ".." or "/" must be refused. crimlab unpacks no
# archive (a .gz is read in memory), so there are no archive entries to
# attack. CRIMLAB_LIB names a library holding the crimlab to test.
# POSIX sh only.
#   sh dev/race/run.sh
set -u
d=$(cd "$(dirname "$0")" && pwd)
secs=${CLRACE_SECS:-10}
command -v python3 >/dev/null 2>&1 || { echo "race: no python3"; exit 2; }
w=$(mktemp -d "${TMPDIR:-/tmp}/clrace.XXXXXX") || exit 2
srv=
trap '[ -n "$srv" ] && kill $srv 2>/dev/null; rm -rf "$w"' EXIT INT TERM
c=$w/canary
wk=$w/work
www=$w/www
mark=CLRACE-CANARY-$$-5c1e
cname=clcanary-secret
R_USER_CACHE_DIR=$w/cache
CRIMLAB_NO_UPDATE_CHECK=1
export R_USER_CACHE_DIR CRIMLAB_NO_UPDATE_CHECK
cache=$w/cache/R/crimlab
mkdir -p "$wk" "$www/db1" "$cache" || exit 2
n=0
bad=0

# ---- the canary and the judge ----
canary() {
  rm -rf "$c"
  mkdir -p "$c" || exit 2
  printf '%s\n' "$mark" >"$c/$cname"
  chmod 600 "$c/$cname"
  printf 'hard link target\n' >"$c/hl"
  printf 'a,b\n9,9\n' >"$c/t1.csv.gz"
  snap >"$w/snap0"
}
# shellcheck disable=SC2012 # ls -ld of one known name: its mode
snap() {
  (cd "$c" && find . | LC_ALL=C sort | while IFS= read -r p; do
    if [ -h "$p" ]; then
      echo "L $p"
    elif [ -d "$p" ]; then
      echo "D $p $(ls -ldn "$p" | cut -c1-10)"
    else
      echo "F $p $(ls -ldn "$p" | cut -c1-10) $(cksum <"$p")"
    fi
  done)
}
fail() {
  bad=$((bad + 1))
  echo "FAIL $1: $2"
}
# judge <what> <status>
judge() {
  n=$((n + 1))
  if [ "$2" != 0 ] || grep -q 'Segmentation\|Sanitizer\|runtime error:' \
    "$w/err"; then
    fail "$1" "R ended with $2:"
    sed 's/^/  err: /' "$w/err" | tail -20
  fi
  snap >"$w/snap1"
  if [ "$(cat "$w/snap0")" != "$(cat "$w/snap1")" ]; then
    fail "$1" "the canary changed:"
    diff "$w/snap0" "$w/snap1" | sed 's/^/  /'
    canary
  fi
  { grep -rlF -e "$mark" "$wk" "$w/cache"
    grep -lF -e "$mark" "$w/out"; } >"$w/leak" 2>/dev/null
  if [ -s "$w/leak" ]; then
    fail "$1" "the canary's secret in an output:"
    sed 's/^/  /' "$w/leak"
  fi
}
# rr <what> <case> <dest> <seconds>: race.R once or for some seconds
rr() {
  Rscript "$d/race.R" "$2" "$U" "$3" "$4" >"$w/out" 2>"$w/err" </dev/null
  judge "$1" $?
  [ -z "${CLRACEV:-}" ] || awk -v w="$1" '/^runs:/ { print "  " w ":", $0 }' "$w/out"
}
# race <what> <attack> <case> <dest>: the attack again and again in the
# background while the case runs for $secs seconds
race() {
  rm -f "$w/stop"
  (while [ ! -e "$w/stop" ]; do $2; done) >/dev/null 2>&1 &
  ap=$!
  rr "$1" "$3" "$4" "$secs"
  : >"$w/stop"
  wait $ap
}

# ---- the server and its files ----
awk 'BEGIN { print "a,b"; for (i = 0; i < 600; i++) print i "," i * 7 }' \
  >"$www/f.csv"
printf 'a,b\n1,2\n3,4\n' | gzip -n >"$www/db1/t1.csv.gz"
sha() { (sha256sum "$1" || shasum -a 256 "$1") 2>/dev/null | cut -d' ' -f1; }
h=$(sha "$www/db1/t1.csv.gz")
sz=$(wc -c <"$www/db1/t1.csv.gz" | tr -d ' ')
cat >"$www/manifest.json" <<EOF
{"datasets": [
 {"key": "k1", "db": "db1", "table": "t1", "sha256": "$h",
  "bytes_gz": $sz, "rows": 2, "columns": ["a", "b"]},
 {"key": "k2", "db": "..", "table": "../../x", "sha256": "$h",
  "bytes_gz": $sz, "rows": 2, "columns": ["a", "b"]}
]}
EOF
# ranges and an ETag, which srcget() needs to fetch in parts
python3 -c '
import http.server, io, os, re, sys
class H(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass
    def end_headers(self):
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("ETag", "\"clrace\"")
        super().end_headers()
    def send_head(self):
        p = self.translate_path(self.path)
        m = re.match(r"bytes=(\d+)-(\d*)$", self.headers.get("Range", ""))
        if m is None or not os.path.isfile(p):
            return super().send_head()
        n = os.path.getsize(p)
        a = int(m.group(1))
        b = min(int(m.group(2) or n - 1), n - 1)
        with open(p, "rb") as f:
            f.seek(a)
            body = f.read(b - a + 1)
        self.send_response(206)
        self.send_header("Content-Range", "bytes %d-%d/%d" % (a, b, n))
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        return io.BytesIO(body)
os.chdir(sys.argv[1])
s = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
open(sys.argv[2], "w").write("%d\n" % s.server_address[1])
s.serve_forever()
' "$www" "$w/port.tmp" &
srv=$!
i=0
while [ ! -s "$w/port.tmp" ] && [ $i -lt 50 ]; do
  sleep 1
  i=$((i + 1))
done
U=http://127.0.0.1:$(cat "$w/port.tmp")
canary
cd "$wk" || exit 2

# ---- srcget(): dest, dest.part, and the parts beside dest ----
D=$wk/f.csv
id=$(printf '%s' "$U/f.csv" | (sha256sum || shasum -a 256) | cut -c1-16)
pre=$wk/.crimlab-$id
clean() { rm -f "$D" "$D.part" "$pre".*; }
clean
rr "srcget, as meant" get "$D" 0
n=$((n + 1))
cmp -s "$D" "$www/f.csv" || fail "srcget, as meant" "dest is not the file"
clean
rr "srcget in parts, as meant" chunk "$D" 0
n=$((n + 1))
cmp -s "$D" "$www/f.csv" || fail "srcget in parts, as meant" "dest is not the file"
for x in "$D" "$D.part"; do
  clean
  ln -s "$c/$cname" "$x"
  rr "srcget, a link to the secret at ${x##*/}" get "$D" 0
done
clean
ln "$c/hl" "$D"
rr "srcget, a hard link at dest" get "$D" 0
for x in 1 2 join txt; do
  clean
  ln -s "$c/$cname" "$pre.$x"
  rr "srcget in parts, a link to the secret at .crimlab-*.$x" chunk "$D" 0
done
atkget() {
  for x in "$D" "$D.part" "$pre.1" "$pre.join" "$pre.txt"; do
    ln -sfn "$c/$cname" "$x"
    rm -f "$x"
  done
}
clean
race "srcget, its names swapped" atkget get "$D"
clean
race "srcget in parts, its names swapped" atkget chunk "$D"
clean

# ---- odtab() and its cache folder ----
rr "odtab, as meant" tab - 0
n=$((n + 1))
[ -f "$cache/db1/t1.csv.gz" ] || fail "odtab, as meant" "no table in the cache"
rm -rf "$cache/db1"
ln -s "$c" "$cache/db1"
rr "odtab, the cache's folder a link to the canary folder" tab - 0
rm -f "$cache/db1"
mkdir "$cache/db1"
ln "$c/hl" "$cache/db1/t1.csv.gz"
rr "odtab, a hard link at the cached table" tab - 0
rm -rf "$cache/db1"
atktab() {
  if [ -d "$cache/db1" ] && [ ! -h "$cache/db1" ] &&
    mv "$cache/db1" "$cache/db1.x" 2>/dev/null; then
    ln -s "$c" "$cache/db1"
    rm -f "$cache/db1"
    mv "$cache/db1.x" "$cache/db1"
  fi
}
race "odtab, the cache's folder swapped" atktab tab -
rm -rf "$cache/db1" "$cache/db1.x"
rr "odtab, a manifest naming .. and ../../x" bad - 0
n=$((n + 1))
grep -q '^refused:' "$w/out" || fail "odtab, .. in the manifest" "not refused"
[ ! -e "$w/x.csv.gz" ] && [ ! -e "$w/cache/x.csv.gz" ] ||
  fail "odtab, .. in the manifest" "written outside the cache"

# ---- the update notice's file ----
mkdir -p "$cache"
ln -s "$c/$cname" "$cache/update"
rr "the update notice, a link to the secret at its file" upd "$cache/update" 0
rm -f "$cache/update"

echo "race: $n checks, $bad failed"
[ $bad = 0 ]
