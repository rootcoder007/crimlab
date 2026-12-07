#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# dev/rdiff.R run, taken up again past a call that R cannot survive (an
# error in compiled code that escapes), which is recorded in OUT.crashed:
#   sh dev/rdiffrun.sh LIB CASES OUT FROM TO
d=$(dirname "$0"); lib=$1; cases=$2; out=$3; from=$4; to=$5
while :; do
  Rscript "$d/rdiff.R" run "$lib" "$cases" "$out" "$from" "$to" && break
  cur=$(cat "$out.cur" 2>/dev/null)
  [ -n "$cur" ] && [ "$cur" != done ] || break
  echo "$cur" >> "$out.crashed"
  echo "rdiffrun: R ended at call $cur; going on from $((cur + 1))" >&2
  from=$((cur + 1))
  [ "$from" -gt "$to" ] && break
done
