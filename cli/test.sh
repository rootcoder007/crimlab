#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Tests of the command-line program:   sh test.sh ./crimlab
# test.tsv holds, per line, a function, its arguments as JSON and the
# result the R package gives for them, or ! and the message of a refusal
# (the lines made by dev/clref.R; a line starting with # is a comment). Numbers are compared to
# 1e-12 relative to the larger of the two: other C libraries, and fused
# multiply-adds where a compiler contracts a product and a sum (arm64),
# change the last bits, a few units in the last place in these methods;
# a wrong formula changes far more. A reference of exactly 0 comes from
# terms of order one cancelling, so there the bound is 1e-12 absolute.
# tol.tsv names the few functions with another bound, and why.
# Then the exact format of numbers, the self-test of the kernels, the CSV
# and option input, and the errors.
# shellcheck disable=SC2016 # the backticks are part of the messages
set -u
c=${1:-./crimlab}
here=$(cd "$(dirname "$0")" && pwd)
n=0
bad=0
# the texts of a case go to awk in files: a command-line argument longer
# than 128 KiB (a long signal, a large matrix) is refused by Linux
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# pr: a text written as is, through a builtin. Where printf is not a
# builtin (ksh and mksh: OpenBSD, T2) the long cases (a signal, a large
# matrix) passed to /usr/bin/printf exceed the system's argument limit;
# those shells have print, a builtin. A here-document is no way round it:
# some of these shells do not pass UTF-8 through one unchanged.
if [ "$(command -v printf)" = printf ]; then
  pr() { printf '%s' "$1"; }
elif [ "$(command -v print 2>/dev/null)" = print ]; then
  pr() { print -rn -- "$1"; }
else
  pr() { printf '%s' "$1"; }
fi
ck() { # name, got, want, function, arguments
  n=$((n + 1))
  # the same text is the same result; the comparison below is for numbers
  # that differ in their last digits (and an awk that reads Inf or NaN in
  # a label as a number would call equal texts different)
  [ "$2" = "$3" ] && return 0
  # the bounds of tol.tsv: the function's row, and its rows function:key
  # for the numbers under a key (a row with a fifth field only for the
  # arguments that hold that text, and then before one without)
  pr "$2" > "$tmp/a"; pr "$3" > "$tmp/b"; pr "${5-}" > "$tmp/g"
  if ! awk -F '\t' -v f="${4-}" -v t="$tmp" '
    function slurp(p,  s, l, k) { s = ""; k = 0; while ((getline l < p) > 0) s = s (k++ ? "\n" : "") l; close(p); return s }
    BEGIN { a = slurp(t "/a"); b = slurp(t "/b"); args = slurp(t "/g") }
    $1 == f { rel = $2; abs = $3 }
    index($1, f ":") == 1 && ($5 == "" || index(args, $5)) {
      k = substr($1, length(f) + 2)
      if (!(k in sp) || $5 != "" || !sp[k]) { kr[k] = $2; ka[k] = $3; sp[k] = $5 != "" }
    }
    END {
      if (rel == "") { rel = 1e-12; abs = 0 }
      na = split(a, x, /[][{},]/); nb = split(b, y, /[][{},]/)
      if (na != nb) exit 1
      k = ""
      for (i = 1; i <= na; i++) {
        # "key": before a value: the key of the numbers that follow
        if (match(y[i], /^[ \t]*"[^"]*"[ \t]*:/)) {
          kk = substr(y[i], 1, RLENGTH)
          if (substr(x[i], 1, RLENGTH) != kk) exit 1
          x[i] = substr(x[i], RLENGTH + 1); y[i] = substr(y[i], RLENGTH + 1)
          k = kk; gsub(/^[ \t]*"|"[ \t]*:$/, "", k)
        }
        if (x[i] == y[i]) continue
        # a number inside a text result (JSON written by the function) has
        # blanks around it
        gsub(/^[ \t]+|[ \t]+$/, "", x[i]); gsub(/^[ \t]+|[ \t]+$/, "", y[i])
        # and, after a key there, the same text before it
        if (x[i] !~ /^-?[0-9.]+(e[-+]?[0-9]+)?$/ || y[i] !~ /^-?[0-9.]+(e[-+]?[0-9]+)?$/) {
          px = x[i]; py = y[i]; sub(/[^ \t]+$/, "", px); sub(/[^ \t]+$/, "", py)
          if (px == "" || px != py) exit 1
          x[i] = substr(x[i], length(px) + 1); y[i] = substr(y[i], length(py) + 1)
          if (x[i] !~ /^-?[0-9.]+(e[-+]?[0-9]+)?$/ || y[i] !~ /^-?[0-9.]+(e[-+]?[0-9]+)?$/) exit 1
        }
        r = k in kr ? kr[k] : rel; s = k in kr ? ka[k] : abs
        d = x[i] - y[i]; if (d < 0) d = -d
        p = x[i] < 0 ? -x[i] : x[i]; q = y[i] < 0 ? -y[i] : y[i]
        m = q == 0 ? 1 : p > q ? p : q
        if (d > r * m && d > s) exit 1
      }
    }' "$here/tol.tsv"; then
    bad=$((bad + 1))
    printf 'FAIL %s\n  got:  %s\n  want: %s\n' "$1" "$2" "$3"
  fi
}
eq() { # name, got, want: the same bytes
  n=$((n + 1))
  [ "$2" = "$3" ] || {
    bad=$((bad + 1))
    printf 'FAIL %s\n  got:  %s\n  want: %s\n' "$1" "$2" "$3"
  }
}
tab=$(printf '\t')
cr=$(printf '\r')
# CLTEST_SKIP: functions left out of this run, named with the reason by
# the caller (dev/port.sh for x87: an MCMC chain whose path the extended
# precision of x87 changes, so no bound would test anything)
skip=" ${CLTEST_SKIP-} "
while IFS="$tab" read -r f j w; do
  case $skip in *" $f "*) continue ;; esac
  # a checkout that writes CRLF (Windows) leaves a CR at the end
  w=${w%"$cr"}
  case $f in
  '#'*) continue ;;
  esac
  case $w in
  '!'*) # a refusal: the message R gives, on standard error
    # a refusal of several lines: its line breaks are \n in the case
    got=$(pr "$j" | "$c" "$f" -j -f - 2>&1 >/dev/null |
      awk 'NR > 1 { printf "\\n" } { printf "%s", $0 }')
    eq "$f $j" "$got" "${w#!}"
    ;;
  *) ck "$f $j" "$(pr "$j" | "$c" "$f" -j -f -)" "$w" "$f" "$j" ;;
  esac
done < "$here/test.tsv"
# testf.tsv: the cases that read the files of vp/, run in this folder as
# dev/clref.R ran them
case $c in
*/*) case $c in /*) cf=$c ;; *) cf=$(pwd)/$c ;; esac ;;
*) cf=$c ;;
esac
od=$(pwd)
cd "$here" || exit 2
while IFS="$tab" read -r f j w; do
  w=${w%"$cr"}
  case $f in
  '#'*) continue ;;
  esac
  ck "$f $j" "$(pr "$j" | "$cf" "$f" -j -f -)" "$w" "$f" "$j"
done < "$here/testf.tsv"
# mtord: the file's text in place of its path (the WebAssembly build has no
# file system) gives what the path gives
# (the escapes by sed: the awk of busybox takes "\\\"" in gsub() for a bare quote)
t=$(sed -e 's/\\/\\\\/g' -e 's/"/\\"/g' -e "s/$cr/\\\\r/g" vp/mtosamp.csv |
  awk 'BEGIN { printf "\"" } { printf "%s%s", (NR > 1 ? "\\n" : ""), $0 } END { printf "\\n\"" }')
eq "mtord text" "$(printf '{"text":%s}' "$t" | "$cf" mtord -j -f -)" "$("$cf" mtord -j --file vp/mtosamp.csv)"
cd "$od" || exit 2
# cartr: a row with a missing y is dropped, and the result says so
eq "cartr missing y" "$(printf '%s' '{"x":[[1],[2],[3],[4],[5],[6],[7],[8]],"y":[1,1,2,2,3,3,4,null],"sur":1,"minsplit":2,"minbkt":1,"maxdepth":1}' |
  "$c" cartr -j -f - | grep -o '"warnings":\[[^]]*\]')" '"warnings":["cartr: 1 row(s) with a missing `y` dropped"]'
# the shortest digits that read back the same, on every system
eq "format" "$("$c" lrpost -j --lr 2 --prior 0.5)" '0.6666666666666666'
eq "format, exponent" "$("$c" dbsrch -j --mp 1e-20 --n 1)" '{"np":1e-20,"any":1e-20,"pair":0}'
# a grid made by adding steps: these digits where a double is a double, and
# within the bound on x87, whose extended precision gives -1.8 for the second
ck "format, grid" "$("$c" eceplt -j --same 10 --diff 0.1 | sed 's/^{"lo":\[\([^]]*\)\].*/\1/' | cut -d, -f14,15,50-52)" \
  '-1.85,-1.7999999999999998,-0.04999999999999982,0,0.050000000000000266' fmtgrid
ck "selftest" "$("$c" selftest -j | sed 's/"n":[0-9]*,//')" '{"nfail":0,"report":""}'
ck "csv" "$(printf 'group,day,night\na,40,50\nb,60,50\n' | "$c" vodtst -j --ref b)" \
  '{"group":["a","b"],"ref":[false,true],"shday":[0.4,0.6],"shnight":[0.5,0.5],"ratio":[0.6666666666666666,1],"sign":[-1,1]}'
ck "csv short column" "$(printf 'done,open\n30,100\n45,\n' | "$c" losbnd -j)" '{"mean":37.5,"age":100,"lower":58.333333333333336,"bias":20.833333333333332}'
# standard input for a function whose needed argument it checks itself,
# as JSON and as CSV, and the help line that shows the argument needed
ck "stdin smlci" "$(printf '{"x":3,"n":5}' | "$c" smlci -j)" '{"x":[3],"est":[0.6],"lo":[0.230724281276013],"hi":[0.882379225767352]}'
ck "stdin smlci csv" "$(printf 'x,n\n3,5\n' | "$c" smlci -j)" '{"x":[3],"est":[0.6],"lo":[0.230724281276013],"hi":[0.882379225767352]}'
ck "stdin knnfit" "$(printf '{"x":[[1],[2],[3],[4]],"y":[0,0,1,1],"k":1,"newx":[[3.9]]}' | "$c" knnfit -j | grep -o '"pred":[^,]*')" '"pred":1'
ck "-l needed" "$("$c" -l | grep -E '^(smlci|ldafit|co2fp) ' | cut -d' ' -f1-3 | tr '\n' ';')" 'smlci x [n];ldafit x y;co2fp durs [cputms];'
# but no standard input where the options make the call whole: a learner
# given a kept model, ncvgvf(table = TRUE). Standard input here is a lone
# {, which, read, would be refused as "the JSON input is not one object."
knm=$("$c" knnfit -j --x '[[1],[2],[3],[4],[5],[6]]' --y '[0,0,0,1,1,1]' --k 1 </dev/null | sed 's/.*"mdl":\(.*\)}$/\1/')
ck "no stdin knnfit mdl" "$(printf '{' | "$c" knnfit -j --mdl "$knm" --newx '[[5.5]]' 2>&1)" '{"prob":[[0,1]],"class":1}'
for f in ldafit knnfit nbfit qrfor gamfit; do
  ck "no stdin $f mdl" "$(printf '{' | "$c" "$f" -j --mdl '{}' --newx '[[1]]' 2>&1)" "$f: \`mdl\` must be a kept model: the \`mdl\` of $f()."
done
ck "no stdin ncvgvf table" "$(printf '{' | "$c" ncvgvf -j --table true | cut -c1-24)" '{"par":{"year":[1993,199'
ck "stdin ncvgvf table false" "$(printf '{' | "$c" ncvgvf -j --table false 2>&1)" 'crimlab: the JSON input is not one object.'
ck "options" "$("$c" losbnd -j --done 30,45,60,90,120 --open '[100, 150, 200]')" '{"mean":69,"age":150,"lower":99.375,"bias":30.375}'
ck "table" "$("$c" orrisk --or 2 --rate 0.1 --share 0.3 | sed -n 4p)" 'or                  2'
err() { # name, want message, exit status, command...
  w=$1 m=$2 s=$3
  shift 3
  got=$("$@" 2>&1 >/dev/null </dev/null)
  rc=$?
  ck "$w" "$rc $got" "$s $m"
}
err "unknown argument" 'orrisk: unknown argument `x`; the arguments are: or rate share.' 1 "$c" orrisk --or 2 --rate 0.1 --share 0.3 --x 1
err "missing argument" 'losbnd: `open` is missing.' 1 "$c" losbnd --done 1
err "check" 'orrisk: `rate` must be one number strictly between 0 and 1.' 1 "$c" orrisk --or 2 --rate 1 --share 0.3
err "choice" 'sqrtlw: `metric` must be one of "euclid", "grid".' 1 "$c" sqrtlw --area 100 --units 4 --metric taxi
err "by name" 'impfpr: `ppv` must name the same units as `p`; `ppv` has no b.' 1 "$c" impfpr --p '{"a":0.3,"b":0.5}' --ppv '{"a":0.6,"c":0.7}' --fnr '{"a":0.1,"b":0.2}'
err "no function" 'crimlab: no function nope (crimlab -l lists them).' 2 "$c" nope
err "bad JSON" 'crimlab: --p: the value is not JSON: [1,' 2 "$c" cllr --p '[1,'
err "one group" 'hlmfit: `grp` needs at least two groups; it has 1.' 1 "$c" hlmfit --y '[1,2,3,5]' --x '[[1],[1],[1],[1]]' --grp '[1,1,1,1]'
# a fit that names more lags than it has terms, or fewer than none
badfit='{"model":"lag","coef":{"term":["x","rho"],"est":[1,0.4]},"vcov":[[1,0,0],[0,1,0],[0,0,1]],"nlag":NL}'
err "more lags than terms" 'spill: `fit` is not a sarml() fit.' 1 "$c" spill --fit "$(echo "$badfit" | sed 's/NL/5/')"
err "a negative number of lags" 'spill: `fit` is not a sarml() fit.' 1 "$c" spill --fit "$(echo "$badfit" | sed 's/NL/-3/')"
# a NUL byte in a CSV cell, invalid UTF-8 in a text argument or a CSV cell
nulcsv() { printf 'group,day,night\na,4\0000,50\nb,60,50\n' | "$c" vodtst -j 2>&1 >/dev/null; }
eq "csv NUL" "$(nulcsv)" 'crimlab: CSV row 2, column 2 holds a NUL byte.'
badu8() { printf '{"score":[0.1,0.9,0.4,1.2],"group":["x","x","\377","\377"]}' | "$c" scrdsp -j 2>&1 >/dev/null; }
eq "invalid UTF-8" "$(badu8)" 'scrdsp: `group` holds text that is not valid UTF-8.'
badu8csv() { printf 'group,day,night\n\376,40,50\nb,60,50\n' | "$c" vodtst -j 2>&1 >/dev/null; }
eq "invalid UTF-8 in CSV" "$(badu8csv)" 'vodtst: `day` holds text that is not valid UTF-8.'
"$c" -l | grep -q '^vodtst day \[night\] \[ref\] \[shift\] \[level\]$' || { bad=$((bad + 1)); echo "FAIL -l"; }
"$c" -V | grep -q '^crimlab ' || { bad=$((bad + 1)); echo "FAIL -V"; }
# help FN: the entry of the R help page (cli/fdoc.h, made by dev/rdoc.R)
h=$("$c" help vodtst | tr -s ' \n' '  ')
for w in 'vodtst: ' 'ratio_g = (D_g / D_r) / (N_g / N_r)' '10.1198/016214506000000168'; do
  n=$((n + 1))
  case $h in *"$w"*) ;; *) bad=$((bad + 1)); echo "FAIL help vodtst lacks $w" ;; esac
done
n=$((n + 1))
"$c" help nope 2>/dev/null && { bad=$((bad + 1)); echo "FAIL help nope"; }
# --update: one line that starts with the name, and status 0 (an answer)
# or 1 (no curl, no network, or a build without processes)
u=$("$c" --update 2>&1)
s=$?
{ [ "$s" -le 1 ] && [ "$(printf '%s\n' "$u" | wc -l)" -eq 1 ] && printf '%s' "$u" | grep -q '^crimlab'; } ||
  { bad=$((bad + 1)); echo "FAIL --update: status $s: $u"; }
# a function writes nothing but its result
[ -z "$("$c" orrisk --or 2 --rate 0.1 --share 0.3 2>&1 >/dev/null)" ] || { bad=$((bad + 1)); echo "FAIL a function wrote to standard error"; }
# every function of the Python package has its entry in clab_jrun(), but
# updchk(), which asks the network (here: crimlab --update), and opsreg(),
# opsdel() and opswr(), the session registry each language keeps itself
pyi="$here/../py/crimlab/__init__.py"
if [ -f "$pyi" ]; then
  n=$((n + 1))
  miss=$(sed -n '/^__all__ = \[/,/^]/p' "$pyi" | grep -o '"[a-z][a-z0-9]*"' | tr -d '"' | grep -v -x -e updchk -e opsreg -e opsdel -e opswr |
    while read -r f; do "$c" -l | grep -E -q "^$f( |\$)" || printf '%s ' "$f"; done)
  [ -z "$miss" ] || { bad=$((bad + 1)); echo "FAIL not in clab_jrun(): $miss"; }
fi
echo "test.sh: $n checks, $bad failed"
[ "$bad" -eq 0 ]
