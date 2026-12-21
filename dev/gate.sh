#!/bin/sh
# The local gate: what CI checks, in one command, from the package root.
#   sh dev/gate.sh [LIB]        LIB: a private library to install into
#   GATE="test lint" sh dev/gate.sh    run only some steps
# Steps: doc test lint meta cov gp check lean srr vig site. Each prints one
# GATE line and sets a non-zero exit on failure (cov: below COVMIN, 100 by
# default; gp: any failed check but urlchecker_ok). doc, gp and srr need the
# srr package (the roxygen roclet in DESCRIPTION): SRRLIB names a private
# library holding it, searched first. The srr found must be at least
# srrmin below, the version the srr workflow gets from CRAN: srr 1.0.0.4 knows
# nine categories of standards and stops in srr_report() now that the
# standards list a tenth (networks).
set -u
lib=${1:-$HOME/tmp/cllib}
steps=${GATE:-cast doc test lint meta cov check}
gp=${GPLIB:-$HOME/tmp/gplib}
srrlib=${SRRLIB:-$HOME/tmp/srrlib}
srrmin=1.1.0
lean=${LEANPK:-$HOME/work/rmorie/research/lean/.lake/packages}
R_ENVIRON_USER=/dev/null
R_PROFILE_USER=/dev/null
export R_ENVIRON_USER R_PROFILE_USER
mkdir -p "$lib"
rc=0
say() { printf 'GATE %s: %s\n' "$1" "$2"; }

# The tests write fixture trees into TMPDIR, and the ten download tests create a
# folder whose owner and mode they check: on a network or FUSE mount every file
# reads as world-writable, so crimlab refuses the folder ("not the user's alone")
# and ten tests look broken. That cost two full suite runs; refuse the mount here.
tmpd=${TMPDIR:-/tmp}
fstype=
command -v findmnt >/dev/null 2>&1 && fstype=$(findmnt -no FSTYPE --target "$tmpd" 2>/dev/null)
case "$fstype" in
  fuseblk|nfs|nfs4|cifs|smbfs|sshfs|9p|vboxsf|virtiofs)
    say tmpdir "FAILED: $tmpd is a $fstype mount; set TMPDIR to a local filesystem (the download tests check a folder's owner and mode)"
    exit 1 ;;
esac
say tmpdir "${tmpd}${fstype:+ ($fstype)}"
clean() { rm -f src/*.o src/*.so; }
case " $steps " in *" doc "*|*" gp "*|*" srr "*)
  if v=$(Rscript -e 'a <- commandArgs(TRUE); .libPaths(c(a[1], .libPaths()))
    p <- find.package("srr", quiet = TRUE)
    v <- if (length(p)) packageVersion("srr", lib.loc = dirname(p))
    cat(if (length(p)) paste(v, "in", dirname(p)) else "not installed")
    if (!length(p) || v < a[2]) quit(status = 1)' "$srrlib" "$srrmin" 2>/dev/null)
  then
    say srr-version "$v"
  else
    say srr-version "FAILED: srr $v; need srr >= $srrmin (SRRLIB=$srrlib)"
    exit 1
  fi ;;
esac
for s in $steps; do
  case $s in
  doc)
    Rscript -e '.libPaths(c(commandArgs(TRUE)[1], .libPaths()))
      roxygen2::roxygenise()' "$srrlib" >/dev/null 2>&1 && say doc ok ||
      { say doc FAILED; rc=1; }
    # the bindings' references, made from the pages just written
    Rscript dev/rdoc.R check >/dev/null 2>&1 && say rdoc ok ||
      { say rdoc "FAILED: run Rscript dev/rdoc.R"; rc=1; }
    # the Go copies of the kernels are generated from cli/*.inc too. Regenerate
    # and look for a difference: a stale copy builds an old library, and only the
    # go job notices.
    if [ -x bindings/go/tools/vendor.sh ]; then
      sh bindings/go/tools/vendor.sh >/dev/null 2>&1
      if git diff --quiet -- bindings/go/csrc; then
        say vendor ok
      else
        say vendor "FAILED: run bindings/go/tools/vendor.sh"
        rc=1
      fi
    fi
    clean ;;
  cast)
    # a cast of a floating value with no bound is the shape of every fuzz crash
    # this package has had: UBSan aborts the process and the fuzz job fails.
    out=$(python3 dev/castcheck.py 2>&1); st=$?
    say cast "$out"
    [ "$st" = 0 ] || rc=1 ;;
  test)
    R CMD INSTALL --library="$lib" . >/dev/null 2>&1 || { say install FAILED; rc=1; }
    clean
    out=$(Rscript -e '.libPaths(c(commandArgs(TRUE)[1], .libPaths()))
      r <- as.data.frame(testthat::test_dir("tests/testthat", package = "crimlab",
        load_package = "installed", reporter = "silent", stop_on_failure = FALSE))
      cat(sum(r$passed), sum(r$failed), sum(r$skipped), sum(r$error))' "$lib" 2>/dev/null | tail -1)
    say test "pass fail skip error = $out"
    case $out in *" 0 0 0") ;; *) rc=1 ;; esac ;;
  lint)
    n=$(Rscript -e 'cat(length(lintr::lint_package()))' 2>/dev/null | tail -1)
    say lint "$n lints"; [ "$n" = 0 ] || rc=1 ;;
  cov)
    out=$(Rscript -e 'x <- covr::package_coverage(".")
      z <- covr::tally_coverage(x); z <- z[z$value == 0, ]
      cat(sprintf("%.2f%% uncovered: %s", covr::percent_coverage(x),
        paste(sprintf("%s:%d", z$filename, z$line), collapse = " ")))' 2>/dev/null | tail -1)
    clean
    say cov "$out"
    # below COVMIN per cent (default 99.9), or no number at all, fails. A
    # hundred is not reachable: a handful of lines in the generated R wrappers
    # never execute, and a gate that cannot pass is a gate nobody reads.
    pct=${out%%%*}
    awk -v p="$pct" -v m="${COVMIN:-99.9}" 'BEGIN { exit !(p + 0 >= m + 0 && p != "") }' ||
      rc=1 ;;
  gp)
    # srr defines the @srrstats tags; without it roxygen calls them unknown.
    # Any failed check but urlchecker_ok (a site not yet published) fails.
    out=$(Rscript -e '.libPaths(c(commandArgs(TRUE)[1:2], .libPaths()))
      loadNamespace("srr")
      ck <- goodpractice::all_checks(); ck <- ck[!grepl("^(covr|rcmdcheck)", ck)]
      f <- goodpractice::failed_checks(goodpractice::gp(".", checks = ck, quiet = TRUE))
      # the two CI tolerates: dead internal functions are deliberate here,
      # and the strings-as-factors lint does not apply to a package with no
      # factors. urlchecker_ok stays tolerated below.
      f <- setdiff(f, c("complexity_unused_internal", "lintr_strings_as_factors_linter"))
      cat(length(ck), "checks, failed:", length(f), f)' "$gp" "$srrlib" 2>/dev/null | tail -1)
    clean
    say gp "$out"
    case $out in *"failed: 0"|*"failed: 0 "|*"failed: 1 urlchecker_ok") ;; *) rc=1 ;; esac ;;
  check)
    t=$(mktemp -d)
    (cd "$t" && R CMD build "$OLDPWD" >/dev/null 2>&1 &&
      _R_CHECK_FORCE_SUGGESTS_=false R CMD check --as-cran --no-manual \
        crimlab_*.tar.gz 2>&1 | grep '^Status' | tail -1) > "$t/st" 2>/dev/null
    st=$(cat "$t/st"); rm -rf "$t"
    say check "${st:-FAILED}"
    case $st in "Status: OK"|"Status: 1 NOTE"|"Status: 2 NOTEs") ;; *) rc=1 ;; esac ;;
  lean)
    t=$(mktemp -d); mkdir "$t/.lake"; cp inst/lean/* "$t/"
    ln -s "$lean" "$t/.lake/packages"
    st=$(cd "$t" && "$HOME/.elan/bin/lake" build 2>&1 | tail -1)
    so=$(grep -l sorry inst/lean/*.lean 2>/dev/null | wc -l)
    rm -rf "$t"
    say lean "$st; files with sorry: $so"
    case $st in "Build completed successfully"*) [ "$so" = 0 ] || rc=1 ;; *) rc=1 ;; esac ;;
  srr)
    # every standard of the declared categories tagged, none left TODO
    out=$(Rscript -e '.libPaths(c(commandArgs(TRUE)[1], .libPaths()))
      m <- srr::srr_report(".", view = FALSE, roxygenise = FALSE)
      n <- function(tag) {
        i <- grep(paste0("^## Standards with `", tag, "` tag"), m)
        if (!length(i)) return("0")
        x <- m[seq(i, length(m))]
        sub(".*: ([0-9]+) / .*", "\\1", grep("^- +Total", x, value = TRUE)[1])
      }
      bad <- any(grepl("heavy_multiplication_x|^## Missing Standards", m))
      cat(sprintf("complied %s NA %s TODO %s%s", n("srrstats"),
        n("srrstatsNA"), n("srrstatsTODO"), if (bad) " ERRORS" else ""))
      ' "$srrlib" 2>/dev/null | tail -1)
    say srr "$out"
    case $out in *ERRORS*|"") rc=1 ;; esac ;;
  vig)
    t=$(mktemp -d)
    Rscript -e '.libPaths(c(commandArgs(TRUE)[1], .libPaths()))
      tools::buildVignettes(dir = ".", tangle = TRUE, quiet = TRUE)' "$lib" \
      >"$t/log" 2>&1 && say vig ok || { say vig FAILED; tail -5 "$t/log"; rc=1; }
    rm -rf "$t" vignettes/*.html vignettes/*.R vignettes/*.md; clean ;;
  site)
    # SITEDIR keeps the site (CI deploys it); otherwise it goes to a temp dir
    t=$(mktemp -d); dest=${SITEDIR:-$t/site}
    Rscript -e '.libPaths(c(commandArgs(TRUE)[1], .libPaths()))
      pkgdown::build_site(".", override = list(destination = commandArgs(TRUE)[2]),
        preview = FALSE, install = FALSE, new_process = FALSE)' "$lib" "$dest" \
      >"$t/log" 2>&1
    w=$(grep -ci "warn\|missing" "$t/log")
    if [ -f "$dest/index.html" ] && ! grep -q "^Error" "$t/log"; then
      say site "built, $w lines mention a warning or missing topic"
      [ "$w" = 0 ] || { grep -i "warn\|missing" "$t/log"; rc=1; }
    else say site FAILED; tail -20 "$t/log"; rc=1; fi
    rm -rf "$t"; clean ;;
  meta)
    # One version everywhere, vendored copies fresh, REUSE clean, and NEWS
    # opened for the version being released: the four things a release branch
    # gets wrong, checked in well under a second.
    v=$(sed -n 's/^Version: *\([0-9][0-9.]*\).*/\1/p' DESCRIPTION | head -1)
    bad=""
    gv=$(sed -n 's/^#define CLAB_VERSION "\([0-9][0-9.]*\)".*/\1/p' src/ver.h | head -1)
    [ "$gv" = "$v" ] || bad="$bad src/ver.h=$gv"
    rv=$(sed -n 's/^version *= *"\([0-9][0-9.]*\)".*/\1/p' bindings/rust/Cargo.toml 2>/dev/null | head -1)
    [ -z "$rv" ] || [ "$rv" = "$v" ] || bad="$bad Cargo.toml=$rv"
    nv=$(sed -n 's/^ *"version": *"\([0-9][0-9.]*\)".*/\1/p' bindings/npm/package.json 2>/dev/null | head -1)
    [ -z "$nv" ] || [ "$nv" = "$v" ] || bad="$bad npm=$nv"
    if [ -n "$bad" ]; then say meta "FAILED: version drift:$bad (DESCRIPTION=$v)"; rc=1
    else say meta "version $v in DESCRIPTION, ver.h and the bindings"; fi
    # the vendored copies are committed, so rerun every vendor.sh in a
    # throwaway worktree: any change means the branch ships a stale copy
    wt=$(mktemp -d)
    if git worktree add -q --detach "$wt/co" HEAD 2>/dev/null; then
      for s in bindings/*/tools/vendor.sh; do
        [ -f "$s" ] || continue
        ( cd "$wt/co" && sh "$s" >/dev/null 2>&1 ) || { say vendor "FAILED: $s"; rc=1; }
      done
      d=$(cd "$wt/co" && git status --porcelain | wc -l)
      if [ "$d" = 0 ]; then say vendor "copies fresh"
      else say vendor "FAILED: $d files stale, rerun the vendor.sh scripts"; ( cd "$wt/co" && git status --porcelain | head -5 ); rc=1; fi
      git worktree remove --force "$wt/co" >/dev/null 2>&1
    else say vendor "FAILED: could not create a worktree"; rc=1; fi
    rm -rf "$wt"
    if command -v reuse >/dev/null 2>&1; then
      if reuse lint >/dev/null 2>&1; then say reuse ok
      else say reuse "FAILED"; reuse lint 2>&1 | grep -E "\* (Missing|Bad|Invalid|Files with)" | head -5; rc=1; fi
    else say reuse "skipped: reuse not installed (pip install reuse)"; fi
    if head -1 NEWS.md | grep -q "$v"; then say news "opens with $v"
    else say news "FAILED: NEWS.md does not open with $v"; rc=1; fi
    # the translated READMEs carry the hash of the English one they were made
    # from; a README edit that skips them is a CI failure on docs/readme
    if out=$(sh dev/rdstale.sh 2>&1); then say translate "no README translation lags"
    else say translate "FAILED: translations lag README.md"; printf '%s\n' "$out" | head -5; rc=1; fi ;;
  *) say "$s" "unknown step"; rc=1 ;;
  esac
done
exit $rc
