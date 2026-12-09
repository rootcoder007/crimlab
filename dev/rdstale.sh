#!/bin/sh
# List the translations in docs/readme/ whose source hash differs from
# README.md. The hash skips every line naming docs/readme/README_, so
# changes to the language bar do not count. Exit status 1 if any is stale.
cd "$(dirname "$0")/.." || exit 2
if command -v sha256sum >/dev/null 2>&1; then
  h=$(grep -v docs/readme/README_ README.md | sha256sum | cut -d' ' -f1)
else
  h=$(grep -v docs/readme/README_ README.md | shasum -a 256 | cut -d' ' -f1)
fi
rc=0
for f in docs/readme/README_*.md; do
  [ -f "$f" ] || continue
  grep -q "^<!-- source: README.md SHA256 $h -->" "$f" || { echo "$f"; rc=1; }
done
exit $rc
