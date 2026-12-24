#!/usr/bin/env bash
# Pull the inline JavaScript out of every page and run it past node's parser.
#
# An apostrophe inside a single-quoted string in a translation dictionary kills a whole
# page silently: the static prose still renders, so nothing looks wrong until you notice
# that no chart ever appears. This catches that, and every other parse error, in a second.
#
# Blocks with a type= that is not JavaScript (JSON data islands, templates) are skipped.
#
# Run:  bash epiCode/analysis/check_pages.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
bad=0
for f in docs/*.html; do
  python3 - "$f" "$tmp/x.js" <<'PY'
import io, re, sys
s = io.open(sys.argv[1], encoding='utf-8').read()
out = []
for attrs, body in re.findall(r'<script([^>]*)>(.*?)</script>', s, re.S):
    if re.search(r'\bsrc\s*=', attrs):
        continue
    t = re.search(r'\btype\s*=\s*["\']?([^"\'\s>]+)', attrs)
    if t and t.group(1).lower() not in ('text/javascript', 'application/javascript', 'module'):
        continue
    out.append(body)
io.open(sys.argv[2], 'w', encoding='utf-8').write('\n;\n'.join(out))
PY
  if [ -s "$tmp/x.js" ] && ! node --check "$tmp/x.js" 2>"$tmp/err"; then
    echo "FAIL $f"
    grep -m2 -E "SyntaxError|\^" "$tmp/err" | cut -c1-160
    bad=1
  fi
done
[ $bad -eq 0 ] && echo "all pages parse"
exit $bad
