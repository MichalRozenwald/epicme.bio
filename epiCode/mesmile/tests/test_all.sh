#!/usr/bin/env bash
# All correctness checks for epiCode/mesmile. No network, no reference genome.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${MESMILE_PYTHON:-/home/michalula/miniconda3/envs/cd55mo/bin/python}"
fail=0

echo "== scoring core"
"$PY" -I "$HERE/test_scoring.py" || fail=1

echo
echo "== published outputs"
"$PY" -I "$HERE/test_outputs.py" || fail=1

echo
if command -v node >/dev/null 2>&1 && [ -d "$HERE/node_modules/jsdom" ]; then
  PAGE="$HERE/../../../docs/mesmile-cd55.html"
  MODEL="$HERE/../site/data/mesmile_model.js"
  echo "== the written page (jsdom)"
  node "$HERE/check_page.mjs" "$PAGE" "$MODEL" || fail=1
  echo
  echo "== the live model on the same page (jsdom)"
  node "$HERE/check_explorer.mjs" "$PAGE" "$MODEL" || fail=1
else
  echo "== built page: skipped (run 'npm install jsdom' in tests/ to enable)"
fi

echo
[ "$fail" = 0 ] && echo "ALL CHECKS PASSED" || echo "SOME CHECKS FAILED"
exit $fail
