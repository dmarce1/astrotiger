#!/bin/bash
set -euo pipefail
for d in control vote; do
    "$d/tests" > "$d/tests.log" 2>&1 || { tail -n 30 "$d/tests.log"; exit 1; }
    grep -F '[  PASSED  ] 19 tests.' "$d/tests.log"
    "$d/probe" > "$d/output.log" 2>"$d/err.log" || { tail "$d/err.log"; exit 2; }
    sed -E 's/ wall_us=[^ ]+//' "$d/output.log" > "$d/values"
    test "$(grep -c '^D[23] N' "$d/values")" = 59
    test "$(grep -c '^layout=' "$d/values")" = 5
done
diff -u control/values vote/values
tail -5 vote/values
