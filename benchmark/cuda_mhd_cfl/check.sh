set -euo pipefail
for d in before after; do
    "$d/tests" > "$d/tests.log" 2>&1 || { tail -n 30 "$d/tests.log"; exit 1; }
    tail -4 "$d/tests.log"
    grep -Fq '[  PASSED  ] 19 tests.' "$d/tests.log"
    "$d/probe" > "$d/output.log" 2>"$d/err.log" || { tail "$d/err.log"; exit 2; }
    sed -E 's/ wall_us=[^ ]+//' "$d/output.log" > "$d/values"
    test "$(grep -c '^probe=' "$d/values")" = 480
    test "$(grep -c '^layout=' "$d/values")" = 5
done
diff -u before/values after/values | head -32
tail -5 after/values
