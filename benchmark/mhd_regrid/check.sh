#!/bin/bash
set -euo pipefail
for tree in control deferred; do
    "$tree/trial" > "$tree/check.log"
    test "$(grep -c '^D=' "$tree/check.log")" = 8
    sed -E 's/ samples=[0-9]+//' "$tree/check.log" > "$tree/values"
done
diff -u control/values deferred/values
