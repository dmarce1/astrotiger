#!/bin/bash
# Run in scratch with two side-by-side trees, control and deferred.
set -euo pipefail
for tree in control deferred; do
    (
        cd "$tree"
        sed -n '/auto const adapt = /,/if constexpr (!smooth)/p' src/mhd_run.cpp |
            sed '1d;$d;/auto const sample = /a\                    ++samples;' > adapt.inc
        test "$(grep -c '++samples' adapt.inc)" = 1
        delayed=0
        if [[ "$tree" == deferred ]]; then delayed=1; fi
        flags=(-std=c++23 -O3 -march=native -DNDEBUG -MMD -Iinclude -Isrc -I.)
        g++ "${flags[@]}" -c src/amr_mhd.cpp -o mhd.o
        g++ "${flags[@]}" -c benchmark/amr_mhd_nested/serial.cpp -o serial.o
        g++ "${flags[@]}" -DDEFERRED=$delayed -c ../trial.cpp -o trial.o
        g++ mhd.o serial.o trial.o -o trial
    ) > "$tree/build.log" 2>&1 &
    if [[ "$tree" == control ]]; then a=$!; else b=$!; fi
done
status=0
wait "$a" || { tail -n35 control/build.log; status=1; }
wait "$b" || { tail -n35 deferred/build.log; status=1; }
exit "$status"
