"""Recheck the two no-Coulomb controls and compare the safeguarded runs."""
import math
from pathlib import Path
import sys

import numpy as np

parent = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(parent))
from comparison import compare, load_run, rows, solvers, width, write


def main():
    control = Path("../no_coulomb")
    before = (control / "build.log").read_text().splitlines()
    after = Path("build.log").read_text().splitlines()
    assert before[1].split()[0] == after[0].split()[0] != after[1].split()[0]
    assert before[2:6] == after[2:6] and before[6] != after[6]
    initial = {"full": compare.load(control / "carbon_saha_hll" / "initial.csv")}
    profiles, fields = {}, {}
    summaries, steps = [], []
    history = rows(parent / "steps.csv")
    for solver in solvers:
        old = f"off_{solver}"
        new = f"guard_{solver}"
        for name, directory in [(old, control), (new, Path("."))]:
            folder = directory / ("carbon_saha_" + solver)
            # Both builds are the same EOS with identical initial states.
            data = {}
            stats, trace, fields[name], counts = load_run(old, folder, initial, data)
            profiles[name] = data[old]
            stats["case"] = name
            summaries.append(stats)
            if name == old:
                saved = next(r for r in rows(parent / "summary.csv") if r["case"] == old)
                for key, value in stats.items():
                    if isinstance(value, str):
                        assert saved[key] == value
                    else:
                        tol = 8 * np.finfo(float).eps if key == "mean_partial" else 0
                        assert math.isclose(float(saved[key]), value, rel_tol=tol), key
                np.testing.assert_array_equal(profiles[old],
                    [float(r[old]) for r in rows(parent / "profiles.csv")])
                prev = [r for r in history if r["case"] == old]
                for step, ref in zip(trace, prev, strict=True):
                    assert all(float(ref[k]) == float(v) for k, v in step.items())
            steps.extend(dict(case=name, **s) for s in trace)
    pairs = [(f"off_{s}", f"guard_{s}") for s in solvers] + [("guard_hll", "guard_hllc")]
    differences = []
    for a, b in pairs:
        d = profiles[b] - profiles[a]
        k = int(np.argmax(abs(d)))
        differences.append(dict(first=a, second=b, annular_mean_abs=abs(d).mean(),
            signed_peak_change=d[k], inner=k/width, outer=(k+1)/width,
            grid_mean_abs=abs(fields[b] - fields[a]).mean()))
    write("summary", summaries)
    write("differences", differences)
    write("profiles", [dict(r=(j+0.5)/width, cells=count, **{k: v[j] for k, v in profiles.items()})
                       for j, count in enumerate(counts)])
    write("steps", steps)
    print("Verified both no-Coulomb controls and both safeguarded runs.")


if __name__ == "__main__":
    main()
