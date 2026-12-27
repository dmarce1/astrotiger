"""Verify the fixed-Saha controls and compare the density-only carbon runs."""
import math
from pathlib import Path
import sys

import numpy as np

control_data = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(control_data.parent))
from comparison import compare, load_run, rows, solvers, width, write


def verify_control(summary, trace, profile):
    name = summary["case"]
    ref, = [r for r in rows(control_data / "summary.csv") if r["case"] == name]
    assert ref.keys() == summary.keys()
    for key, value in summary.items():
        if isinstance(value, str):
            assert value == ref[key], key
        else:
            tol = 8 * np.finfo(float).eps if key == "mean_partial" else 0
            assert math.isclose(value, float(ref[key]), rel_tol=tol), key
    np.testing.assert_array_equal(profile, [float(r[name]) for r in rows(control_data / "profiles.csv")])
    recorded = [r for r in rows(control_data / "steps.csv") if r["case"] == name]
    for actual, saved in zip(trace, recorded, strict=True):
        assert all(float(saved[k]) == float(v) for k, v in actual.items())


def compare_pair(a, b, fields, profiles):
    delta = profiles[b] - profiles[a]
    k = int(abs(delta).argmax())
    return dict(first=a, second=b, annular_mean_abs=abs(delta).mean(),
                signed_peak_change=delta[k], inner=k/width, outer=(k+1)/width,
                grid_mean_abs=abs(fields[b]-fields[a]).mean())


def main():
    control = Path("../bisection")
    before = (control / "build.log").read_text().splitlines()
    after = Path("build.log").read_text().splitlines()
    assert [before[i].split()[0] for i in (1, 4, 6)] == [r.split()[0] for r in after[:3]]
    initial_file = control / "carbon_saha_hll" / "initial.csv"
    initial = {"full": compare.load(initial_file)}
    profiles, fields = {}, {}
    summaries = []
    for solver in solvers:
        for label, directory in [("guard", control), ("density", Path("."))]:
            name = f"{label}_{solver}"
            folder = directory / ("carbon_saha_" + solver)
            assert (folder / "initial.csv").read_bytes() == initial_file.read_bytes()
            stats, trace, fields[name], counts = load_run(name, folder, initial, profiles)
            if label == "guard":
                verify_control(stats, trace, profiles[name])
            else:
                write(solver + "_steps", trace)
            summaries.append(stats)
    pairs = [(f"guard_{s}", f"density_{s}") for s in solvers]
    pairs.extend((f"{m}_hll", f"{m}_hllc") for m in ["guard", "density"])
    write("summary", summaries)
    write("differences", [compare_pair(a, b, fields, profiles) for a, b in pairs])
    write("profiles", [dict(r=(j+0.5)/width, cells=n, **{k: v[j] for k, v in profiles.items()})
                       for j, n in enumerate(counts)])
    print("Verified both controls, both density-only runs and their common initial state.")


if __name__ == "__main__":
    main()
