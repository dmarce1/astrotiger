"""Reduce AstroTiger measurement outputs to the tables distributed with the paper."""
import argparse
import csv
from decimal import Decimal
import importlib.util
import math
import re
import statistics
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (out / (name + ".csv")).open("w", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def diagnostics(filename, prefix):
    return [dict(s.split("=", 1) for s in line.split() if "=" in s)
            for line in (work / filename).read_text().splitlines() if line.startswith(prefix)]


# Retain only the application diagnostics quoted in the catalogue section.
CATALOG = {
    "Problems.Literature_advected_square": ("rho_l1", "pressure_linf"),
    "Problems.Literature_cloud_freefall": ("energy_repair", "energy_residual"),
    "Problems.Literature_synchronized_binary": ("steps",),
    "Problems.Literature_RyuJones": ("mass", "rho_l1"),
    "Problems.Literature_SphereAlias": ("surface_closure", "surface_exact"),
}


def regression():
    suite = ET.parse(work.parent / "tests.xml").getroot()
    cases = suite.findall("testcase")
    if any(int(suite.get(k, 0)) for k in ("failures", "errors", "skipped", "disabled")):
        raise ValueError("The combined regression suite did not completely pass")
    if not cases or len(cases) != int(suite.get("tests")):
        raise ValueError("Incomplete CTest report")
    rows = []
    samples = []
    for case in cases:
        if case.get("status") != "run" or any(case.find(k) is not None
                                              for k in ("failure", "error", "skipped")):
            raise ValueError(f"Inspect the result of {case.get('name')}")
        rows.append(dict(test=case.get("name"), result="passed"))
        name = case.get("name")
        if name in CATALOG:
            fields = dict(pair.split("=", 1) for pair in case.findtext("system-out").split()
                          if "=" in pair)
            for key in CATALOG[name]:
                assert math.isfinite(float(fields[key]))
                samples.append(dict(test=name, width=fields["width"], time=fields["final_time"],
                                    metric=key, value=fields[key]))
    assert len(samples) == sum(map(len, CATALOG.values()))
    write("catalog", sorted(samples, key=lambda r: (r["test"], r["metric"])))
    write("regression", sorted(rows, key=lambda r: r["test"]))


def contact_cost(grid, output):
    """Evaluate piecewise log-time ratios at all their breakpoints."""
    source = archive.parent / "srhd_sod" / grid
    runs = read(source / "timings.csv")
    costs = {}
    for entry in read(source / "errors.csv"):
        key = (entry["solver"], entry["width"])
        times = [float(r["wall_s"]) for r in runs if (r["solver"], r["width"]) == key]
        assert len(times) == 5
        costs[key] = (entry, statistics.median(times))
    if grid == "amr_results":
        assert len(runs) == 30 and all(r["steps"] == r["mixed_steps"] for r in runs)
        write("patch_timings", runs)
    table = []
    equal_time = []
    for field in ("rho_L1", "vx_L1", "p_L1"):
        series = {}
        for solver in ("hll", "hllc"):
            pts = sorted((float(r[field]), t) for (name, _), (r, t) in costs.items()
                         if name == solver)
            assert len(pts) == 3
            series[solver] = np.array(pts).T
        lo = max(s[0, 0] for s in series.values())
        hi = min(s[0, -1] for s in series.values())
        targets = {x for s in series.values() for x in s[0] if lo <= x <= hi}
        assert len(targets) == 4 and lo <= 0.01 <= hi
        for x in sorted(targets | {0.01}):
            seconds = {name: math.exp(np.interp(math.log(x), np.log(e), np.log(t)))
                       for name, (e, t) in series.items()}
            table.append(dict(field=field, target=x, hll_s=seconds["hll"], hllc_s=seconds["hllc"],
                              change_pct=100 * (seconds["hllc"] / seconds["hll"] - 1)))
        start = max(t.min() for _, t in series.values())
        end = min(t.max() for _, t in series.values())
        knots = {x for _, t in series.values() for x in t if start <= x <= end}
        for x in sorted(knots):
            error = {name: math.exp(np.interp(math.log(x), np.log(t[::-1]), np.log(e[::-1])))
                     for name, (e, t) in series.items()}
            equal_time.append(dict(field=field, seconds=x, hll=error["hll"], hllc=error["hllc"],
                                   change_pct=100 * (error["hllc"]/error["hll"] - 1)))
    write(output + "equal_error", table)
    write(output + "equal_time", equal_time)
    if grid == "amr_results":
        # Ratios are piecewise powers between successive measurement knots.
        curves = []
        for kind, data, column in (("error", equal_time, "seconds"), ("time", table, "target")):
            fields = ("rho_L1", "vx_L1", "p_L1")
            by_field = {f: [r for r in data if r["field"] == f] for f in fields}
            a = max(rows[0][column] for rows in by_field.values())
            b = min(rows[-1][column] for rows in by_field.values())
            for x in sorted({r[column] for r in data if a <= r[column] <= b}):
                logs = [np.interp(math.log(x), [math.log(r[column]) for r in rows],
                                  [math.log1p(r["change_pct"]/100) for r in rows])
                        for rows in by_field.values()]
                curves.append(dict(ratio=kind, target=x, rho=math.exp(logs[0]),
                                   vx=math.exp(logs[1]), pressure=math.exp(logs[2]),
                                   geometric_mean=math.exp(statistics.mean(logs))))
        write("patch_ratios", curves)


def controls():
    # The independent gravity diagnostic was run on dd84c99, before this paper.
    budget = [r for r in read(root / "controls/budget.csv")
              if r["DG_M"] == "32" and not r["term"].startswith("phase_")]
    total, = [r for r in budget if r["term"] == "full"]
    for key in ("degree_2", "degree_3", "delta", "percent_local_gap"):
        assert math.isclose(sum(float(r[key]) for r in budget if r is not total),
                            float(total[key]), abs_tol=1e-17, rel_tol=1e-8)
    for n in ("2", "3"):
        knot_sum = sum(float(r["force_error"]) for r in read(root / "controls/knots.csv")
                       if r["degree"] == n)
        paired, = [r for r in budget if r["term"] == "paired"]
        assert math.isclose(knot_sum, float(paired["degree_" + n]), abs_tol=1e-13)
    write("force_budget", budget)
    write("force_stencil", [r for r in read(root / "controls/force.csv")
                            if r["DG_M"] == "32" and r["quantity"] in ("full", "eighth")])
    density = archive.parent / "helmholtz_comparison/density_bound/results"
    bounds = read(density / "summary.csv")
    assert {(r["solver"], int(r["neighbors"]), int(r["common"])) for r in bounds} == {
        (f, n, c) for f in ("hll", "hllc") for n, c in ((0, 0), (4, 0), (8, 0), (8, 1))}
    assert len(bounds) == 8 and all(int(r["retries"]) == 0 for r in bounds)
    write("sedov_bounds", bounds)
    write("sedov_profiles", read(density / "profiles.csv"))
    for suffix in ("", "_seeds", "_l1"):
        name = "bow_shock_bounds" + suffix
        write(name, read(archive / (name + ".csv")))

    eos = archive.parent / "helmholtz_comparison" / "results"
    cases = read(eos / "summary.csv")
    assert len(cases) == 4 and all(r["retries"] == "0" for r in cases)
    write("helmholtz_runs", cases)
    write("helmholtz_sod", read(eos / "sod_errors.csv"))


def comparisons():
    for base, counts in [
        ("nodal_hermite_spectrum", {"": 132, "_fields": 18, "_shifted": 18,
                                    "_waves": 24, "_pair": 96, "_solve": 288}),
        ("bow_shock_directional", {"": 9, "_history": 565, "_l1": 15, "_seeds": 6, "_waves": 9}),
    ]:
        for suffix, count in counts.items():
            name = base + suffix
            records = read(archive / (name + ".csv"))
            assert len(records) == count
            write(name, records)

    for phase in ("smoother", "surface"):
        name = f"nodal_gravity_{phase}_summary_sagan"
        timings = read(archive / (name + ".csv"))
        total, = [r for r in timings if r["flux"] == "all"]
        assert len(timings) == 12 and total["pairs"] == "6" and total["M"] == "8"
        write(name, timings)

    same = archive.parent / "srhd_sod/mesh_comparison"
    paired = {}
    for grid in ("uniform", "amr"):
        times = read(same / grid / "timings.csv")
        errors = read(same / grid / "errors.csv")
        assert len(times) == 30 and len(errors) == 6
        assert all(r["cpu"] == "8" and r["revision"].startswith("49e4a5e")
                   and float(r["wall_s"]) > 0 for r in times)
        for r in times:
            key = (r["solver"], r["width"], r["pair"])
            paired.setdefault(key, []).append(int(r["position"]))
        write("mesh_" + grid + "_timings", times)
        write("mesh_" + grid + "_errors", errors)
    assert len(paired) == 30 and all(sorted(seq) in ([1, 2], [3, 4]) for seq in paired.values())
    matched = []
    for name, count, column, target in [("error_ratio", 32, "seconds", 30.0),
                                         ("runtime_ratio", 40, "target_L1", 0.01)]:
        ratios = read(same / (name + ".csv"))
        assert len(ratios) == count and all(float(r["amr_over_uniform"]) > 0 for r in ratios)
        write("mesh_" + name, ratios)
        for solver in ("hll", "hllc"):
            row = dict(solver=solver, ratio=name, target=target)
            for field in ("rho_L1", "vx_L1", "p_L1", "geomean"):
                x, y = np.array([(float(r[column]), float(r["amr_over_uniform"]))
                                 for r in ratios if r["solver"] == solver and r["field"] == field]).T
                assert np.all(np.diff(x) > 0) and x[0] <= target <= x[-1]
                row[field] = math.exp(np.interp(math.log(target), np.log(x), np.log(y)))
            assert math.isclose(row["geomean"], statistics.geometric_mean(
                row[field] for field in ("rho_L1", "vx_L1", "p_L1")), rel_tol=1e-10)
            matched.append(row)
    write("mesh_targets", matched)

    wave = root / "controls/wave"
    samples = read(wave / "runs.csv")
    summary = read(wave / "summary.csv")
    assert len(samples) == 36 and len(summary) == 6
    for case in summary:
        for stepping, prefix in [("synchronized", "sync"), ("subcycle", "sub")]:
            group = [r for r in samples if r["dimensions"] == case["dimension"] and
                     r["width"] == case["base_width"] and r["stepping"] == stepping]
            assert len(group) == 3 and {r["repeat"] for r in group} == {"1", "2", "3"}
            assert all(r["cell_updates"] == case[prefix + "_updates"] for r in group)
            assert math.isclose(statistics.median(float(r["wall_s"]) for r in group),
                                float(case[prefix + "_median_s"]), rel_tol=1e-8)
    write("wave_cost", summary)


def multigroup():
    lines = (work / "multigroup.log").read_text().splitlines()
    assert len(lines) == 4
    residual = re.fullmatch(r"M1 max backward Euler residual, gray (\S+), one band (\S+)", lines[0])
    gray, one = residual.groups()
    assert 0 <= float(gray) <= 1.25e-13 and 0 <= float(one) <= 2e-17
    rows = []
    for rank, line in enumerate(lines[1:], 1):
        match = re.fullmatch(r"M(\d) max one-band difference (\S+), high-band response (\S+), "
                             r"energy (\S+), momentum (\S+)", line)
        angular, diff, response, energy, momentum = match.groups()
        assert int(angular) == rank and 0 <= float(diff) <= (2.5e-13 if rank == 1 else 2e-14)
        assert 1e-7 < float(response) < math.inf
        assert abs(float(energy)-0.01025) <= 1e-15 and abs(float(momentum)-0.01) <= 1e-15
        rows.append(dict(rank=rank, one_band_max_diff=diff, high_band_response=response,
                         weighted_energy=energy, weighted_momentum=momentum,
                         gray_residual=gray if rank == 1 else "",
                         one_band_residual=one if rank == 1 else ""))
    write("multigroup", rows)


def archived():
    contact_cost("results", "")
    contact_cost("amr_results", "patch_")
    controls()
    field = read(archive / "nodal_hermite_projection_fields.csv")
    times = read(archive / "nodal_hermite_projection_solve.csv")
    pairs = read(archive / "nodal_hermite_projection.csv")
    assert len(pairs) == 132 and all(int(r[k]) == 0 for r in pairs
                                    for k in ("retries", "fallbacks", "shortfalls"))
    for f in ("peak_energy_balance", "peak_mass_balance", "peak_drho"):
        selected = [r for r in pairs if f != "peak_drho" or r["initial"] in ("discrete", "spin")]
        print(f, max(float(r[f]) for r in selected))
    rows = []
    for n in range(1, 4):
        row = {"degree": n, "channels": (n + 1)**3}
        for method in ("old", "new"):
            entry, = [r for r in field if r["method"] == "jet" + str(n) and
                      r["M"] == "32" and r["projection"] == method]
            for metric in ("max_force", "rms_force", "max_phi"):
                row[method + "_" + metric + "_32"] = entry[metric]
            sec = [float(r["gravity_s"]) for r in times if r["M"] == "16" and
                   r["projection"] == method and r["method"] == "jet" and int(r["degree"]) == n]
            assert len(sec) == 12
            row[method + "_ms_16"] = statistics.median(sec) * 1000
        row["ratio_16"] = row["new_ms_16"] / row["old_ms_16"]
        rows.append(row)
    write("hermite", rows)
    timing = read(archive / "nodal_hermite_odd_solve.csv")
    stellar = read(archive / "nodal_hermite_odd.csv")
    assert len(stellar) == 132 and len(timing) == 288
    assert all(int(r[k]) == 0 for r in stellar for k in ("retries", "fallbacks", "shortfalls"))
    tuned = []
    for source in ("fields", "shifted"):
        samples = read(archive / f"nodal_hermite_odd_{source}.csv")
        for r in samples:
            if r["M"] == "32":
                tuned.append(dict(sphere="centered" if source == "fields" else source, **r))
    assert len(tuned) == 12
    write("hermite_tuned", tuned)
    for size in (8, 16):
        for degree in (1, 2, 3):
            def median(projection):
                sample = [float(r["gravity_s"]) for r in timing if r["method"] == "jet"
                          and int(r["M"]) == size and int(r["degree"]) == degree
                          and r["projection"] == projection]
                assert len(sample) == 12
                return statistics.median(sample)
            print("Field time ratio", size, degree, median("new") / median("old"))
    bow = read(archive / "bow_shock_adaptive.csv")
    primitive = read(archive / "bow_shock_primitive.csv")
    write("primitive_seeds", read(archive / "bow_shock_primitive_seeds.csv"))
    differences = []
    for mode in ("adaptive", "primitive"):
        differences.extend(r for r in read(archive / f"bow_shock_{mode}_l1.csv")
                           if r["first"] == r["second"] == mode and r["end"] in ("16", "32"))
    assert len(differences) == 12
    for pair in zip(differences[:6], differences[6:], strict=True):
        control, trial = pair
        assert all(control[k] == trial[k] for k in ("end", "n", "m"))
        assert all(float(trial[k]) < float(control[k]) for k in ("rho_rel_L1", "p_rel_L1"))
    write("primitive_l1", differences)
    rows = []
    for n in (25, 37, 49, 61):
        for end in ((16, 32, 40) if n == 49 else (16, 32)):
            sample = {"n": n, "start": {16: 7, 32: 16, 40: 32}[end], "end": end}
            for solver in ("guarded", "damped", "adaptive"):
                entry, = [r for r in bow if int(r["n"]) == n and int(r["end"]) == end
                          and r["solver"] == solver]
                sample[solver] = entry["peak"]
            current, = [r for r in primitive if int(r["n"]) == n and int(r["end"]) == end]
            sample["primitive"] = current["peak"]
            rows.append(sample)
    write("bow", rows)
    second = read(archive / "bow_shock_adaptive_seed.csv")
    other = read(archive / "bow_shock_adaptive_49.csv")
    sensitivities = []
    for seed in (12345, 12346, 12347, 12348):
        records = {12345: bow, 12346: second}.get(seed, other)
        selected = {r["solver"]: float(r["peak"]) for r in records if
                    int(r.get("seed", seed)) == seed and r.get("n", "49") == "49"
                    and r.get("end", "16") == "16"}
        g, a = selected["guarded"], selected["adaptive"]
        sensitivities.append(dict(seed=seed, guarded=g, adaptive=a, change_pct=100*(a/g - 1)))
    write("bow_seeds", sensitivities)
    write("bow_resolution", [r for r in read(archive / "bow_shock_adaptive_l1.csv")
                             if r["first"] == r["second"] == "adaptive" and r["end"] == "32"])
    profiles = read(archive.parent / "ensman_convergence" / "comparison.csv")
    subset = [r for r in profiles if r["series"] == "fixed" and r["pair"] in ("M1-M3", "M2-M3")
              and (r["region"], r["field"]) in (("outside", "f"), ("surface", "Trad"))]
    assert len(subset) == 64 and all(r["common_shells"] == "80" for r in subset)
    write("ensman", subset)
    fluxes = read(archive.parent / "ensman_convergence" / "flux.csv")
    write("ensman_flux", [r for r in fluxes if r["pair"] == "M1-M3" and r["shells"] == "10240"
                          and (r["region"], r["field"]) in (("outside", "f"), ("surface", "Trad"))])
    runs = read(archive.parent / "ensman_convergence" / "runs.csv")
    cache = read(archive.parent / "ensman_convergence" / "cache_validation.csv")
    assert len(runs) == 94 and len(cache) == 4
    accelerated = [r for r in runs if r["sampled_comparisons"]]
    assert len(accelerated) == 14
    assert sum(int(r["sampled_comparisons"]) for r in accelerated) == 4629513
    assert max(float(r["worst_normalized_error"]) for r in accelerated) < 1.48e-13
    assert max(float(r["max_Trad_K"]) for r in cache) < 4.54e-11
    write("surface", [r for r in read(archive.parent / "ensman_convergence" / "surface.csv")
                      if r["partition"] == "1280" and int(r["shells"]) >= 1280])
    history = read(archive / "bow_shock_damping_history.csv")
    replay = read(archive / "bow_shock_damping_replay.csv")
    for dataset, name, columns in [
            (history, "sphere", ("step", "time", "guarded_36", "damped")),
            (replay, "switch", ("step", "time", "guarded", "guarded_to_damped",
                                 "damped_to_guarded", "damped"))]:
        filtered = [{k: r[k] for k in columns} for r in dataset
                    if 8 < float(r["time"]) <= 9.25]
        assert len(filtered) == 305
        write(name, filtered)
    for lo, hi in [(7, 16), (16, 32)]:
        print("Recorded maxima", lo, hi, [max(float(r[k]) for r in history
              if lo < float(r["time"]) <= hi) for k in ("guarded_36", "damped")])


def physics():
    gravity = diagnostics("gravity.log", "problem=gravity")
    assert len(gravity) == 18
    assert all(float(r["residual"]) < 1e-10 for r in gravity)
    write("gravity", gravity)
    tests = ET.parse(work / "beams.xml").getroot()
    assert tests.get("failures") == "0" and tests.get("tests") == "2"
    beams = [dict(model=test.get("classname"), order=p.get("name")[-1],
                  rate_l2=p.get("value")) for test in tests.iter("testcase")
             for p in test.iter("property")]
    assert len(beams) == 6
    write("beams", beams)
    rows = []
    waves = iter(diagnostics("magnetic.log", "wave_l1="))
    for case, model, result in zip(diagnostics("magnetic.log", "problem="),
                                   diagnostics("magnetic.log", "mode=mhd"),
                                   diagnostics("magnetic.log", "steps="), strict=True):
        wave = next(waves) if case["problem"] == "alfven_wave" else {"wave_l1": "", "rho_l1": ""}
        rows.append(dict(**case, **model, **result, **wave))
    assert len(rows) == 12 and next(waves, None) is None
    assert {(r["problem"], r["solver"], r["cleaning"]) for r in rows} == {
        (p, s, c) for p in ("alfven_wave", "brio_wu", "orszag_tang")
        for s in ("hll", "hlld") for c in ("ct", "glm")}
    write("mhd", rows)
    segments = [diagnostics("adaptive.log", key) for key in
                ("problem=", "mode=mhd", "amr dimensions=", "steps=", "wave_l1=")]
    adaptive = [dict(**case, **solver, **mesh, **stats, **err)
                for case, solver, mesh, stats, err in zip(*segments, strict=True)]
    variants = {("2", "ct", "patch", "5"), ("2", "glm", "patch", "5"),
                ("3", "ct", "octree", "2"), ("2", "ct", "patch", "1"),
                ("3", "ct", "patch", "1")}
    assert len(adaptive) == 10
    for variant in variants:
        pair = [r for r in adaptive if (r["dimensions"], r["cleaning"], r["layout"],
                                        r["layout_changes"]) == variant]
        sync, sub = pair
        assert sync["stepping"] == "synchronized" and sub["stepping"] == "subcycle"
        assert all(sync[k] == sub[k] for k in ("cells", "patches", "coarse_fine_faces"))
        assert int(sync["cell_updates"]) > int(sub["cell_updates"])
    for r in adaptive:
        assert r["solver"] == "hlld" and int(r["coarse_fine_faces"]) > 0
        assert int(r["finest_level"]) == 1 and min(float(r[k]) for k in ("min_p", "min_rho")) > 0
        assert abs(float(r["mass"])-1) < 1e-9 and abs(float(r["energy"])-0.66) < 1e-9
        assert int(r["fine_steps"]) == int(r["steps"]) * (2 if r["stepping"] == "subcycle" else 1)
        if r["cleaning"] == "ct":
            assert max(float(r[k]) for k in ("divB_modal_max", "Bn_jump_max")) < 1.e-10
    write("adaptive_mhd", adaptive)
    profiles = read(work / "radial.csv")
    totals = read(work / "rotation.csv")
    assert len(profiles) == 800 and len(totals) == 4
    for level in ("1", "2"):
        pair = [r for r in totals if r["levels"] == level]
        assert {r["spin"] for r in pair} == {"0", "1"}
        for r in pair:
            assert float(r["final_time"]) == 0.01 and int(r["layout_changes"]) > 1
            angle = math.sqrt(3) * float(r["omega_component"]) * float(r["final_time"])
            assert math.isclose(angle, int(r["spin"]) * math.pi/2)
        for count in ("32768", "262144"):
            points = [r for r in profiles if r["levels"] == level and r["directions"] == count]
            assert [float(p["radius"]) for p in points] == [i / 400 for i in range(1, 201)]
            for point in points:
                assert float(point["time"]) == float(pair[0]["final_time"])
                assert math.isclose(float(point["rotating_minus_fixed"]),
                                    float(point["rho_rotating"]) - float(point["rho_fixed"]),
                                    abs_tol=5e-15)
    write("rotation", totals)
    write("radial", profiles)
    regression = diagnostics("targets.log", "Alfven solver=")
    fixed = diagnostics("targets.log", "Alfven fixed HLLD")
    assert {(r["cleaning"], int(r["step"])) for r in fixed} == {
        (c, n) for c in ("ct", "glm") for n in (68, 272)}
    write("alfven_fixed", fixed)
    wave = read(work / "alfven.csv")
    assert len(regression) == len(wave) == 12
    for row in wave:
        expected, = [r for r in regression if r["solver"] == row["solver"] and
                     r["cleaning"] == row["cleaning"] and r["n"] == row["width"]]
        for col, reference in (("mean_l1", "wave_l1"), ("rho_l1", "rho_l1")):
            assert math.isclose(float(row[col]), float(expected[reference]), rel_tol=1.e-8)
        for key in ("divB_modal_max", "Bn_jump_max"):
            row[key] = expected[key]
    write("alfven", wave)
    contact = read(work / "mixed_contact.csv")
    assert len(contact) == 8
    for integrator in ("rk", "ader"):
        sequence = [r for r in contact if r["integrator"] == integrator]
        assert [int(r["width"]) for r in sequence] == [4, 8, 16, 32]
        previous = None
        for r in sequence:
            assert float(r["time"]) == 0.01
            error = float(r["density_l1"])
            r["rate"] = "" if previous is None else math.log2(previous / error)
            previous = error
    write("mixed_contact", contact)
    amr = read(work / "amr.csv")
    leaves = read(work / "leaves.csv")
    restarts = read(work / "restart.csv")
    assert len(amr) == 8 and {r["layout"] for r in restarts} == {"patch", "octree"}
    assert all(int(r["arrays_equal"]) == 7 for r in restarts)
    assert len(leaves) == sum(int(r["patches"]) for r in amr if r["integrator"] == "rk")
    for name, table in (("amr", amr), ("leaves", leaves), ("restart", restarts)):
        write(name, table)
    thermal = []
    for state, end in (("heating", 160000), ("cooling", 980000)):
        for rank in range(1, 4):
            path = f"ensman/{state}_m{rank}_80_standard/console.log"
            case, = diagnostics(path, "problem=")
            result, = diagnostics(path, "steps=")
            assert case["problem"] == f"ensman_{state}_m{rank}" and float(case["final_time"]) == end
            assert case["width"] == "80" and case["order"] == "1"
            thermal.append(dict(**case, **result))
    write("thermal", thermal)


def exchange():
    table = []
    for rank in (1, 2, 3):
        for order in range(1, 2 if rank == 1 else 5):
            for ratio in (1, 4):
                directory = work / "exchange" / f"m{rank}_s{order}_R{ratio}"
                data = read(directory / f"radiation_m{rank}.csv")
                assert len(data) == 64

                def mean(col):
                    return sum(Decimal(line[col]) for line in data) / len(data)

                e0 = Decimal("0.01005") + ratio * Decimal("0.0001")
                p0 = Decimal("0.01")
                et = mean("gas_energy") + ratio * mean("E")
                pt = mean("gas_momentum") + ratio * mean("F")
                amp = np.ptp([float(x["E"]) for x in data])
                table.append(dict(rank=rank, order=order, ratio=ratio,
                                  energy_relative=abs(et-e0)/e0, momentum_relative=abs(pt-p0)/p0,
                                  radiation_range=amp))
    print("Weighted exchange maxima", *(max(x[key] for x in table)
          for key in ["energy_relative", "momentum_relative"]))
    write("exchange", table)


def sod():
    directory = work / "sod"
    path = args.source / "benchmark" / "srhd_sod" / "compare.py"
    spec = importlib.util.spec_from_file_location("compare", path)
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    states = reference.compare(directory)
    rows = read(directory / "errors.csv")
    assert len(rows) == 6
    write("sod", rows)
    patch = work / "sod_amr"
    leaf = reference.compare(patch)
    assert all(len(profile[0]) - 1 < width for (width, _), profile in leaf.items())
    patch_rows = read(patch / "errors.csv")
    previous = read(archive.parent / "srhd_sod/amr_results/errors.csv")
    for r, old in zip(patch_rows, previous, strict=True):
        assert (r["width"], r["solver"]) == (old["width"], old["solver"])
        for field in ("rho_L1", "vx_L1", "p_L1", "contact_rho_L1"):
            assert math.isclose(float(r[field]), float(old[field]), rel_tol=1e-7)
    write("sod_amr", patch_rows)
    x = (np.arange(36, 50, dtype=float) + 0.5) / 128
    table = {"x": x, "exact": reference.exact(x)[0]}
    for flux in ("hll", "hllc"):
        table[flux] = reference.numerical(states[128, flux], x)[0]
    write("contact", [dict(zip(table, v)) for v in zip(*table.values())])
    write("fronts", [dict(contact=reference.CONTACT_X, shock=reference.SHOCK_X,
                          left=reference.LEFT, right=reference.RIGHT)])


def mms():
    data = []
    for key in ("hydro", "radiation", "coupled"):
        rows = read(work / ("mms_" + key + ".csv"))
        fields = {"all"}
        if key != "hydro":
            fields.update(("Fx", "Fy", "Fz", "Er"))
        if key != "radiation":
            fields.update(("mx", "my", "mz", "rho", "Eg"))
        assert len(rows) == 12 * len(fields)
        assert all(r["mode"] == key and float(r["time"]) == 0.05 for r in rows)
        group = {(int(r["order"]), int(r["width"])): r for r in rows if r["field"] == "all"}
        for s in range(1, 5):
            previous = None
            for n in (8, 16, 32):
                assert {r["field"] for r in rows if int(r["order"]) == s
                        and int(r["width"]) == n} == fields
                entry = group[s, n]
                error = float(entry["relative_l2"])
                if previous is not None:
                    rate = math.log2(previous / error)
                    assert abs(rate - float(entry["rate_l2"])) < 1.e-6
                    print(key, s, n, rate)
                previous = error
        data.extend(rows)
    write("mms", data)


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", type=Path)
    parser.add_argument("--source", type=Path, default=root.parent)
    parser.add_argument("--out", type=Path, default=root / "data")
    args = parser.parse_args()
    work = args.measurements
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    archive = args.source / "benchmark" / "results"
    regression()
    archived()
    comparisons()
    multigroup()
    physics()
    exchange()
    sod()
    mms()
