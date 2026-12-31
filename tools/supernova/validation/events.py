"""Evaluate reduced probe measurements, keeping censored events and controls."""

from math import isclose, pi
import re

from . import diagnostics, identity, number, report


def front(probes, earliest, end, shell_radius=None):
    """Ordered shock passages in fresh fuel. Distances and flow integrals share a path."""
    if len(probes) < 4:
        return None
    previous = None
    speeds = []
    for p in probes:
        t, s, u = number(p["time_s"]), number(p["path_cm"]), number(p["advected_cm"], -1.e99)
        fuel, ash = number(p["fuel_before"]), number(p["fuel_after"])
        if not (earliest < t <= end and 0 <= ash < fuel <= 1 and ash <= .8*fuel
                and p["fresh"] is True and number(p["pressure_ratio"]) >= 2
                and number(p["heat_erg_g"]) > 0 and number(p["burn_lag_cm"]) > 0):
            return None
        if previous:
            t0, s0, u0 = previous
            if t <= t0 or s <= s0 or s - s0 <= u - u0:
                return None
            speeds.append(((s - s0) - (u - u0)) / (t - t0))
        previous = t, s, u
    if shell_radius is not None and s < pi * shell_radius:
        return None
    first = probes[0]
    speed = ((s - first["path_cm"]) - (u - first["advected_cm"])) / (t - first["time_s"])
    return dict(first_s=first["time_s"], last_s=t, speed_cm_s=speed, intervals_cm_s=speeds,
                max_lag_cm=max(p["burn_lag_cm"] for p in probes))


def companion(samples, after, end):
    """Retain a measured track. Material tagged as donor need not be a bound star."""
    if len(samples) < 2:
        raise ValueError("Need multiple companion measurements")
    previous = after
    for p in samples:
        time = number(p["time_s"])
        if (not previous < time <= end or p["track_id"] != samples[0]["track_id"]
                or not p["track_id"] or not number(p["bound_g"]) <= number(p["total_bound_g"])
                or len(p["velocity_cm_s"]) != 3):
            raise ValueError("Inconsistent companion track")
        for velocity in p["velocity_cm_s"]:
            number(velocity, -3.e10)
        previous = time
    return dict(samples=samples, delta_bound_g=samples[-1]["bound_g"] - samples[0]["bound_g"],
                survival="unresolved")


def sequence(run):
    pilot = run["pilot"]
    if (pilot["version"] != 1 or pilot["model"] != "Double_Det" or pilot["kind"] != "pilot"
            or pilot["reconstruction"] != "independent"):
        raise ValueError("Need v1 Double_Det pilot")
    identity(pilot["provenance"])
    binary = pilot["binary"]
    data = diagnostics(binary, pilot["profiles"]["primary"])
    end = number(run["end_s"])
    if end < number(binary["time_s"]):
        raise ValueError("Observation ends before pilot")
    events = dict(until_s=end, last_stage="no_measured_release", metrics={},
                  absolute_errors=binary["max_absolute_errors"],
                  restart_equal=binary["restart_equal"], diagnostics=data)
    if not data["threshold_release_followed"]:
        return events
    release = number(binary["switched_s"])
    events.update(release_s=release, last_stage="released")
    hit = data["first_entry_candidate"]
    if (not hit or not number(data["free_crossing_g"])
            or not release < number(hit["time_s"]) <= binary["time_s"]):
        return events
    events.update(last_stage="entry_candidate")
    impact = run.get("impact")
    if not impact or not (impact["id"] == hit["id"] and impact["time_s"] == hit["time_s"]
                          and release < number(impact["crossing_s"]) <= hit["time_s"]
                          and impact["surface_shock"] is True and impact["continuous_stream"] is True):
        return events
    events.update(last_stage="impact", impact_s=hit["time_s"])
    if "he_onset_s" not in run:
        return events
    onset = number(run["he_onset_s"])
    if not events["impact_s"] <= onset < end or not binary["burning"]:
        raise ValueError("Inconsistent helium candidate")
    events.update(last_stage="he_candidate", he_onset_s=onset)
    radius = number(run["shell_radius_cm"])
    he = front(run.get("lateral_he", []), onset, end, radius)
    if not radius or he is None:
        return events
    events.update(last_stage="he_travel", he=he)
    events["metrics"]["he_speed_cm_s"] = he["speed_cm_s"]
    shock = run.get("inward_shock")
    if not shock:
        return events
    start, focus, passed = (number(shock[k]) for k in ("start_s", "focus_s", "compression_end_s"))
    if not (onset <= start < focus <= passed < end and focus >= he["last_s"]
            and number(shock["start_radius_cm"]) > number(shock["focus_radius_cm"])):
        return events
    events.update(last_stage="shock_focus", focus_s=focus, compression_end_s=passed)
    if "co_onset_s" not in run:
        return events
    carbon = number(run["co_onset_s"])
    if not focus <= carbon < end:
        raise ValueError("Carbon candidate outside post-focus window")
    events.update(last_stage="co_candidate", co_onset_s=carbon)
    co = front(run.get("outgoing_co", []), max(passed, carbon), end)
    if co is not None:
        events.update(last_stage="post_compression_co_travel", co=co)
        events["metrics"].update(co_speed_cm_s=co["speed_cm_s"], delay_s=carbon - onset)
        if "companion" in run:
            events["companion"] = companion(run["companion"], co["last_s"], end)
    return events


def change(x, y):
    """Signed difference, relative to the finer value when available."""
    return dict(delta=y-x, relative=abs(y-x)/abs(y) if y else None)


def study(runs):
    """Three direct initializations plus an independent fine timestep comparison."""
    if set(runs) != {"coarse", "middle", "fine", "half_dt"}:
        raise ValueError("Expected coarse, middle, fine and half_dt")
    keys = ("coarse", "middle", "fine", "half_dt")
    events = {k: sequence(runs[k]) for k in keys}
    rows = [runs[k] for k in keys]
    configs = [r["pilot"]["provenance"] for r in rows]
    for field in ("source_revision", "origin", "fixture_id", "backend", "localities",
                  "primary_sha256", "secondary_sha256"):
        if len({p[field] for p in configs}) != 1:
            raise ValueError("Mixed study provenance: " + field)
    if configs[0]["origin"] == "seeded":
        raise ValueError("Seeded controls are separate from the study")
    if any(len({p[key] for p in configs}) != 4 for key in ("checkpoint_sha256", "tracer_prefix_sha256")):
        raise ValueError("Reused run output")
    controls = rows[0]["controls"]
    for key in ("build", "limiter", "network", "gravity", "grid_phase", "spin", "separation", "tagging"):
        if controls[key] is None or controls[key] == "":
            raise ValueError("Missing matched control: " + key)
    for row in rows:
        if (row["start"] != "direct" or row["controls"] != controls
                or row["end_s"] != rows[0]["end_s"]
                or not re.fullmatch("[0-9a-f]{64}", row["initial_mesh_sha256"])):
            raise ValueError("Require matched direct starts and observation windows")
        b = row["pilot"]["binary"]
        if b["drive_km_s"] != 100 or b["cutoff"] != 1.e4 or b["burning"] is not True:
            raise ValueError("Use the reference drive and active burning")
    meshes = [r["initial_mesh_sha256"] for r in rows]
    dx = [number(r["pilot"]["binary"]["initial_dx_cm"]) for r in rows]
    dt = [number(r["dt_s"]) for r in rows]
    if not (len(set(meshes[:3])) == 3 and meshes[2] == meshes[3]
            and dx[0] > dx[1] > dx[2] == dx[3] > 0
            and dt[0] == dt[1] == dt[2] > 0 and isclose(dt[2], 2*dt[3], rel_tol=1.e-12)):
        raise ValueError("Need independent mesh and timestep refinements")
    comparisons = {}
    for left, right in zip(keys, keys[1:]):
        a, b = events[left], events[right]
        comparisons[left + "_to_" + right] = {
            name: change(a["metrics"][name], b["metrics"][name])
            for name in a["metrics"].keys() & b["metrics"].keys()}
    stages = [events[k]["last_stage"] for k in keys]
    same = len(set(stages[1:])) == 1
    supported = same and stages[-1] == "post_compression_co_travel"
    targets = supported and all(d["relative"] is not None and d["relative"] < .05
                                for key in ("middle_to_fine", "fine_to_half_dt")
                                for d in comparisons[key].values())
    return report("study", origin=configs[0]["origin"], controls=controls,
                  provenance=dict(zip(keys, configs)), dx_cm=dx, dt_s=dt, events=events,
                  changes=comparisons, finest_stages_match=same, front_targets_met=targets,
                  assessment=("resolution dependent" if not same or (supported and not targets)
                              else "numerical targets met" if targets else "incomplete sequence"))
