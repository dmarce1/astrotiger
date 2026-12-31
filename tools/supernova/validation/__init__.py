"""Independent Double_Det reconstruction. Engineering evidence only."""

from configparser import ConfigParser
from hashlib import sha256
from math import isfinite
import re

from ..merger_stability import audit, read_rows
from ..merger_stability_profiles import inventory, read_profile


# These require new measurements and science review. A caller-supplied flag,
# a passing replay or an archived pilot cannot certify any of them.
OPEN = {
    "A": "Unforced orbit, heating, Jz drift, shell mapping and real free impact unresolved",
    "B": "Impact mixture, shock-reaction separation and independent fronts unresolved",
    "C": "Integrated workloads and allocation margin unverified",
    "D": "Full tracer coverage, reaction validation, expansion and sampling unverified",
    "E": "No qualified unseeded resolution study",
    "F": "No physical ejecta, ARTIS realization or matched observations",
}


def report(kind, **results):
    return dict(version=1, model="Double_Det", reconstruction="independent", kind=kind,
                scientific_status="unresolved", gaps=OPEN, **results)


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(262144), b""):
            value.update(block)
    return value.hexdigest()


def number(x, low=0.):
    if type(x) not in (int, float) or not isfinite(x) or x < low:
        raise ValueError(f"Expected finite value >= {low}, got {x!r}")
    return x


def identity(meta):
    if (meta["origin"] not in ("synthetic", "seeded", "unseeded")
            or meta["fixture_id"] not in ("detached", "mixed_stream", "hot_front")
            or meta["backend"] not in ("cpu", "cuda")
            or type(meta["localities"]) is not int or meta["localities"] < 1
            or not re.fullmatch("[0-9a-f]{40}", meta["source_revision"])):
        raise ValueError("Unknown run provenance")
    for key in ("config", "checkpoint", "tracer_prefix", "binary", "primary", "secondary"):
        if not re.fullmatch("[0-9a-f]{64}", meta[key + "_sha256"]):
            raise ValueError("Invalid digest for " + key)


def pilot(root, config, source_revision, *, origin, fixture_id="detached", backend="cpu",
          localities=1, drive_km_s=100., passive=False, cutoff=1.e4, peer=None, scan=False):
    """Read closed native outputs. Use the published checkpoint as the prefix boundary."""
    from ..ejecta import History
    from ..merger_stability_history import Stream, checkpoint, compare

    setup = ConfigParser(interpolation=None)
    setup.read_string(config.read_text())
    if setup.get("dwd", "preset") != "Double_Det":
        raise ValueError("Expected Double_Det config")
    if (cutoff != 1.e4 or setup.getboolean("dwd", "regression", fallback=False)) and origin != "synthetic":
        raise ValueError("Test release and regression mesh belong in synthetic controls")
    files = dict(config=config, checkpoint=root / "restart.h5", tracer_prefix=root / "tracers.bin",
                 binary=root / "binary.csv", primary=root / "primary.data", secondary=root / "secondary.data")
    meta = dict(origin=origin, fixture_id=fixture_id, source_revision=source_revision,
                backend=backend, localities=localities)
    meta.update({name + "_sha256": digest(path) for name, path in files.items()})
    identity(meta)
    profiles = {}
    for name, mass in (("primary", 1.), ("secondary", .6)):
        zones = read_profile(files[name], mass)
        profiles[name] = dict(inventory(zones), radius_cm=zones[-1].outer)
    primary = profiles["primary"]
    history = History(files["tracer_prefix"])
    stream = Stream(history, primary["base_cm"], primary["radius_cm"])
    binary = audit(read_rows(files["binary"]), drive_km_s, not passive, cutoff, stream)
    binary["initial_atmosphere_g"] = checkpoint(root, binary)
    binary["restart_equal"] = None
    if peer is not None:
        compare(root, peer)
        binary["restart_equal"] = True
        meta["peer_checkpoint_sha256"] = digest(peer / "restart.h5")
    candidates = None
    if scan:
        from ..double_det import search
        candidates = {}
        for fuel, tracer, mass, before, time, *rest in search(root):
            if fuel not in candidates or time < candidates[fuel]["time_s"]:
                candidates[fuel] = dict(time_s=float(time), before_s=float(before),
                                         id=tracer, mass_g=mass)
    return report("pilot", provenance=meta, profiles=profiles, binary=binary,
                  fuel_candidates=candidates, diagnostics=diagnostics(binary, primary))


def diagnostics(binary, primary):
    torque = abs(binary["final"]["drive_dJz"])
    error = binary["max_absolute_errors"]["Jz"]
    dx = number(binary["initial_dx_cm"])
    if not dx:
        raise ValueError("Invalid mesh")
    depth = number(primary["radius_cm"]) - number(primary["base_cm"])
    if depth <= 0:
        raise ValueError("Invalid isolated shell")
    stream = binary["stream"]
    switch = binary["switch_cycle"]
    measured = bool(switch is not None and switch > 0 and binary["cutoff"] == 1.e4
                    and not binary["fallback_samples"] and not binary["missing_L1_samples"]
                    and not binary["driving"] and binary["time_s"] > binary["switched_s"] > 0
                    and binary["max_L1_rho"] >= binary["cutoff"])
    return dict(primary_shell_cells_upper_bound=depth / dx,
                Jz_residual_over_drive=error / torque if torque else None,
                rise_without_net_heat_K=(stream["max_tracer_rise_K"]
                                         if binary["final"]["heat_erg"] == 0 else None),
                threshold_release_followed=measured,
                free_crossing_g=stream["first_crossings_after_release_g"] if measured else None,
                first_entry_candidate=stream["sphere_entry_candidate"])
