"""Deterministic probe and transport fixtures. No hydrodynamics or burning."""

from hashlib import sha256
from math import pi

from ..merger_stability_profiles import SUN
from . import report
from .events import study
from .late import SPECIES, comparison, controlled_ejecta, controlled_history


def _label(value):
    # Test identifiers only, deliberately outside the native pilot path.
    return sha256(("synthetic:" + str(value)).encode()).hexdigest()


def _passages(t, speed, distance):
    return [dict(time_s=t+i, path_cm=distance + i*(speed+1.e7), advected_cm=i*1.e7,
                 fuel_before=.5, fuel_after=.1, fresh=True, pressure_ratio=3.,
                 heat_erg_g=2.e17, burn_lag_cm=1.e6) for i in range(4)]


def runs():
    result = {}
    for name, dx, dt, factor in (("coarse", 4.e6, .01, .90), ("middle", 2.e6, .01, .98),
                                 ("fine", 1.e6, .01, 1.), ("half_dt", 1.e6, .005, 1.01)):
        meta = dict(origin="synthetic", fixture_id="detached", source_revision=_label("fixture")[:40],
                    backend="cpu", localities=1, config_sha256=_label(name + "config"),
                    checkpoint_sha256=_label(name + "checkpoint"), binary_sha256=_label(name + "binary"),
                    tracer_prefix_sha256=_label(name + "prefix"),
                    primary_sha256=_label("primary"), secondary_sha256=_label("secondary"))
        stream = dict(first_crossings_after_release_g=1.e23, max_tracer_rise_K=1.e6,
                      sphere_entry_candidate=dict(id=7, time_s=3.))
        binary = dict(drive_km_s=100., cutoff=1.e4, burning=True, switch_cycle=round(2/dt),
                      time_s=3., switched_s=2., max_L1_rho=1.e4, driving=False, fallback_samples=0, missing_L1_samples=0,
                      initial_dx_cm=dx, final=dict(drive_dJz=-1.e43, heat_erg=0.),
                      max_absolute_errors=dict(Jz=1.e39), stream=stream, restart_equal=True)
        radius = 5.e8
        pilot = report("pilot", provenance=meta, binary=binary,
                       profiles=dict(primary=dict(radius_cm=radius, base_cm=4.4e8)))
        result[name] = dict(pilot=pilot, end_s=22., dt_s=dt, initial_mesh_sha256=_label(dx), start="direct",
                            controls=dict(build="fixture", network="prescribed", limiter="fixture",
                                          gravity="fixed", grid_phase="center", spin="corotating",
                                          separation=2.88e9, tagging="fixed"),
                            impact=dict(id=7, crossing_s=2.5, time_s=3., surface_shock=True,
                                        continuous_stream=True),
                            he_onset_s=4., shell_radius_cm=radius,
                            lateral_he=_passages(5., factor*pi*radius/3., 2.e8),
                            inward_shock=dict(start_s=5., focus_s=9., compression_end_s=10.,
                                              start_radius_cm=4.e8, focus_radius_cm=1.e7),
                            co_onset_s=9.5, outgoing_co=_passages(11., factor*1.e8, 1.e7),
                            companion=[dict(track_id="secondary", time_s=t, bound_g=.6*SUN,
                                            total_bound_g=.6*SUN, velocity_cm_s=[0., 0., 0.])
                                       for t in (18., 22.)])
    return result


def replay():
    matrix = runs()
    positive = study(matrix)
    del matrix["half_dt"]["outgoing_co"]
    reversal = study(matrix)
    # Discard later probes in the no-onset control.
    for name, row in matrix.items():
        matrix[name] = {k: row[k] for k in ("pilot", "end_s", "dt_s", "initial_mesh_sha256",
                                            "start", "controls", "impact")}
    null = study(matrix)
    snapshot = dict(phase="primary_ejecta_at_secondary", flash_zero_s=7.5, time_s=15.,
                    side_km=55000, frame="binary_com", network="prescribed", outside_msun=.01,
                    inside_msun=dict(dict.fromkeys(SPECIES, 0.), ni56=.3, fe52=.3, si28=.4, o16=.59))
    return report("replay", origin="synthetic", positive=positive, reversal=reversal, no_onset=null,
                  aperture=comparison(snapshot), transport=controlled_ejecta(*controlled_history()))
