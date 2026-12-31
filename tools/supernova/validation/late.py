"""Phase-matched inventories and controlled ejecta/transport replay."""

from bisect import bisect_right
from math import fsum, isclose, log10, sqrt
from types import SimpleNamespace

import numpy as np

from ..expansion import assess
from ..merger_stability_profiles import SUN
from ..transport import light_curve, shell_densities, shell_velocity_moment, spectrum
from . import number, report
from .events import change


# Mehta et al. (arXiv:2602.23414v1), Table 1. Solar masses inside the comparison cube.
SPECIES = "he4 c12 o16 ne20 mg24 si28 s32 ar36 ca40 ti44 cr48 fe52 ni56".split()
REFERENCE = {
    "FLASH_approx13": (.01124, .3055, .3645, .006090, .01283, .2657, .1392, .02937,
                       .02948, .0008483, .0003187, .006388, .4305),
    "AREPO_alpha13": (.009459, .3073, .3840, .005592, .02042, .2668, .1967, .06250,
                      .07632, .002915, .004259, .02091, .2504),
}


def comparison(snapshot):
    """Only a matched epoch and aperture can be compared. Do not renormalize."""
    if (snapshot["phase"] != "primary_ejecta_at_secondary"
            or not isclose(number(snapshot["time_s"]) - number(snapshot["flash_zero_s"]),
                           7.5, abs_tol=1.e-8, rel_tol=0)
            or snapshot["side_km"] != 55000 or snapshot["frame"] != "binary_com"
            or not snapshot["network"]):
        raise ValueError("Need phase-matched FLASH 7.5 s comparison cube")
    inside = snapshot["inside_msun"]
    mass = fsum(map(number, inside.values()))
    if not isclose(mass + number(snapshot["outside_msun"]), 1.6, rel_tol=1.e-8) or mass <= .99*1.6:
        raise ValueError("Aperture mass loss or mismatch")
    differences = {name: {k: inside[k] - m for k, m in zip(SPECIES, ref)}
                   for name, ref in REFERENCE.items()}
    return dict(intermediate=snapshot, simulation_minus_reference_msun=differences,
                flash_end_s=14, final_yield=False)


def expansion(history, frame):
    """Check all samples, not just the intervals chosen by the late-time fit."""
    if history.rows.shape != (len(history.times), len(history.seeds), 10):
        raise ValueError("Incomplete trajectory grid")
    if (not np.isfinite(history.times).all() or np.any(np.diff(history.times) <= 0)
            or len(history.times) < 3):
        raise ValueError("Incomplete tracer clock")
    bounds = coverage(history)
    return dict(assess(history, **frame), reaction_domain=bounds)


def coverage(history):
    """Necessary domain checks only. Never infer validated rates from extrema."""
    rho_min = temp_min = float("inf")
    rho_max = temp_max = 0.
    for rows in history.rows:
        for start in range(0, len(rows), 8192):
            block = rows[start:start+8192]
            if (not np.isfinite(block).all() or np.any(block[:, 6:8] <= 0)
                    or np.any(block[:, 8] < 0) or np.any(block[:, 9] > 0)):
                raise ValueError("Invalid trajectory sample")
            rho_min = min(rho_min, float(block[:, 6].min()))
            rho_max = max(rho_max, float(block[:, 6].max()))
            temp_min = min(temp_min, float(block[:, 7].min()))
            temp_max = max(temp_max, float(block[:, 7].max()))
    span = float(history.times[-1] - history.times[0])
    return dict(rho_g_cm3=[rho_min, rho_max], T_K=[temp_min, temp_max], span_s=span,
                exceeds_fixed_ceiling=rho_max > 1.e8 or temp_max > 6.e9,
                exceeds_dense_ceiling=rho_max > 1.1e8 or temp_max > 6.e9 or span > 100,
                needs_cold_or_dilute_review=temp_min < 1.e7 or rho_min < 25,
                validated=False)


def radiation(edges, masses, shells, step=.25):
    epochs = light_curve(edges, masses, shells, range(1, 61), step_days=step)
    for epoch in epochs:
        if not (isclose(epoch.gamma + epoch.positrons, epoch.deposited + epoch.escaped, rel_tol=1.e-12)
                and isclose(epoch.generated_erg, epoch.escaped_erg + epoch.radiated_erg
                            + epoch.stored_erg + epoch.work_erg, rel_tol=1.e-10)):
            raise ValueError("Radioactive power or integrated energy mismatch")
    peak = max(range(len(epochs)), key=lambda i: epochs[i].luminosity)
    if not peak or peak + 15 >= len(epochs) or not epochs[peak+15].luminosity:
        raise ValueError("Missing interior peak or decline coverage")
    p = epochs[peak]
    waves = [3500, 4500, 5500, 6500, 8500]
    return dict(peak_erg_s=p.luminosity, sampled_rise_days=p.day, deposited_at_peak_erg_s=p.deposited,
                bolometric_dm15=2.5*log10(p.luminosity/epochs[peak+15].luminosity),
                days=[e.day for e in epochs], luminosity_erg_s=[e.luminosity for e in epochs],
                wavelength_A=waves, peak_continuum_erg_s_A=spectrum(p, waves))


def controlled_history():
    """Two prescribed expanding shells and one bound parcel. No nuclear integration."""
    masses = [.6*SUN, .4*SUN, .6*SUN]
    edges = [0., 8.e8, 1.6e9]
    times = np.array([1., 2., 4., 8.])
    rows = np.zeros((len(times), 3, 10))
    for i in range(2):
        # Choose the RMS speed of a uniform-density velocity shell.
        speed = sqrt(.6 * shell_velocity_moment(edges[i:i+2], [1.]))
        rows[:, i, 0] = speed*times
        rows[:, i, 3] = speed
    rows[:, :, 6] = 1.e5/times[:, None]**3
    rows[:, :, 7:] = [1.e7, 1.e10, -1.e11]
    rows[:, 2, 6] = 1.e6
    seeds = np.array([[masses[0], 1., 0.], [masses[1], 1., 0.], [masses[2], 0., 1.]])
    history = SimpleNamespace(times=times, rows=rows, seeds=seeds)
    # Final mass fractions are prescribed independently of the initial composition.
    products = [(0, {"ni56": .5, "fe56": .5}), (1, {"si28": 1.}), (2, {"o16": 1.})]
    return history, products, edges


def controlled_ejecta(history, products, edges):
    """Small synthetic transfer oracle. Never substitute this for reaction replay."""
    result = expansion(history, dict(explosion_s=0., origin=[0.]*3, bulk=[0.]*3))
    if not result["passed_tighter"]:
        raise ValueError("Tight homology check failed")
    domain = result["reaction_domain"]
    if domain["exceeds_fixed_ceiling"] or domain["needs_cold_or_dilute_review"]:
        raise ValueError("Outside the prescribed control domain")
    final = result["intervals"][-1]
    masses = [0.] * (len(edges)-1)
    shells = [{} for _ in masses]
    bound = {}
    if len(products) != len(history.seeds):
        raise ValueError("Missing abundance history")
    for i, (index, fractions) in enumerate(products):
        if index != i or not isclose(fsum(map(number, fractions.values())), 1., rel_tol=1.e-10):
            raise ValueError("Missing ID or nonclosing mass fractions")
        row = history.rows[-1, i]
        mass = float(history.seeds[i, 0])
        speed = float(np.linalg.norm(row[3:6]))
        target = bound
        if .5 * speed**2 + row[9] > 0:
            if speed > edges[-1]:
                raise ValueError("Velocity overflow")
            k = min(bisect_right(edges, speed)-1, len(masses)-1)
            masses[k] += mass
            target = shells[k]
        for name, fraction in fractions.items():
            target[name] = target.get(name, 0.) + mass * fraction
    shell_densities(edges, masses, shells)
    isotopes = {k: fsum(s.get(k, 0.) for s in shells) for k in set().union(*shells)}
    binned = .3*shell_velocity_moment(edges, masses)
    if not (isclose(binned, final["kinetic_erg"], rel_tol=1.e-10)
            and isclose(fsum(bound.values()), final["bound_g"], rel_tol=1.e-10)
            and isclose(fsum(isotopes.values()), final["unbound_g"], rel_tol=1.e-10)
            and isclose(fsum(masses) + fsum(bound.values()), 1.6*SUN, rel_tol=1.e-10)):
        raise ValueError("Velocity moment or mass closure failure")
    curve = radiation(edges, masses, shells)
    refined = radiation(edges, masses, shells, .125)
    return report("synthetic_transport", origin="synthetic", expansion=result, bound_g=bound,
                  ejecta_g=isotopes, velocity_cm_s=edges, shell_g=masses, shell_isotopes_g=shells,
                  binned_kinetic_erg=binned, grey=curve,
                  peak_step_change=change(curve["peak_erg_s"], refined["peak_erg_s"]),
                  reaction_model="prescribed fractions", artis=None, observations=None)
