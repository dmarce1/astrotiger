"""Load and verify the OctoII profiles. Curves are unsmoothed cell averages."""

import sys
import csv
import os
from pathlib import Path
import re
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from tools import physical_constants as pc

ROOT = Path(os.environ.get("OCTOII_RESULTS", Path(__file__).resolve().parents[1]))
LABELS = ("M1", "M2", "M3")
# name, title, grid width, final time, common order
CASES = [
    ("gaussian_diffusion", "Gaussian diffusion", 32, 0.2, 1),
    ("streaming_wave", "Oblique streaming wave", 64, 0.2, 1),
    ("streaming_front", "Streaming front", 128, 0.2, 1),
    ("equilibrium_sphere", "Equilibrium sphere", 64, 0.2, 1),
    ("marshak", "Marshak wave", 256, 1.0, 1),
    ("ensman_heating", "Ensman heating sphere", 80, 160000, 1),
    ("ensman_cooling", "Ensman cooling sphere", 80, 980000, 1),
    ("subcritical_shock", "Subcritical shock", 32, 38300, 1),
    ("supercritical_shock", "Supercritical shock", 32, 7500, 1),
    ("radiating_blast", "Radiating blast", 64, 22000, 1),
    ("gaussian_pulse", "1D scattering pulse", 256, 0.2, 3),
    ("radiation", "Moving-material exchange", 64, 0.05, 1),
]


def rms(y):
    return np.sqrt(np.mean(y * y))


def load(spec, defaults=False):
    name, title, n, t, order = spec
    fields = []
    diagnostics = []
    for m in LABELS:
        key = name + "_" + m.lower()
        high_order = defaults and m != "M1"
        log_dir = "defaults" if high_order else "logs"
        profile_dir = "defaults" if high_order else "profiles"
        text = (ROOT / log_dir / (key + ".log")).read_text()
        metrics = {
            k: float(v)
            for k, v in re.findall(r"([a-zA-Z_][a-zA-Z_0-9]*)=([-+0-9.eE]+)(?:\s|$)", text)
        }
        assert (
            metrics["final_time"] == t
            and metrics["width"] == n
            and metrics["order"] == (3 if high_order else order)
            and metrics["steps"] > 0
        ), key
        assert metrics["clightRsla"] == 1, key
        assert metrics.get("energy_residual", 0) < 1e-8, key
        assert "problem=" + ("marshak" if key == "marshak_m1" else key) + " " in text
        p = ROOT / profile_dir / (key + ".csv")
        with p.open() as f:
            keys = next(f).strip().split(",")
            data = np.loadtxt(f, delimiter=",").T
        assert data.shape == (len(keys), n**3 if name == "gaussian_diffusion" else n)
        assert np.isfinite(data).all()
        a = dict(zip(keys, data))
        if fields:
            for k in (
                "x",
                "y",
                "z",
                "r",
                "phase_index",
                "E_ref",
                "Fx_ref",
                "E_telegraph",
                "F_telegraph",
            ):
                if k in a:
                    np.testing.assert_allclose(a[k], fields[0][k], rtol=1e-13, atol=1e-14)
        e = a["E"]
        assert min(e) > 0
        if "Fx" in a:
            np.testing.assert_allclose(np.mean(e), metrics["mean_energy"], rtol=1e-12)
            np.testing.assert_allclose(rms(e - a["E_ref"]), metrics["l2_E"], rtol=2e-10)
            assert np.all(np.hypot(np.hypot(a["Fx"], a["Fy"]), a["Fz"]) <= e * (1 + 1e-12))
        if name == "gaussian_diffusion":
            metrics["integrated_excess"] = 8 * np.mean(e - 1)
            np.testing.assert_allclose(
                metrics["integrated_excess"], 0.01 * np.pi**1.5 * 0.2**3, rtol=1e-8
            )
        if name == "gaussian_pulse":
            np.testing.assert_allclose(
                rms(e - a["E_telegraph"]), metrics["telegraph_l2_E"], rtol=2e-10
            )
        if name == "radiation":
            assert abs(np.mean(e + a["gas_energy"]) - 0.01015) < 1e-13
            assert abs(np.mean(a["F"] + a["gas_momentum"]) - 0.01) < 1e-13
        if name == "marshak":
            assert abs(np.mean(e + a["material"]) - 2e-12 - metrics["net_incident"]) < 1e-10
        if "rho" in a:
            assert min(a["rho"]) > 0 and min(a["Tgas"]) > 0 and min(a["Trad"]) > 0
            if name.endswith("shock"):
                metrics["wall_compression"] = a["rho"][0] / 7.78e-10
            if name.startswith("ensman"):
                metrics["inner_temperature_change_K"] = a["Tgas"][0] - a["Tgas_initial"][0]
        if "F" in a:
            c = pc.SPEED_OF_LIGHT if t > 1 else 1.0
            h = a["F"] / c / e
            assert np.max(abs(h)) < 1 + 1e-11
            if "Q" in a or "Qxxx" in a:
                p = a["P" if "P" in a else "Pxx"] / e
                q = a["Q" if "Q" in a else "Qxxx"] / e
                for side in [-1, 1]:
                    assert min((1 + side * h) * (p + side * q) - (h + side * p) ** 2) > -1.0e-10
        diagnostics.append(metrics)
        fields.append(a)
    return fields, diagnostics


def setup(spec, defaults=False):
    name, title, n, t, order = spec
    rows, diags = load(spec, defaults)
    fields = {k: np.array([a[k] for a in rows]) for k in rows[0]}
    a = rows[0]
    x = a.get("x", a.get("r"))
    label = "Position x"
    if "r" in a:
        label = "Radius r"
    plots = []

    def panel(title, y, ref=None, ref_title=None, **kwargs):
        assert y.shape == (3, len(x)), (name, title, y.shape, len(x))
        plots.append(dict(label=title, y=y, reference=ref, ref_title=ref_title, **kwargs))

    dims = f"{n} cells"
    time = f"t = {t:g}"
    if t > 1:
        time = f"t = {int(t):,} s"
    if "r" in a:
        dims = f"{n} shells"
    if "Fx" in a:
        dims = f"{n}³ cells"
    if name == "gaussian_diffusion":
        # The cells closest to each transverse midplane have centers at ±1/n.
        idx = (abs(a["y"]) == 1 / n) & (abs(a["z"]) == 1 / n)

        def cut(arr):
            return arr[..., idx].reshape(arr.shape[:-1] + (4, n)).mean(axis=-2)

        x = cut(x)
        panel(
            "Excess energy  ·  10⁻³",
            1e3 * (cut(fields["E"]) - 1),
            1e3 * (cut(a["E_ref"]) - 1),
            "P1 telegraph",
        )
        panel(
            "Axial flux  ·  10⁻³", 1e3 * cut(fields["Fx"]), 1e3 * cut(a["Fx_ref"]), "P1 telegraph"
        )
        note = "Each x sample averages the four cells nearest the axis. The telegraph solution is a linear comparison for this scattering pulse."
    elif name.startswith("streaming"):
        wave = name.endswith("wave")
        if wave:
            x = a["phase_index"] / n
            label = "Phase  ·  cycles"
        panel("Radiation energy", fields["E"], a["E_ref"], "Exact translation", exact=True)
        if wave:
            note = "The beam travels along (2, −3, 1). Each phase represents 4,096 cells. M2 and M3 agree to roundoff on this single beam."
        else:
            panel(
                "Leading edge  ·  energy",
                fields["E"],
                a["E_ref"],
                "Exact translation",
                exact=True,
                xlim=(0.08, 0.32),
            )
            note = "The periodic front moves along +x. All three profiles coincide to roundoff. The lower curves show the shared error at the discontinuities."
    elif name == "equilibrium_sphere":
        panel(
            "Excess energy  ·  10⁻²",
            (fields["E"] - 1) * 100,
            (a["E_initial"] - 1) * 100,
            "Diffusion limit",
        )
        panel("Radial flux  ·  10⁻³", fields["F"] * 1e3, a["F_initial"] * 1e3, "Diffusion limit")
        panel(
            "Luminosity  ·  10⁻²",
            fields["luminosity"] * 100,
            4 * np.pi * x * x * a["F_initial"] * 100,
            "Diffusion limit",
        )
        note = "The initial diffusion profile supplies the reference. Luminosity uses the flux at the shell center, so it differs from the numerical flux at a face."
    elif name == "marshak":
        panel("Material energy", fields["material"], xlim=(0, 0.32))
        panel("Radiation energy", fields["E"], log=True)
        panel("Radiation flux", fields["F"], xlim=(0, 0.32))
        note = "The hot bath is on the left. The material and flux panels focus on the heated region. The logarithmic energy panel spans the full slab."
    elif name.startswith("ensman"):
        x = x / 1e14
        label = "Radius  ·  10¹⁴ cm"
        panel(
            "Gas temperature  ·  kK",
            fields["Tgas"] / 1e3,
            a["Tgas_initial"] / 1e3,
            "Initial gas",
            edge=2.0,
        )
        panel("Radiation temperature  ·  kK", fields["Trad"] / 1e3, edge=2.0)
        panel("Luminosity  ·  10³⁸ erg/s", fields["luminosity"] / 1e38, edge=2.0)
        note = (
            "The central source brightens from 3.16 × 10³⁶ to 10³⁸ erg/s."
            if name.endswith("heating")
            else "The central source switches off from 10³⁸ erg/s."
        ) + " Shading marks the low-density exterior beyond 2 × 10¹⁴ cm."
    elif name.endswith("shock"):
        x = x / 1e10
        label = "Position  ·  10¹⁰ cm"
        critical = name.startswith("super")
        panel("Gas temperature  ·  K", fields["Tgas"])
        panel("Radiation temperature  ·  K", fields["Trad"])
        panel("Density / initial density", fields["rho"] / 7.78e-10)
        panel(
            "Flux  ·  " + ("10⁹" if critical else "10⁶") + " erg/cm²/s",
            fields["F"] / (1e9 if critical else 1e6),
        )
        note = f"Gas moving at {20 if critical else 6} km/s hits the left wall. The 32 cells give a coarse view of the precursor and temperature peak. Flux is signed along +x."
    elif name == "radiating_blast":
        x = x / 1e12
        label = "Radius  ·  10¹² cm"
        panel("Gas temperature  ·  kK", fields["Tgas"] / 1e3)
        panel("Velocity  ·  km/s", fields["v"] / 1e5)
        panel("Density  ·  g/cm³", fields["rho"], log=True)
        panel("Luminosity  ·  10⁴² erg/s", fields["luminosity"] / 1e42)
        note = "A 10⁴⁷ erg deposit heats the gas. M2 and M3 cap the initial reduced flux at 0.99 in the outer tail while retaining the prescribed luminosity."
    elif name == "gaussian_pulse":
        panel("Radiation energy", fields["E"], a["E_telegraph"], "P1 telegraph")
        panel("Radiation flux", fields["F"], a["F_telegraph"], "P1 telegraph")
        note = "All three models use third-order DG. The P1 telegraph solution has isotropic pressure, so it provides a reference for comparing closures."
    elif name == "radiation":
        panel("Radiation energy  ·  10⁻⁴", fields["E"] * 1e4)
        panel("Radiation flux  ·  10⁻⁶", fields["F"] * 1e6)
        panel("Gas energy change  ·  10⁻⁶", (fields["gas_energy"] - 0.01005) * 1e6)
        panel("Gas momentum change  ·  10⁻⁶", (fields["gas_momentum"] - 0.01) * 1e6)
        note = "All models use first-order DG. M1 uses four steps and M2 and M3 use six. The gas exchanges energy and momentum at fixed density."
        if defaults:
            name = "radiation_defaults"
            title = "Moving material at default orders"
            order = "1 / 3 / 3"
            note = "M1 uses order 1 and four steps. M2 and M3 each use order 3 and 27 steps. This comparison includes the change in discretization."
    else:
        raise ValueError(name)
    return dict(
        name=name,
        title=title,
        dims=dims,
        time=time,
        order=order,
        note=note,
        x=x,
        xlabel=label,
        plots=plots,
        diags=diags,
    )


def stats(cases):
    def write(path, rows):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(
                f,
                lineterminator="\n",
                fieldnames=list(dict.fromkeys(k for row in rows for k in row)),
            )
            w.writeheader()
            w.writerows(rows)

    d = []
    m = []
    for c in cases:
        for key, val in zip(LABELS, c["diags"]):
            d.append({"problem": c["name"], "model": key, **val})
        for p in c["plots"]:
            mask = np.ones(len(c["x"]), dtype=bool)
            if "xlim" in p:
                lower, upper = p["xlim"]
                mask = (c["x"] >= lower) & (c["x"] <= upper)
            for a, b in [(0, 1), (0, 2), (1, 2)]:
                diff = (p["y"][b] - p["y"][a])[mask]
                m.append(
                    dict(
                        problem=c["name"],
                        field=p["label"],
                        pair=LABELS[b] + " - " + LABELS[a],
                        n=mask.sum(),
                        rms=rms(diff),
                        max_abs=max(abs(diff)),
                        coordinate_at_max=c["x"][mask][np.argmax(abs(diff))],
                    )
                )
    write(ROOT / "diagnostics.csv", d)
    write(ROOT / "pairwise.csv", m)
