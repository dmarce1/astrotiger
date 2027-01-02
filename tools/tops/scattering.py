"""Generate electron scattering from the archived LANL TOPS No. Free column."""

import csv
import gzip
import hashlib
import io
from itertools import groupby
import json
from math import fsum, log10, pi
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from generate import DIGEST, compositions, write_layers

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc

# CODATA 2022 (CGS, keV) and CIAAW 2024 abridged standard atomic weights.
M_U = pc.ATOMIC_MASS
SIGMA_T = pc.THOMSON_CROSS_SECTION
REST_KEV = pc.ELECTRON_REST_ENERGY_KEV
DENSITY_SCALE = 8 * pi / (pc.ELECTRON_COMPTON_WAVELENGTH)**3
MASS = dict(H=1.0080, He=4.0026, C=12.011, N=14.007, O=15.999, Ne=20.180,
            Na=22.990, Mg=24.305, Al=26.982, Si=28.085, P=30.974, S=32.06,
            Cl=35.45, Ar=39.95, K=39.098, Ca=40.078, Ti=47.867, Cr=51.996,
            Mn=54.938, Fe=55.845, Ni=58.693)
ARCHIVE = "fdf61606bfe4aaa530056a24a5a3c4812ea38035e2adeb002358bc9b68174696"
NODES, WEIGHTS = np.polynomial.legendre.leggauss(64)


def moments(theta, eta):
    """Number density and d ln n / d eta of an ideal relativistic electron gas."""
    # Poutanen (2017), Eqs. (6)-(10). x² is kinetic energy in units of kT.
    # Integrate the filled core analytically, then split at the Fermi surface.
    # The omitted occupation tails are exponentially small beyond 42 kT.
    start = np.maximum(eta - 42., 0.)
    edge = np.maximum(eta, 0.)
    p2 = theta * start * (2 + theta * start)
    number = p2 * np.sqrt(p2) / 3
    slope = np.zeros_like(number)
    for lo, hi in ((start, edge), (edge, edge + 42.)):
        width = (np.sqrt(hi) - np.sqrt(lo)) * 0.5
        energy = (np.sqrt(lo)[:, None] + width[:, None] * (1 + NODES))**2
        kinetic = theta[:, None] * energy
        f = 1 / (1 + np.exp(energy - eta[:, None]))
        # p² dp/dx = 2 theta^(3/2) x² (1+theta x²) sqrt(2+theta x²).
        terms = WEIGHTS * energy * (1 + kinetic) * np.sqrt(2 + kinetic) * f
        scale = width * (2 * theta * np.sqrt(theta))
        number += scale * terms.sum(axis=1)
        slope += scale * (terms * (1 - f)).sum(axis=1)
    return DENSITY_SCALE * number, slope / number


def electron_state(theta, density):
    # Start Newton's method at the classical or zero-temperature limit.
    # Rationalize the kinetic energy to avoid subtracting the rest energy.
    ratio = density / DENSITY_SCALE
    classical = np.log(ratio / (theta * np.sqrt(theta * pi / 2)))
    p2 = (3 * ratio)**(2/3)
    eta = np.where(classical < 0, classical, p2 / (theta * (1 + np.sqrt(1 + p2))))
    for _ in range(10):
        actual, blocking = moments(theta, eta)
        residual = np.log(density / actual)
        if np.max(np.abs(residual)) < 1.e-12:
            return eta, blocking
        eta += residual / blocking
    raise ArithmeticError("Fermi-Dirac density inversion failed")


def rosseland(kev, eta):
    # Poutanen (2017), arXiv:1606.09466 Eqs. (35)-(39), Table 1, 2-300 keV.
    # This single correction includes both Klein-Nishina and degeneracy effects.
    xi = np.exp(eta * (0.682 - 0.0454 * eta))
    f1 = 1 + xi * (0.24 + 0.0043 * xi)
    f2 = 1 + xi * (0.050 - 0.0067 * xi)
    f3 = 1 + xi * (-0.037 + 0.0031 * xi)
    return 1 / (f1 * (1 + (kev / (43.3 * f2))**(0.885 * f3)))


def correction(kev, density):
    theta = kev / REST_KEV
    eta, blocking = electron_state(theta, density)
    # For strong degeneracy, continue from eta=7 using the relative loss
    # of available final states. The polynomial would turn over beyond 7.
    hot = rosseland(np.maximum(kev, 2.), np.minimum(eta, 7.))
    strong = eta > 7.
    if strong.any():
        _, boundary = moments(theta[strong], np.full(strong.sum(), 7.))
        hot[strong] *= blocking[strong] / boundary
    # Match the elastic Pauli limit at zero to the fit at 2 keV at fixed
    # degeneracy. Do not multiply the fitted opacity by a second Pauli factor.
    factor = np.where(kev < 2., blocking + 0.5 * kev * (hot - blocking), hot)
    if not np.all((factor > 0) & (factor <= 1)):
        raise ArithmeticError("Invalid electron scattering correction")
    return factor


def electrons(archive, number, index):
    for band, *_ in sorted(index["batches"][1:], key=lambda entry: entry[1]):
        path = f"raw/{int(number):03d}_{band}.txt.gz"
        text = gzip.decompress(archive.read(path)).decode()
        intro, *blocks = text.split("Rosseland and Planck opacities and free electrons")
        if f"GN93{int(number):03d}" not in intro:
            raise ValueError(path)
        for block in blocks:
            header, *rows = block.strip().splitlines()
            if "No. Free" not in header:
                raise ValueError(path)
            kev = float(header.split()[-1])
            for line in rows:
                density, _, absorption, free, _ = line.split()
                yield kev, float(density), float(absorption), float(free)


def table(number, rows, archive, index, composition):
    x, y, z = index["composition_X_Y_Z"][number]
    metals = index["metals"]
    inverse_mass = (x / MASS["H"] + y / MASS["He"] +
                    z * fsum(w / MASS[a] for a, w in metals) / fsum(w for _, w in metals))
    states = []
    for row, (kev, rho, absorption, free) in zip(rows, electrons(archive, number, index), strict=True):
        if ((row["X"], row["Z"]) != composition or
                (float(row["X"]), float(row["Y"]), float(row["Z"])) != (x, y, z) or
                (float(row["kBT_keV"]), float(row["rho_g_cm3"])) != (kev, rho)):
            raise ValueError(f"TOPS state mismatch for table {number}")
        if row["density_substituted"] == "1":
            states.append((kev, None))
        else:
            if float(row["kappa_P_cm2_g"]) != absorption or not free > 0:
                raise ValueError(f"Invalid TOPS row in table {number}")
            states.append((kev, (rho, free * inverse_mass / M_U)))

    energy = np.array([kev for kev, state in states if state])
    rho, per_gram = np.array([state for _, state in states if state]).T
    opacity = SIGMA_T * per_gram * correction(energy, rho * per_gram)
    encoded = iter(hex(round(log10(value) * 1.e8)) for value in opacity)
    lines = [f"    {{    // Table {number}"]
    for _, group in groupby(states, lambda item: item[0]):
        values = [next(encoded) if state else "missing" for _, state in group]
        lines.append("        " + ", ".join(values) + ",")
    return "\n".join(lines) + "\n    },\n"


def generate(source):
    with source.open("rb") as data:
        if hashlib.file_digest(data, "sha256").hexdigest() != ARCHIVE:
            raise ValueError("Expected the TOPS_GN93_Planck.zip archive described in docs/OPAL.md")
    order = compositions()
    with ZipFile(source) as archive:
        index = json.loads(archive.read("index.json"))
        with archive.open("Planck.csv") as data:
            if hashlib.file_digest(data, "sha256").hexdigest() != DIGEST:
                raise ValueError("Wrong TOPS Planck grid")
        with archive.open("Planck.csv") as data:
            rows = csv.DictReader(io.TextIOWrapper(data, encoding="ascii", newline=""))
            tables = {n: table(n, group, archive, index, order[n])
                      for n, group in groupby(rows, lambda r: r["OPAL_table"])}
    write_layers(tables, order, "s", "s", "scattering.py")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
