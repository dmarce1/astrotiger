"""Write spherical, homologous ejecta for ARTIS v2026.11.9. See ARTIS.md."""

from math import fsum, isclose, isfinite, log10, pi
from pathlib import Path
from warnings import warn

from .network import network
from .transport import C, DAY, shell_densities


def export(directory, edges, masses, isotopes, day=0.001):
    """Create a new model folder. Speeds in cm/s, shell and isotope masses in g.

    Supply undecayed or already evolved abundances *at* the specified age in
    days. ARTIS starts its own decay clock there. No remnant or heating term
    is added by the exporter.
    """
    day = float(day)
    seconds = day * DAY
    if not isfinite(seconds) or seconds <= 0:
        raise ValueError("ARTIS snapshot age must be positive and finite")
    density = shell_densities(edges, masses, isotopes)
    charge = {name: z for (z, _), name in network().by_za.items()}
    standard = ("ni56", "co56", "fe52", "cr48")
    included = set(standard)
    neutron_mass = 0.
    inner = 0.
    for i, (mass, shell) in enumerate(zip(masses, isotopes)):
        # ARTIS reads km/s and then multiplies by 10^5 before locating cells.
        outer = (float(edges[i+1]) / 1.e5) * 1.e5
        # A speed just below c can round up to c on this conversion.
        if not inner < outer < C:
            raise ValueError("Unresolvable ARTIS velocity boundaries")
        # ARTIS v2026.11.9 grid.cc get_inputcellvolume subtracts the
        # rounded velocity cubes. Even increasing edges can corrupt mass.
        if mass:
            volume = (4*pi/3) * (outer*outer*outer - inner*inner*inner)
            if not isclose(density[i] * volume, mass, rel_tol=1.e-9):
                raise ValueError(f"Unresolvable ARTIS shell mass at index {i}")
        inner = outer
        for name, value in shell.items():
            if name not in charge:
                raise ValueError(f"Unknown sn160 isotope {name}")
            if value and charge[name]:
                included.add(name)
        # There is no Z=0 element in abundances.txt. Permit only roundoff.
        neutrons = float(shell.get("n", 0.))
        if neutrons > 1.e-12 * float(mass):
            raise ValueError(f"ARTIS cannot represent free neutrons in shell {i}")
        neutron_mass += neutrons
        if mass:
            if not 0 < density[i] < float("inf"):
                raise ValueError("Invalid ARTIS shell density")
            density[i] = log10(density[i]) - 3 * log10(seconds)
            # ARTIS grid.cc stores the decoded density as binary32 after
            # dilution. Even at the earliest start, half the smallest
            # subnormal rounds to zero. Only the low tail needs decoding.
            if (not -90 < density[i] < 308
                    or (density[i] < -45 and 10.**density[i] <= 2.**-150)):
                raise ValueError("ARTIS would empty or overflow a nonempty shell")
        else:
            density[i] = -99.
    if neutron_mass:
        warn(f"ARTIS excludes {neutron_mass:.6g} g of trace free neutrons and rescales "
             "the other fractions to keep each shell mass", stacklevel=2)

    # Keep the standard layout first, then use named custom nuclide columns.
    # Atomic numbers, including sparse gaps, index the separate elemental file.
    names = (*standard, *sorted(included.difference(standard)))
    zmax = max(charge[key] for key in names)
    path = Path(directory)
    path.mkdir(parents=True)
    with (path / "model.txt").open("x", encoding="ascii") as model, \
            (path / "abundances.txt").open("x", encoding="ascii") as abundances:
        print(len(masses), day, sep="\n", file=model)
        print("#inputcellid vel_r_max_kmps logrho X_Fegroup",
              *("X_" + key.capitalize() for key in names), file=model)
        for i, shell in enumerate(isotopes):
            norm = fsum(shell.get(key, 0.) for key in names) or 1.
            fractions = [float(shell.get(key, 0.)) / norm for key in names]
            elements = [0.] * (zmax + 1)
            for key, x in zip(names, fractions):
                elements[charge[key]] += x
            print(i, float(edges[i + 1]) / 1.e5, density[i], fsum(elements[22:29]),
                  *fractions, file=model)
            print(i, *elements[1:], file=abundances)
