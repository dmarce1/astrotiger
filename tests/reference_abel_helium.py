"""Independent Radau reference for AbelThermal.RecombiningHeliumAtVariableTemperature."""
import math
from pathlib import Path
import sys

from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


def reference(rtol):
    # Abel et al. (1997) Table 1 and Anninos et al. (1997) Appendix B.
    ionize_helium = (-44.09864886, 23.91596563, -10.7532302, 3.05803875,
                    -.56851189, .0679539123, -.00500905610, .000206723616, -.00000364916141)
    ionize_helium_plus = (-68.71040990, 43.93347633, -18.4806699, 4.70162649,
                         -.76924663, .08113042, -.00532402063, .000197570531, -.00000316558106)
    cmb = 2.73
    energy_scale = 3 * pc.BOLTZMANN * 1.e5

    def rhs(_, state):
        he, he_plus, alpha, scaled_energy = state
        electrons = he_plus + 2 * alpha
        temperature = 2 * energy_scale * scaled_energy / (3 * pc.BOLTZMANN * (1 + electrons))
        ev = temperature * pc.BOLTZMANN_EV
        root = math.sqrt(temperature)
        log_ev = math.log(ev)

        def ionize(coeffs):
            return math.exp(math.fsum(a * log_ev**i for i, a in enumerate(coeffs)))

        i1, i2 = ionize(ionize_helium), ionize(ionize_helium_plus)
        r1 = (3.925e-13 * ev**-.6353 +
              1.544e-9 / ev**1.5 * (math.exp(-40.496 / ev) + .3 * math.exp(-48.596 / ev)))
        r2 = 3.36e-10 / root * (temperature / 1000)**-.2 / (1 + (temperature / 1.e6)**.7)
        dhe = electrons * (r1 * he_plus - i1 * he)
        dalpha = electrons * (i2 * he_plus - r2 * alpha)

        suppressed = electrons / (1 + math.sqrt(temperature / 1.e5))
        excited = electrons * temperature**-.1687
        excitation = suppressed * (
            9.1e-27 * excited * math.exp(-13179 / temperature) * he +
            5.54e-17 * temperature**-.397 * math.exp(-473638 / temperature) * he_plus)
        ionization = (electrons * (pc.HELIUM_IONIZATION * i1 * he + pc.HELIUM_PLUS_IONIZATION * i2 * he_plus) +
                      5.01e-27 * suppressed * excited * math.exp(-55338 / temperature) * he_plus)
        recombination = electrons * (
            4 * (8.7e-27 / 3.36e-10) * temperature * r2 * alpha +
            (1.55e-26 * temperature**.3647 +
             1.24e-13 / temperature**1.5 * (1 + .3 * math.exp(-94000 / temperature)) *
             math.exp(-470000 / temperature)) * he_plus)
        bremsstrahlung = (1.43e-27 * root * (1.1 + .34 * math.exp(-(5.5 - math.log10(temperature))**2 / 3)) *
                         electrons * (he_plus + alpha))
        compton = pc.COMPTON_ENERGY_EXCHANGE * cmb**4 * (temperature - cmb) * electrons
        return (dhe, -dhe - dalpha, dalpha,
                -(excitation + ionization + recombination + bremsstrahlung + compton) / energy_scale)

    result = solve_ivp(rhs, (0., 3.e10), (.25, .5, .25, 1.), method="Radau",
                       rtol=rtol, atol=rtol / 100)
    if not result.success:
        raise RuntimeError(result.message)
    he, he_plus, alpha, scaled_energy = result.y[:, -1]
    return he, he_plus, alpha, scaled_energy * energy_scale


if __name__ == "__main__":
    for tolerance in (1.e-11, 1.e-12):
        print(tolerance, " ".join(f"{x:.16g}" for x in reference(tolerance)))
