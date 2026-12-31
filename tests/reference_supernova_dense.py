"""Independent hot-bath NSE and weak-evolution control using pynucastro."""

import math
from pathlib import Path
import sys

import numpy as np
import pynucastro as pyna

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.supernova.dense import _dense, replay
from tools.supernova.network import network

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


def reference():
    # Extend the iron peak beyond the sn160 boundaries. Include light nuclei
    # in the NSE sum even if there are no tabular weak channels for them.
    nuclei = {pyna.Nucleus(name) for name in network().names}
    for z in range(20, 33):
        for a in range(2*z-1, 2*z+11):
            n = pyna.Nucleus.from_Z_A(z, a)
            if n.spin_states is not None and n.mass is not None:
                nuclei.add(n)
    tables = pyna.TabularWeakLibrary(ordering=["ffn", "langanke"])
    links = tables.linking_nuclei(sorted(nuclei), print_warning=False)
    included = {n for rate in links.get_rates() for n in rate.reactants+rate.products}
    return pyna.NSENetwork(libraries=[links], inert_nuclei=sorted(nuclei - included))


def evolve(net, rho, temp, seconds, steps):
    """Explicit midpoint on the NSE manifold, holding rho and T fixed."""
    ye, loss = .5, 0.
    dt = seconds/steps
    guess = (-3.5, -15.)

    def fields(charge):
        nonlocal guess
        comp, guess = net.get_comp_nse(rho, temp, charge, init_guess=guess,
                                       use_coulomb_corr=True, return_sol=True)
        if abs(comp.ye - charge) > 1.e-9:
            raise RuntimeError("Reference NSE charge mismatch")
        state = pyna.ThermoState(rho=rho, T=temp, comp=comp)
        rates = net.evaluate_ydots(state)
        derivative = math.fsum(n.Z*dy for n, dy in rates.items())
        nu = net.evaluate_neutrino_energy_loss(state)
        return comp, derivative, nu

    for _ in range(steps):
        _, derivative, _ = fields(ye)
        _, derivative, nu = fields(ye + .5*dt*derivative)
        ye += dt*derivative
        loss += dt*nu
    final, _, _ = fields(ye)
    fuel = sum(.5*pyna.Nucleus(k).mass/a for k, a in (("c12", 12), ("o16", 16)))
    release = (fuel - math.fsum(n.mass*x/n.A for n, x in final.X.items()))
    release *= pc.AVOGADRO * pc.MEGA_ELECTRON_VOLT
    return final, np.array([ye, release-loss, loss, final.X[pyna.Nucleus("ni56")],
                            math.fsum(x for n, x in final.X.items() if 22 <= n.Z <= 30)])


def compare():
    ref = reference()
    print(pyna.__version__, len(ref.unique_nuclei), len(ref.get_rates()), flush=True)
    rho, temp, dt = 1.1e8, 5.5e9, .05
    _, coarse = evolve(ref, rho, temp, dt, 2)
    final, fine = evolve(ref, rho, temp, dt, 4)
    print("reference", *(f"{v:.12g}" for v in fine), flush=True)
    print("reference refinement", fine-coarse, flush=True)

    # At the independent NSE composition, every forward flux must cancel
    # its inverse. Keep the sn160 subset at its original absolute abundance.
    model = _dense()
    net = model.net
    y = np.array([final.X[pyna.Nucleus(name)] for name in net.names])/net.a
    rates = model.unscreened(rho, temp)*model.screening(rho*final.ye, temp)
    flux = net.flux(y, rates)
    left, right = flux[model.fwd], flux[model.rev]
    imbalance = np.max(abs(left-right)/(left+right))
    print("flux imbalance", imbalance)
    result = replay([(0., rho, temp), (dt, rho, temp)], {"c12": .5, "o16": .5})
    kinetic = np.array([result.ye, result.heating_erg_g, result.neutrinos_erg_g,
                        result.x["ni56"], result.iron_group])
    print("kinetic minus reference", kinetic-fine)
    if not imbalance < 1.e-3:
        raise ArithmeticError("Strong rates disagree with screened NSE")
    limits = np.array([5.e-6, .02*fine[1], .1*fine[2], .02, .01])
    if not np.all(abs(coarse-fine) < limits*.1):
        raise ArithmeticError("Reference requires more weak steps")
    if not np.all(abs(kinetic-fine) < limits):
        raise ArithmeticError("Kinetic result differs from the hot NSE control")


if __name__ == "__main__":
    compare()
