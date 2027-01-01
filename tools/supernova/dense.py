"""Screened, detailed-balance sn160 tracer replay. See docs/high_density_nucleosynthesis.md."""

from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from importlib.metadata import distribution
import math
import re

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.sparse import bmat, csr_matrix

from .. import physical_constants as pc

from .network import _crossing_density, _read, _replay_knot, _widen, network


_K = pc.BOLTZMANN  # erg/K
_MEV = pc.MEGA_ELECTRON_VOLT  # erg
_GAMMA = pc.ELEMENTARY_CHARGE_SQUARED / _K * (4*math.pi*pc.AVOGADRO/3)**(1/3)
_UPPER = 1.1e8
_HOT = 2.e8


def _nuclear_data(net):
    source = _read(net.root, "actual_network.H").read_text()
    binding, masses = re.split(r"\bmion \(\)", source, maxsplit=1)

    def vector(section):
        data = dict(re.findall(r"spec == (\w+)\) \{\s*return ([\d.e+-]+)_rt;", section.lower()))
        return np.array([float(data[name]) for name in net.names])

    spin = {}
    source = _read(net.root, "partition_functions.H").read_text().lower()
    for group, value in re.findall(r"if constexpr \(([^)]+)\)\s*\{\s*return ([\d.]+)_rt;", source):
        for name in re.findall(r"spec == (\w+)", group):
            spin[name] = float(value)
    return vector(binding), vector(masses), np.array([spin[name] for name in net.names])


def _partitions(net):
    # Stream just the relevant FRDM rows. Importing pynucastro itself would
    # materialize several libraries and plotting dependencies in every worker.
    path = distribution("pynucastro").locate_file("pynucastro/nucdata/PartitionFunction/frdm_low.txt")
    digest = sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(65536), b""):
            digest.update(chunk)
    if digest.hexdigest() != "cf8449bd9405b2378d90832f096a613f173a7261c46a72fc8c5a63c5c5c8c14a":
        raise ValueError("Require the pinned pynucastro 3.2.0 FRDM table")
    slots = {name: i for i, name in enumerate(net.names)}
    with path.open() as source:
        lines = (line.strip() for line in source if not line.startswith("#") and line.strip())
        grid = np.fromstring(next(lines), sep=" ") / 1.e9
        # Nuclei without tabulated excited states retain their ground-state spin.
        logs = np.zeros((grid.size, len(net.a)))
        for name, values in zip(lines, lines):
            if name in slots:
                logs[:, slots[name]] = np.log(np.fromstring(values, sep=" "))
    return CubicSpline(grid, logs, extrapolate=False)


def _weak_tables(net):
    # Microphysics uses a common (log rhoYe, log T) grid, with T fastest.
    slots = {name: i for i, name in enumerate(net.names)}
    slots["p"] = slots["h1"]
    incoming, outgoing = [], []
    table = np.empty((11, 13, 2, 168))
    with _read(net.root, "table_rates.H").open() as source:
        for line in source:
            match = re.match(r"\s*j_(\w+)_(\w+)_data\{", line)
            if not match:
                continue
            i = len(incoming)
            incoming.append(slots[match[1].lower()])
            outgoing.append(slots[match[2].lower()])
            for k in range(2):
                for j in range(11):
                    row = next(source).partition("//")[0].strip().rstrip(",")
                    table[j, :, k, i] = np.fromstring(row, sep=",")
    src, dst = np.array(incoming), np.array(outgoing)
    if (len(src) != 168 or np.any(net.a[src] != net.a[dst])
            or np.any(abs(net.z[src] - net.z[dst]) != 1)):
        raise ValueError("Invalid sn160 weak tables")
    # Evolve the neutrino energy in units of 10^18 erg/g.
    table[:, :, 1] += math.log10(pc.AVOGADRO * 1.e-18)
    return src, dst, table


_LOG_T = np.array([7., 8., 8.30103, 8.60206, 8.845098, 9., 9.176091,
                   9.30103, 9.477121, 9.69897, 10., 10.477121, 11.])


def _weak(table, rhoye, temp):
    if not 10. <= rhoye <= 1.e11 or not 1.e7 <= temp <= 1.e11:
        raise ValueError(f"Outside weak tables at rhoYe={rhoye}, T={temp}")
    x, y = math.log10(rhoye) - 1., math.log10(temp)
    i, j = min(int(x), 9), min(_LOG_T.searchsorted(y, side="right") - 1, 11)
    a, b = x - i, (y - _LOG_T[j]) / (_LOG_T[j+1] - _LOG_T[j])
    logs = ((1-a) * ((1-b)*table[i, j] + b*table[i, j+1])
            + a * ((1-b)*table[i+1, j] + b*table[i+1, j+1]))
    return np.power(10., logs, out=logs)


def _free_energy(gamma):
    """Chabrier & Potekhin (1998), Eq. 28, in units of kT."""
    a1, a2 = -.9052, .6322
    a3 = -.5 * math.sqrt(3.) - a1/math.sqrt(a2)
    root = np.sqrt(gamma)
    return (a1 * (root*np.sqrt(gamma+a2) - a2*np.arcsinh(root/math.sqrt(a2)))
            + 2*a3*(root - np.arctan(root)))


class _Dense:
    def __init__(self, net):
        self.net = net
        binding, mass, spin = _nuclear_data(net)
        self.binding = binding
        self.energy = (mass - net.a*mass[0]) * pc.SPEED_OF_LIGHT_SQUARED * pc.AVOGADRO
        self.log_k = np.log(spin * mass/net.a * (mass * _K/(2*math.pi*pc.REDUCED_PLANCK**2))**1.5)
        self.pf = _partitions(net)
        self.src, self.dst, self.table = _weak_tables(net)

        # Keep spectators on both sides. d + p <-> n + p + p has
        # the same net change as d <-> n + p, but a different rate.
        def key(side):
            return tuple(sorted(side.replace("3He4", "He4_He4_He4").split("_")))

        st = net.s.T.tocsr()
        lookup = {tuple(map(key, name.split("_to_"))): i for name, i in net.reactions.items()}
        q = st @ binding
        self.fwd = np.flatnonzero(q > 0)
        self.rev = np.array([lookup[right, left] for (left, right), i in lookup.items() if q[i] > 0])
        if (len(self.fwd) != len(self.rev) or len(np.unique(np.r_[self.fwd, self.rev])) != st.shape[0]
                or (st[self.fwd] + st[self.rev]).nnz):
            raise ValueError("Unpaired strong reactions")
        self.forward_change = st[self.fwd]
        self.change = self.forward_change.T
        charges = np.append(net.z, 0).astype(int)[net.factors]
        self.charges = charges
        self.total = charges.sum(axis=0)
        self.z53 = np.arange(self.total.max()+1)**(5/3)

    def unscreened(self, rho, temp):
        # K_i(T,rho) exp(B_i/kT) is the ideal NSE molar weight apart
        # from proton/neutron chemical potentials, which cancel by A,Z.
        rates = self.net.coefficients(rho, temp)
        weights = (self.log_k + (1.5*math.log(temp) - math.log(rho))
                   + self.binding * (_MEV/(_K*temp)) + self.pf(temp*1.e-9))
        rates[self.rev] = rates[self.fwd] * np.exp(-(self.forward_change @ weights))
        return rates

    def screening(self, rhoye, temp):
        gamma = self.z53 * (_GAMMA*rhoye**(1/3)/temp)
        if gamma[-1] > 160.:
            raise ValueError(f"Outside liquid screening range at rhoYe={rhoye}, T={temp}")
        f = _free_energy(gamma)
        return np.exp(f[self.charges].sum(axis=0) - f[self.total])


@lru_cache(maxsize=1)
def _dense():
    return _Dense(network())


@dataclass(frozen=True)
class Burn:
    x: dict
    ye: float
    delta_ye: float
    release_erg_g: float
    neutrinos_erg_g: float
    iron_group: float
    frozen_s: float

    @property
    def heating_erg_g(self):
        return self.release_erg_g - self.neutrinos_erg_g


def _advance(model, state, rho0, temp0, rho1, temp1, dt, rtol, max_step, screening, weak):
    net, src, dst = model.net, model.src, model.dst
    constant = rho0 == rho1 and temp0 == temp1
    delta_z = net.z[dst] - net.z[src]
    zeros = np.zeros((2, len(src))) if not weak else None

    @lru_cache(maxsize=1)
    def conditions(t):
        f = t / dt
        rho = (1-f)*rho0 + f*rho1
        temp = (1-f)*temp0 + f*temp1
        return rho, temp, model.unscreened(rho, temp)

    def coefficients(t, y):
        rho, temp, rates = conditions(0. if constant else t)
        rhoye = rho * (net.z @ y)
        if screening:
            rates = rates * model.screening(rhoye, temp)
        return rates, _weak(model.table, rhoye, temp) if weak else zeros

    def rhs(t, u):
        y = u[:-2]
        rates, (lam, nu) = coefficients(t, y)
        parents = y[src]
        flow = lam * parents
        du = np.empty_like(u)
        # Cancel each fast pair before summing the slower reactions near NSE.
        flux = net.flux(y, rates)
        du[:-2] = model.change @ (flux[model.fwd] - flux[model.rev])
        np.add.at(du, src, -flow)
        np.add.at(du, dst, flow)
        du[-2] = nu @ parents
        du[-1] = delta_z @ flow
        return du

    def jac(t, u):
        # Modified Newton matrix. Hold Ye fixed *only* for this linearization.
        rates, (lam, nu) = coefficients(t, u[:-2])
        transfers = csr_matrix((np.r_[-lam, lam], (np.r_[src, dst], np.tile(src, 2))),
                               shape=(len(net.a), len(net.a)))
        ledger = csr_matrix((np.r_[nu, delta_z*lam],
                             (np.repeat([0, 1], len(src)), np.tile(src, 2))),
                            shape=(2, len(net.a)))
        return bmat([[net.jacobian(u[:-2], rates) + transfers, None],
                     [ledger, csr_matrix((2, 2))]], format="csc")

    result = solve_ivp(rhs, (0., dt), state, method="BDF", jac=jac, t_eval=[dt], rtol=rtol,
                       atol=np.r_[1.e-14/net.a, 1.e-15, 1.e-15], max_step=max_step)
    if not result.success:
        raise RuntimeError(f"Dense sn160 integration failed: {result.message}")
    return result.y[:, -1]


def replay(history, initial, rtol=1.e-7, *, max_step=math.inf, freeze_cold=False):
    """Integrate accepted (s, g/cm³, K) samples. No feedback into hydro.

    freeze_cold explicitly permits an inert initial C/O or He fuel interval.
    Once burning starts every interval requires full rate coverage.
    """
    return _replay(history, initial, rtol, max_step, freeze_cold)


def _replay(history, initial, rtol=1.e-7, max_step=math.inf, freeze_cold=False,
            *, screening=True, weak=True):
    rtol = _widen(rtol)
    if not 1.e-10 <= rtol <= 1.e-4 or not max_step > 0:
        raise ValueError("Require 1e-10 <= rtol <= 1e-4 and positive max_step")
    model = _dense()
    net = model.net
    y0 = net.molar(initial)
    ye0 = net.z @ y0
    fuel = {name for name in initial if initial[name]}
    if not fuel <= {"he4", "c12", "o16", "ne22"} or _widen(initial.get("ne22", 0.)) > .025:
        raise ValueError("Dense replay requires initial He/C/O fuel with at most 2.5% Ne22")
    state = np.r_[y0, 0., 0.]
    frozen = hot = 0.
    cutoff = 1.e8 if "he4" in fuel else _HOT
    pristine = freeze_cold
    previous = None
    for sample in history:
        current = _replay_knot(sample)
        time, rho, temp = current
        if (not math.isfinite(time) or not 0. < rho <= _UPPER or not 0. < temp <= 6.e9
                or ((temp < 1.e7 or rho < 25.) and not (pristine and temp <= cutoff))):
            raise ValueError(f"Outside dense replay domain at t={time}, rho={rho}, T={temp}")
        if pristine and temp <= cutoff and "he4" in fuel and rho > 1.e7:
            raise ValueError("Cold helium freeze requires rho <= 1e7")
        if previous is None:
            start = time
            previous = current
            pristine = pristine and temp <= cutoff
            continue
        t0, rho0, temp0 = previous
        previous = current
        dt = time - t0
        if not 0. < dt or time - start > 100.:
            raise ValueError("Require increasing times spanning at most 100 s")
        # Bound the residence near NSE, including both crossings and reheating.
        low, high = sorted((temp0, temp))
        if high >= 5.e9:
            hot += dt if low >= 5.e9 else dt*((high-5.e9)/(high-low))
            if hot > 1.:
                raise ValueError("Dense replay supports at most 1 s at or above 5 GK")
        if pristine:
            if temp <= cutoff:
                frozen += dt
                continue
            span = temp - temp0
            fraction = (cutoff - temp0) / span
            frozen += fraction*dt
            # As in fixed-Ye replay, the cold fraction can round to one.
            remaining = (temp - cutoff) / span
            dt *= remaining
            if rho0 < 25. or ("he4" in fuel and rho > 1.e7):
                # Only a straddled limit needs an exact decision. Rounding
                # the crossing first can admit an out-of-domain interval.
                from fractions import Fraction

                weight = (Fraction(cutoff) - Fraction(temp0)) / (Fraction(temp) - Fraction(temp0))
                entry = Fraction(rho0) + weight*(Fraction(rho) - Fraction(rho0))
            else:
                entry = _crossing_density(rho0, rho, fraction, remaining)
            if entry < 25.:
                raise ValueError("Cold crossing below active density range")
            if "he4" in fuel and entry > 1.e7:
                raise ValueError("Cold helium freeze requires rho <= 1e7")
            rho0 = float(entry)
            if dt <= 0.:
                raise ValueError("Unrepresentable hot duration at cold crossing")
            temp0 = cutoff
        pristine = False
        state = _advance(model, state, rho0, temp0, rho, temp, dt, rtol, max_step,
                         screening, weak)
        x = net.a * state[:-2]
        if (not np.isfinite(state).all() or x.min() < -1.e-11 or abs(x.sum()-1.) > 1.e-9
                or state[-2] < -1.e-14):
            raise RuntimeError(f"Dense sn160 invalid state at t={time}")
        # As in fixed-Ye replay, remove only checked roundoff in mass fractions.
        np.maximum(x, 0., out=x)
        state[:-2] = x / (x.sum() * net.a)
        if abs(net.z @ state[:-2] - ye0 - state[-1]) > 1.e-9:
            raise RuntimeError(f"Dense sn160 weak charge budget failed at t={time}")
    if previous is None or previous[0] == start:
        raise ValueError("Require at least two thermodynamic samples")
    y = state[:-2]
    x = net.a*y
    ye = net.z @ y
    return Burn(dict(zip(net.names, x.tolist())), float(ye), float(ye-ye0),
                float(model.energy @ (y0-y)), float(state[-2]*1.e18),
                float(x[(net.z >= 22) & (net.z <= 30)].sum()), frozen)


def inventory(history, **options):
    """All tracer matter, including bound material. Fail before emitting totals."""
    from .ejecta import samples

    count = 0
    total = ye = delta = release = nu = nickel = iron = 0.
    for trace in history:
        if trace.id != count:
            raise ValueError("Missing, duplicate or reordered tracer")
        knots = samples(history.times, trace)
        try:
            result = replay(knots, trace.initial, **options)
        except (ValueError, RuntimeError) as error:
            raise type(error)(f"Tracer {trace.id}: {error}") from error
        count += 1
        mass = trace.mass
        total += mass
        ye += mass*result.ye
        delta += mass*result.delta_ye
        release += mass*result.release_erg_g
        nu += mass*result.neutrinos_erg_g
        nickel += mass*result.x["ni56"]
        iron += mass*result.iron_group
    if not count or count != len(history.seeds):
        raise ValueError("Incomplete tracer inventory")
    return dict(tracers=count, mass_g=total, end_s=float(history.times[-1]),
                mean_ye=ye/total, mean_delta_ye=delta/total, release_erg=release,
                neutrinos_erg=nu, heating_erg=release-nu, ni56_g=nickel, iron_group_g=iron)


if __name__ == "__main__":
    import argparse
    import json

    from .ejecta import History

    parser = argparse.ArgumentParser(description="Dense sn160 inventory of all O2TRAC01 matter")
    parser.add_argument("history")
    parser.add_argument("--freeze-cold", action="store_true", help="hold only pristine cold fuel")
    parser.add_argument("--rtol", type=float, default=1.e-7)
    parser.add_argument("--max-step", type=float, default=math.inf, help="maximum BDF step (s)")
    args = parser.parse_args()
    totals = inventory(History(args.history), freeze_cold=args.freeze_cold,
                       rtol=args.rtol, max_step=args.max_step)
    print(json.dumps(totals, allow_nan=False, indent=2))
