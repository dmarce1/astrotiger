"""Fixed-Ye tracer replay using the strong reactions of Microphysics sn160.

See NETWORK.md for the rate source, assumptions, units and verification.
"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
import math
import os
from pathlib import Path
import re

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix


# Inputs of the Microphysics revision pinned in src/nuclear/CMakeLists.txt.
# Parse only its generated constants. Never execute third-party source.
_DIGESTS = {
    "pynucastro.net": "3233cb4c10291ae69d42bed8510603c7f0210d8ef76620fd65b56b7a01e46c5d",
    "reaclib_rates.H": "3cc00370ad3b7e913b784d97a840ac2bae8c9414d1813f3f0b555f7d5094e19a",
    "actual_network.H": "7ed17b1be83b71a76257059e512bed8619d4557e110c8f21619f1afa62a9aa86",
    "partition_functions.H": "fcf8fc194254b900bbe1bb88d910bceadd2c94b5302760376efee7b52e48d019",
    "table_rates.H": "3aedbd56c3f093e2f59236927c13240d2ffe451830aaca04c3c41c932282fdf8",
}
_FACTORS = ("", "T9i", "T913i", "T913", "T9", "T953", "lnT9")


# A Python scalar paired with a narrow NumPy float can round the whole
# operation to the input precision, even when checking a mass budget.
_NARROW = (np.float16, np.float32)
_KNOT_REALS = (np.integer, *_NARROW)


def _widen(value):
    return float(value) if isinstance(value, _NARROW) else value


def _read(root, name):
    path = root / "networks" / "sn160" / name
    digest = sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(65536), b""):
            digest.update(chunk)
    if digest.hexdigest() != _DIGESTS[name]:
        raise ValueError(f"{path} does not match the pinned Microphysics revision")
    return path


def _reactions(path):
    """Read the seven-parameter exponentials for each strong reaction."""
    with path.open(encoding="utf-8") as source:
        for line in source:
            match = re.match(r"\s*void rate_(\w+)_reaclib\(", line)
            if not match or "_beta_" in match[1] or "_electron_capture" in match[1]:
                continue
            sets = []
            for term in source:
                if term.startswith("    }"):
                    break
                if not term.startswith("        ln_set_rate =  "):
                    continue
                expr = term.split("=", 1)[1].strip()
                while not expr.endswith(";"):
                    expr += " " + next(source).strip()
                values = [0.] * 7
                for part in expr[:-1].split(" + "):
                    value, _, factor = part.partition(" * tfactors.")
                    values[_FACTORS.index(factor)] = float(value)
                sets.append(values)
            if not sets:
                raise ValueError(f"Missing REACLIB coefficients for {match[1]}")
            yield match[1], sets


class _StrongNetwork:
    def __init__(self, root):
        self.root = root
        rows = [line.split() for line in _read(root, "pynucastro.net").read_text().splitlines()]
        self.names = tuple(row[1].lower() for row in rows)
        self.a = np.array([float(row[2]) for row in rows])
        self.z = np.array([float(row[3]) for row in rows])
        self.by_za = {(int(z), int(a)): name for z, a, name in zip(self.z, self.a, self.names)}
        slots = {name: i for i, name in enumerate(self.names)}
        slots.update(p=slots["h1"], d=slots["h2"])

        def species(side):
            return [slots[s] for s in side.lower().replace("3he4", "he4_he4_he4").split("_")]

        # Columns of S are changes in particle number per reaction. Store
        # reactant indices separately so no dense reaction matrix is needed.
        self.reactions = {}
        starts, fits, inputs, divides = [], [], [], []
        row, col, change = [], [], []
        for j, (name, sets) in enumerate(_reactions(_read(root, "reaclib_rates.H"))):
            self.reactions[name] = j
            starts.append(len(fits))
            fits.extend(sets)
            left, right = map(species, name.split("_to_"))
            inputs.append(left)
            divides.append(math.prod(math.factorial(n) for n in Counter(left).values()))
            row.extend(left + right)
            col.extend([j] * (len(left) + len(right)))
            change.extend([-1.] * len(left) + [1.] * len(right))

        n = len(self.names)
        self.s = csr_matrix((change, (row, col)), shape=(n, len(inputs)))
        if (self.s.shape != (160, 1442) or len(self.reactions) != len(inputs)
                or np.any(self.s.T @ self.a) or np.any(self.s.T @ self.z)):
            raise ValueError("Incomplete or nonconservative nuclear reaction set")
        self.fits = np.asarray(fits)
        self.starts = np.asarray(starts)
        self.symmetry = 1. / np.asarray(divides)
        self.power = np.array([len(r) - 1 for r in inputs], dtype=np.intp)
        # Sentinel slot n is 1, the identity in the abundance product.
        self.factors = np.array([r + [n] * (4 - len(r)) for r in inputs]).T.copy()
        # Product rule with one term per reactant, even for identical nuclei.
        # Unlike flux/Y this also handles initially absent species.
        self.parent = np.repeat(np.arange(len(inputs)), self.power + 1)
        self.column = np.asarray([i for r in inputs for i in r])
        self.others = np.array([r[:k] + r[k + 1:] + [n] * (4 - len(r))
                                for r in inputs for k in range(len(r))]).T.copy()

    def molar(self, initial):
        extra = set(initial).difference(self.names)
        if extra:
            raise ValueError(f"Unknown sn160 isotope(s) {extra}")
        x = np.array([initial.get(name, 0.) for name in self.names], dtype=float)
        if not np.isfinite(x).all() or x.min() < 0 or abs(x.sum() - 1.) > 1.e-12:
            raise ValueError("Require finite, nonnegative, normalized mass fractions")
        return x / self.a

    def coefficients(self, rho, temperature):
        t = _widen(temperature) * 1.e-9
        c = t ** (1 / 3)
        exponent = self.fits @ (1., 1 / t, 1 / c, c, t, t * c * c, math.log(t))
        np.exp(exponent, out=exponent)
        reduced = np.add.reduceat(exponent, self.starts)
        # Direct callers can supply fixed-width densities whose square wraps.
        rho = float(rho)
        rho2 = rho * rho
        return reduced * self.symmetry * np.take((1., rho, rho2, rho2 * rho), self.power)

    def flux(self, y, rates):
        return rates * np.prod(np.append(y, 1.)[self.factors], axis=0)

    def jacobian(self, y, rates):
        deriv = rates[self.parent] * np.prod(np.append(y, 1.)[self.others], axis=0)
        partials = csr_matrix((deriv, (self.parent, self.column)), shape=self.s.T.shape)
        return (self.s @ partials).tocsc()


@lru_cache(maxsize=1)
def network():
    """Load one network per process. Input names are keyed by (Z,A) in by_za."""
    root = os.environ.get("OCTOII_MICROPHYSICS")
    if not root:
        raise ValueError("Set OCTOII_MICROPHYSICS to the pinned Microphysics source directory")
    return _StrongNetwork(Path(root))


def replace_carbon(initial, ne22):
    """Replace an explicit mass fraction of 12C by 22Ne before replay."""
    network().molar(initial)
    carbon = _widen(initial.get("c12", 0.))
    ne22 = _widen(ne22)
    if not 0. <= ne22 <= carbon:
        raise ValueError("Requested additional 22Ne exceeds the 12C budget")
    return dict(initial, c12=carbon - ne22, ne22=_widen(initial.get("ne22", 0.)) + ne22)


def _advance(net, y, start, end, rtol, dt):
    t0, rho0, temp0 = start
    time, rho, temp = end
    if not 0. < dt < math.inf:
        raise ValueError("Require strictly increasing times with finite increments")

    # Restart at each knot. A local clock resolves very short induction
    # times even far into the hydrodynamic simulation.
    constant = net.coefficients(rho, temp) if rho == rho0 and temp == temp0 else None

    @lru_cache(maxsize=1)
    def rates(t):
        if constant is not None:
            return constant
        f = t / dt
        return net.coefficients((1 - f) * rho0 + f * rho, (1 - f) * temp0 + f * temp)

    result = solve_ivp(lambda t, u: net.s @ net.flux(u, rates(t)), (0., dt), y,
                       method="BDF", jac=lambda t, u: net.jacobian(u, rates(t)),
                       rtol=rtol, atol=1.e-14 / net.a, t_eval=[dt])
    if not result.success:
        raise RuntimeError(f"sn160 integration failed in [{t0}, {time}] {result.message}")
    x = net.a * result.y[:, -1]
    if not np.isfinite(x).all() or x.min() < -1.e-11 or abs(x.sum() - 1.) > 1.e-9:
        raise RuntimeError(f"sn160 at t={time} has min(X)={x.min()}, sum(X)={x.sum()}")
    # Remove trace negative solver noise after checking the raw state.
    np.maximum(x, 0., out=x)
    x /= x.sum()
    return x


def _replay_knot(sample):
    # Subtract in a signed type, keeping integer clock ticks exact above 2**53.
    time, rho, temp = sample
    if isinstance(time, np.integer):
        time = int(time)
    elif isinstance(time, _NARROW):
        time = float(time)
    if isinstance(rho, _KNOT_REALS):
        rho = float(rho)
    if isinstance(temp, _KNOT_REALS):
        temp = float(temp)
    return time, rho, temp


def _crossing_density(rho0, rho1, before, after):
    # Use the nearer knot and its independently computed time fraction.
    # Near the end, before may round to one and rho0 + (rho1 - rho0) to zero.
    if before <= after:
        return rho0 + before*(rho1 - rho0)
    return rho1 + after*(rho0 - rho1)


def postprocess(history, initial, rtol=1.e-7, *, freeze_cold=False):
    """Return final X by isotope from (seconds, g/cm³, K) knots and initial X."""
    rtol = _widen(rtol)
    if not 1.e-11 <= rtol <= 1.e-4:
        raise ValueError("Require 1e-11 <= rtol <= 1e-4")
    net = network()
    y = net.molar(initial)
    ye = net.z @ y
    previous = None
    segments = 0
    cutoff = 1.e7
    for sample in history:
        current = _replay_knot(sample)
        time, rho, temp = current
        if (not math.isfinite(time) or not 0. < rho <= 1.e8 or not 0. < temp <= 6.e9
                or (temp < cutoff and not freeze_cold)):
            raise ValueError(f"Outside fixed-Ye replay domain at t={time}, rho={rho}, T={temp}")
        if previous is not None:
            segments += 1
            t0, d0, k0 = previous
            dt = time - t0
            if not 0. < dt < math.inf:
                raise ValueError("Require strictly increasing times with finite increments")
            if min(k0, temp) >= cutoff or max(k0, temp) > cutoff:
                left, right = previous, current
                if min(k0, temp) < cutoff:
                    # Keep the hot duration local. An absolute crossing time
                    # can round to an endpoint and erase the whole interval.
                    span = temp - k0
                    before = (cutoff - k0) / span
                    after = (temp - cutoff) / span
                    density = _crossing_density(d0, rho, before, after)
                    if k0 < cutoff:
                        left = t0, density, cutoff
                        dt *= after
                    else:
                        right = time, density, cutoff
                        dt *= before
                y = _advance(net, y, left, right, rtol, dt) / net.a
                if abs(net.z @ y - ye) > 1.e-9:
                    raise RuntimeError(f"Charge conservation failed at t={time}")
        previous = current
    if not segments:
        raise ValueError("Require at least two thermodynamic samples")
    return dict(zip(net.names, (y * net.a).tolist()))
