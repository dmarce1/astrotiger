"""Project the exact initial shear wave and evaluate the weak mass equation.

Each other cell differs from the origin by a phase only. This calculation
has no EOS, Riemann solver, time integrator or nuclear network. Compare with
the strong-form diagnostics from mms_dg --physics=hydro+passive --initial-rate.
"""

import cmath
import csv
import itertools
import math
import sys


def coefficients(p, theta):
    """Gauss projection of exp(i theta xi) in the Legendre basis."""
    if p == 2:
        rule = [(1 / math.sqrt(3), 1.)]
    elif p == 3:
        rule = [(0., 4/9), (math.sqrt(3/5), 5/9)]
    else:
        rule = [(math.sqrt((3 + s * 2 * math.sqrt(6/5)) / 7),
                 (18 - s * math.sqrt(30)) / 36) for s in (-1, 1)]
    # One representative of each symmetric pair. The central node has
    # half its usual weight since the cell average divides by two.
    result = [0j] * p
    for x, w in rule:
        values = (1., x, (3*x*x - 1)/2, x*(5*x*x - 3)/2)
        for j in range(p):
            wave = 1j * math.sin(theta*x) if j % 2 else math.cos(theta*x)
            result[j] += (2*j + 1) * w * values[j] * wave
    return result


def residuals(p, n):
    # m = 0.05 + Re(amplitude * exp(2 pi i (x + y + z))).
    # The constant drops out of both discrete divergences.
    amplitude = (0.015 - 0.025j, 0.015 + 0.025j, -0.03)
    theta = math.pi / n
    edge = cmath.exp(1j * theta)
    u = coefficients(p, theta)
    centered2 = exact2 = 0.
    for a in itertools.product(range(p), repeat=3):
        degree = sum(a)
        if degree >= p:
            continue
        centered = exact = 0j
        for d, j in enumerate(a):
            transverse = math.prod(u[a[k]] for k in range(3) if k != d)
            factor = n * (2*j + 1) * amplitude[d] * transverse
            # Weak volume integral against P_j', in reference coordinates.
            volume = 2 * sum(u[j-1::-2]) if j else 0j
            # At the right face the interior trace is R. The neighbor's
            # left trace is exp(2 i theta) conj(R) for this single wave.
            right = sum(u[:p - degree + j])
            average = (right + edge**2 * right.conjugate()) / 2
            parity = (-1)**j
            centered += factor * (volume - average + parity * average.conjugate())
            exact += factor * (volume - edge + parity * edge.conjugate())
        # Mean square of the real wave over all phases times modal mass.
        weight = 0.5 / math.prod(2*k + 1 for k in a)
        centered2 += weight * abs(centered)**2
        exact2 += weight * abs(exact)**2
    return math.sqrt(centered2), math.sqrt(exact2)


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["order", "width", "centered_l2", "centered_order", "exact_face_l2"])
    for p in (2, 3, 4):
        previous = None
        for n in (4, 8, 16, 32, 64, 128, 256):
            centered, exact = residuals(p, n)
            order = "" if previous is None else f"{math.log2(previous / centered):.8f}"
            out.writerow([p, n, f"{centered:.12e}", order, f"{exact:.12e}"])
            previous = centered
