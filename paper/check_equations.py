"""Check the audit index and independent examples of the manuscript algebra.

Run with Python 3 and assertions enabled. These checks use no solver binaries.
The implementation comparisons and their limits are in equation_audit.md.
"""

import csv
import math
import re
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent


def inventory(name="octoII"):
    source = (HERE / (name + ".tex")).read_text()
    pattern = r"\\input\{([^}]+)\}|\\begin\{(equation|align)\}(.*?)\\end\{\2\}"
    for match in re.finditer(pattern, source, re.S):
        if match[1]:
            yield from inventory(match[1])
        else:
            line = 1 + source.count("\n", 0, match.start())
            expressions = match[3].split(r"\\") if match[2] == "align" else [match[3]]
            for expr in expressions:
                assert expr.strip() and r"\notag" not in expr and r"\nonumber" not in expr
                yield f"{name}.tex#L{line}"


def index():
    audit = (HERE / "equation_audit.md").read_text()
    rows = re.findall(r"^\| \[(\d+)\]\((.+?)\) \| (.+)$", audit, re.M)
    assert len(rows) == 225
    assert [(int(n), link) for n, link, _ in rows] == list(enumerate(inventory(), 1))
    assert all(re.search(r"/blob/[a-f0-9]{40}/.+#L\d+-L\d+", text) for _, _, text in rows)


def flux_moments():
    # SSPRK(10,4) at one fine subface node. Repeated times have distinct inputs.
    c = [F(k, 6) for k in (0, 1, 2, 3, 4, 2, 3, 4, 5, 6)]
    b = F(1, len(c))
    legendre = [2*x - 1 for x in c]
    assert [sum(b*z**k for z in legendre) for k in range(3)] == [1, 0, F(1, 3)]
    parent = [x**3 + F(i, 13) for i, x in enumerate(c)]
    for r in (2, 3):
        mean = moment = 0
        for s in range(r):
            for i, x in enumerate(c):
                u = (s + x)/r
                predictor = u**3 + F(i, 13*r)
                flux = predictor + 2 + 5*(2*u - 1)
                mean += b*flux/r
                moment += 3*b*(2*u - 1)*(flux - predictor)/r
        assert moment == 5
        delta = mean - b*sum(parent)
        stages = [v + delta + z*moment for v, z in zip(parent, legendre)]
        assert b*sum(stages) == mean
        assert 3*b*sum(z*(g-v) for z, g, v in zip(legendre, stages, parent)) == moment
        floor_stages = [mean]*len(c)
        assert b*sum(floor_stages) == mean
        assert floor_stages != [v + delta for v in parent]


def reconstruction():
    # For averages (0,0,1), integrate the optimum over the three cells.
    avg = [F(j, 2) + F(j*j, 2) for j in (-1, 0, 1)]
    assert avg == [0, 0, 1]
    d = (F(3, 4), F(1, 8), F(1, 8))
    right = (F(1, 3) - d[2] / 2) / d[0], 0, F(1, 2)
    assert sum(w * u for w, u in zip(d, right)) == F(1, 3)
    beta = (F(4, 3), 0, 1)
    alpha = [w * (1 + (F(5, 3)/(b + F(1, 64)))**2) for w, b in zip(d, beta)]
    assert 0 < sum(w * u for w, u in zip(alpha, right)) / sum(alpha) < F(1, 1000)

    # Legendre P0, P1, P2 in child coordinates. Verify Σ Pᵀ M P / r = M.
    mass = (1, F(1, 3), F(1, 5))
    for r in (2, 3, 5):
        s = F(1, r)
        matrices = []
        for i in range(r):
            t = (2*i + 1 - r) * s
            matrices.append(((1, t, (3*t*t + s*s - 1)/2), (0, s, 3*t*s), (0, 0, s*s)))
        for i in range(3):
            for j in range(3):
                entry = sum(s * m[k][i] * mass[k] * m[k][j]
                            for m in matrices for k in range(3))
                assert entry == (mass[i] if i == j else 0)
        for weights in ((F(1, 2), F(1, 2)), (F(1, 6), F(1, 6), F(2, 3))):
            assert sum(weights) == 1
            assert sum(s*b for _ in range(r) for b in weights) - sum(weights) == 0


def fluid_and_drag():
    # The two star pressures and mass fluxes agree across the HLLD jumps.
    left, right = ((F(2), -3, 1, 4), (F(3), 4, -1, 2))
    al, ar = (rho*(speed-u) for rho, speed, u, pt in (left, right))
    middle = (ar*right[2] - al*left[2] + left[3] - right[3]) / (ar-al)
    assert left[3] + al*(middle-left[2]) == right[3] + ar*(middle-right[2])
    for rho, speed, u, pt in (left, right):
        star = rho*(speed-u)/(speed-middle)
        assert star > 0 and speed*(star-rho) == star*middle-rho*u

    # Eliminate a single coarse velocity against unequal masses and drag factors.
    mc, vc = 3, -1
    fine = [(2, F(1, 2), 4), (1, F(4, 5), -2), (5, F(1, 3), 1)]
    dc = sum(m*b*(v-vc) for m, b, v in fine)/(mc + sum(m*b for m, b, _ in fine))
    assert mc*dc + sum(m*b*(vc+dc-v) for m, b, v in fine) == 0
    # The derivative of the heated slip gives the instantaneous Epstein rate.
    e0, w0 = 1, 0.5
    einf = e0 + w0*w0/4
    z = math.sqrt(e0/einf)
    for t in (0, 0.1, 1, 4):
        c, s = math.cosh(t), math.sinh(t)
        w = w0/(c+z*s)
        assert math.isclose((s+z*c)/(c+z*s), math.sqrt(1 - w*w/(4*einf)))


def radiation():
    for f in (0, 0.2, 0.8, 1):
        h = (2 + math.sqrt(4 - 3*f*f))/3
        assert math.isclose(3*(h-1) + f*f/h, 1)
    for ratio in (1, 4):
        for d in (F(1, 9), F(1), F(10)):
            u, e, b = F(7), F(3), F(2)
            eta = d/(1+d)
            end = u + ratio*eta*(e-b)
            assert e/(1+d) + eta*b == e - (end-u)/ratio
    # Use exact rational values for exp(s-/T) and exp(s+/T).
    for lam in (1, 2, 7):
        lo, hi = F(2), F(5)
        a = 1/(hi/lo-1)
        minus, plus = 1/(lam*lo-1), 1/(lam*hi-1)
        assert a*minus == (1+a+minus)*plus
    for bn, expected in [(-1, 0), (0, F(1, 4)), (1, 1)]:
        assert F((1+bn)**3*(3-bn), 4*(3+bn*bn)) == expected
    for tau in (F(4, 3), F(3), F(100)):
        k = 2/(3*tau)
        transmission = 2*k/(k+F(1, 2))
        assert 0 <= transmission <= 1 and transmission/4 == 2/(3*tau+4)


def gravity_and_diagnostics():
    # Cubic signed moments, in the order (10,30,12,32).
    a, b, c, d = F(-1, 75), F(-1, 2400), F(-113, 16000), F(-31, 576000)
    assert b/a == F(1, 32) and 4*(d-c/32)/a == F(-769, 15360)
    for f in (0, 0.25, 0.5, 1):
        for t in (0, math.pi/4, math.pi):
            response = abs(1-f + f*complex(math.cos(t), math.sin(t)))**2
            assert math.isclose(response, 1-2*f*(1-f)*(1-math.cos(t)), abs_tol=1e-15)
    assert F(1, 2) - F(-1, 4) + F(1, 8) == F(7, 8)
    with (HERE / "data/mixed_contact.csv").open() as stream:
        prior = {}
        for row in csv.DictReader(stream):
            key, error = row["integrator"], float(row["density_l1"])
            if key in prior:
                assert math.isclose(math.log2(prior[key]/error), float(row["rate"]))
            prior[key] = error
        assert set(prior) == {"rk", "ader"}
    # A constant shift changes the mean error, not the unnormalized variance.
    samples = [(F(1, 6), 1), (F(2, 3), 2), (F(1, 6), 6)]
    mean = sum(w*x for w, x in samples)
    variance = sum(w*(x-mean)**2 for w, x in samples)
    for ref in (1, 2, 7):
        assert sum(w*(x-ref)**2 for w, x in samples) == variance + (mean-ref)**2


def cold_segment():
    # Independent integral of P/rho**2 on two adjacent polynomial intervals.
    rho0, r0, e0 = F(1), F(1, 8), F(1, 8)
    for a, rho in ((1, F(2)), (2, F(5, 2))):
        k = r0 / rho0**a
        r = k * rho**a
        e = e0 + k * (rho**a - rho0**a) / a
        assert e == e0 + (r - r0) / a
        assert (a + 1) * k * rho**a == (1 + a) * r
        dh = (1 + e + r) - (1 + e0 + r0)
        assert 1 + dh * a / ((1 + a) * r0) == (rho / rho0)**a
        rho0, r0, e0 = rho, r, e


def adaptive_checks():
    # Restriction precedes the absolute value. A constant rescaling cancels.
    for r in (2, 3):
        fine = list(range(1, r*r + 1))
        mean = F(sum(fine), len(fine))
        coarse = mean * F(7, 8)
        assert abs(mean-coarse)/max(mean, coarse) == F(1, 8)

    # One dust cell, two sizes and two unequal, oppositely illuminated regions.
    dt, c, ratio = F(1, 4), 3, F(2)
    grains = [(2, F(1, 2), 3), (1, F(3, 4), -2)]  # rho, kappa, p
    beams = [(F(1, 3), 4), (F(2, 3), -1)]
    chi = sum(rho*k for rho, k, p in grains)
    damping = 1 / (1 + dt*c*chi/ratio)
    impulse = dt * sum(w*h*damping for w, h in beams)
    loss = ratio * sum(w*h*(1-damping) for w, h in beams) / c
    assert loss == chi*impulse
    kinetic, debit = F(0), F(0)
    for rho, k, p in grains:
        dp = rho*k*impulse
        kinetic += ((p+dp)**2-p*p)/(2*rho)
        debit += sum(w*dt*h*damping*k*(p+dp/2)/ratio for w, h in beams)
    assert kinetic == ratio*debit

    # Two volumes (1,4), conductance 2. Invert V+L exactly.
    for r1, r2 in ((1, -5), (3, 0), (-1, -4)):
        e = max(abs(F(6*r1+2*r2, 14)), abs(F(2*r1+3*r2, 14)))
        assert e <= max(abs(r1), F(abs(r2), 4))
        assert e*e <= r1*r1 + F(r2*r2, 4)

    # A cone of radius 3-2f meets a receding particle at radius 2+f.
    f = F(1, 3)
    assert 0 < f <= 1 and 2+f == (1-f)*3 + f
    # Transverse projector for k=(3,4,0) and its trace removal.
    k = (3, 4, 0)
    p = [[int(i == j)-F(k[i]*k[j], 25) for j in range(3)] for i in range(3)]
    assert all(sum(x*y for x, y in zip(row, k)) == 0 for row in p)
    assert sum(p[i][i] for i in range(3)) == 2
    for i in range(3):
        for j in range(3):
            assert sum(p[i][l]*p[l][j] for l in range(3)) == p[i][j]


def grain_checks():
    # Integral of a linear specific heat and its cancellation-free inverse.
    for left, right in [(0, 2), (3, 3), (4, 1)]:
        slope = F(right - left, 2)
        x = F(5, 4)
        energy = x * (left + slope * x / 2)
        heat = left + slope * x
        assert left**2 + 2*slope*energy == heat**2 and heat > 0
        assert 2*energy / (left + heat) == x

    # One overlap, unequal cell volumes, both signs of net absorption.
    rho, kappa, c, dt, ratio = F(3), F(1, 7), F(8), F(1, 5), F(4)
    dust, light, overlap = F(2), F(3), F(1, 2)
    work, scatter = F(1, 31), F(1, 37)  # Integrated kinetic increments.
    for incident, emission in [(9, 4), (3, 8)]:
        weight = overlap / light * c * dt * rho * kappa / ratio
        adjusted = incident - scatter / (ratio * light)
        final = (adjusted + weight * emission) / (1 + weight)
        q = c * dt * rho * kappa * (final - emission)
        assert q * (incident - emission) > 0
        thermal = (overlap * q - work) / dust
        assert dust * thermal + work + scatter + ratio * light * (final - incident) == 0


def taper_checks():
    # Compare the pressure derivative of q^2 w with the normalized curl factor.
    a = F(1, 25)
    for s in [F(1, 32), F(1, 3), F(1, 2), F(3, 4), F(31, 32)]:
        q, r = a * s, s / (1 - s)
        z = r - 1 / r
        assert z == 1 / (1 - s) - 1 / s
        dz_dp = (1 / s**2 + 1 / (1 - s)**2) / a
        assert q**2 * dz_dp == a * (1 + r**2)
        tail = math.exp(-abs(z))
        slope = tail / (1 + tail)**2
        w = 1 / (1 + math.exp(-z))
        analytic = 2 * q * w + q**2 * slope * dz_dp
        factor = w + a / (2 * q) * (1 + r**2) * slope
        assert math.isclose(analytic, 2 * q * factor, rel_tol=1e-15)



def treepm_checks():
    # Mesh units, Gm = 1. Each CIC interpolation supplies sinc squared.
    for x in (0., 0.1, 0.8, math.pi / 2):
        window = (math.sin(x) / x)**2 if x else 1.
        weight = (x / math.sin(x))**4 * math.exp(-4*x*x) if x else 1.
        assert math.isclose(window**2 * weight, math.exp(-4*x*x), rel_tol=1e-15)

    def potential(r):
        if r >= 5:
            return 0.
        newton = 2*(3 - 16*r*r) if r < 0.25 else 1/r
        return math.erf(r/2)/r - newton + math.erfc(2.5)/5

    for r in (0.05, 0.2, 0.3, 1., 2., 4.9, 5.1):
        step = 1.e-6
        radial = (potential(r + step) - potential(r - step)) / (2*step)
        u = r / 2
        factor = min(1, (4*r)**3) - math.erf(u) + 2*u*math.exp(-u*u)/math.sqrt(math.pi)
        assert math.isclose(radial, factor/r**2 if r < 5 else 0., rel_tol=2e-8, abs_tol=7e-11)
        if r < 0.25:
            t = u*u
            smooth = sum((-t)**i/(2*math.factorial(i)*(2*i+3)) for i in range(6))
            assert math.isclose(factor/r**3, 64 - smooth/math.sqrt(math.pi), rel_tol=1e-14)
    for side, distance in ((F(1, 4), 2), (F(1, 8), 2), (F(1, 4), 1)):
        assert (8*side < distance) == (256*(side/2)**2 < distance**2)


def phase_checks():
    # An entire dust cell intersects gas cells of unequal volumes.
    overlaps = (F(1, 4), F(1, 2))
    volumes = (F(1), F(2))
    incoming = (F(1), F(4))
    mean = sum(w*q for w, q in zip(overlaps, incoming)) / sum(overlaps)
    s, seed, k = F(1), F(2), F(1, 8)
    for outgoing, core in ((1, 0), (3, 0), (5, 0), (11, F(1, 2)), (11, 0)):
        new = max(F(core), s + k*(mean - outgoing))
        swept = seed * (s*s + s*new + new*new)
        dm = [w*swept*(new - s + k*(q - mean)) for w, q in zip(overlaps, incoming)]
        assert sum(dm) == sum(overlaps)*seed*(new**3 - s**3)
        if outgoing == mean:
            assert dm[0] < 0 < dm[1] and new == s
        if not new:
            assert sum(dm) == -sum(overlaps)*seed*s**3
        vapor = [-mass/vol for vol, mass in zip(volumes, dm)]
        assert sum(v*q for v, q in zip(volumes, vapor)) + sum(dm) == 0
        # No mechanical work. Count the vapor offset once. Give the dust
        # one energy unit from radiation with a speed ratio of ten.
        latent, heat, tg, td = 7, 3, 2, 5
        carried = sum(mass*heat*(tg if mass > 0 else td) for mass in dm)
        solid = carried + latent*sum(dm) + 1
        gas = -carried + latent*sum(v*q for v, q in zip(volumes, vapor))
        assert solid + gas + 10*F(-1, 10) == 0
    for temp in (25., 200., 1000.):
        pressure = 3*math.exp(40*(1/200 - 1/temp))
        density = pressure/(2*temp)
        assert math.isclose(density*2*math.sqrt(temp), pressure/math.sqrt(temp))
        ratio = 1.5*math.exp(-70/temp)
        fraction = ratio/(1+ratio)
        assert math.isclose(fraction/(1-fraction), ratio)


def patch_and_material_checks():
    # An explicit coarse predictor spans exactly the two adjacent fine steps.
    limits = [F(1), F(7, 2), F(12)]
    interval = max(2**i*min(limits) for i in range(4) if 2**i*min(limits) <= max(limits))
    steps = [max(interval/2**i for i in range(4) if interval/2**i <= d) for d in limits]
    assert steps == [1, 2, 8]
    steps[-1] = min(steps[-1], 2*steps[-2])
    assert steps == [1, 2, 4]
    # Diffusion across one transverse jump moves energy down the gradient.
    left, right, eta, h = F(3), F(1), F(1, 8), F(1, 2)
    flux = eta*3**2*(left-right)/h
    assert flux > 0 and (left+right)*flux/2 == eta*9*(left**2-right**2)/(2*h)
    assert math.isclose(math.pi*(math.pi/6)**(2/3), 2.0408713117328876)
    for ratio in (F(1, 10), F(2)):
        fraction = min(F(9, 10), ratio)
        q = 1-fraction
        assert q >= F(1, 10)
        tracer = 2*float(q)**(1/1.4)
        assert math.isclose(tracer**1.4, 2**1.4*float(q))
        assert q*7 + fraction*7 == 7
    # Classical spherical critical nucleus, and two different pivot weights.
    sigma, v, kt, log_s = 3., 0.15, 2., math.log(5.)
    radius = 2*sigma*v/(kt*log_s)
    mu = (36*math.pi*v**2)**(1/3)*sigma/kt
    assert math.isclose(4*math.pi*sigma*radius**2/(3*kt), 4*mu**3/(27*log_s**2))
    for volume in (F(1), F(7, 3), F(8)):
        w = (volume-1)/7
        assert (1-w) + 8*w == volume
        assert (1-w)/volume + 8*w/volume == 1
    # Mean of 3(1-mu^2)/2, and the circular limit of the elliptical law.
    assert F(3, 2)*(1-F(1, 3)) == 1
    x, y, ax, ay = 3, 4, -2, 5
    angular = x*ay-y*ax
    for omega in (F(-2), F(0), F(3, 4)):
        energy = ((ax+omega*y)**2+(ay-omega*x)**2-omega**2*(x*x+y*y))/2
        assert energy == F(ax*ax+ay*ay, 2)-omega*angular
        assert (x*omega*x+y*omega*y)/(x*x+y*y) == omega
    # At rest the unnormalized crossing density integrates to twice O.
    for depth in (F(1, 3), F(2, 3), F(3)):
        p, leakage, incident = 4/(3*depth+2), 7/(3*depth+2), F(2)
        outgoing = leakage + (1-p)*incident
        assert incident-outgoing == p*incident-leakage
        a, b = 2*(outgoing+incident), 3*(outgoing-incident)
        assert min(a, a+b) >= 0
        assert (a/2+b/3)/(2*outgoing) == 1
        assert (a/2-b/3)/2 == incident


def particle_checks():
    # Eight equal corner weights on a periodic mesh of width four.
    for length, mass, corner in ((1, 2**1020, 2**1023),
                                 (3 * 2**358, 27 * 2**995, F(1, 2**76))):
        inverse = F(4, length)**3
        assert mass * inverse / 8 == corner
        if length != 1:
            # Rounding to binary64 before multiplying loses 5/32.
            assert F(float(inverse)) / inverse == F(27, 32)

    # Adjacent drifts share the image assembled from the stored position.
    # The first shell shrinks from 1/8, the second to r/2 at fixed position.
    r = 1 / 64
    for sign in (-1, 1):
        start = r if sign < 0 else 1 - r
        for distance in (math.nextafter(2*r, 0), 2*r, math.nextafter(2*r, 1)):
            stored = (start + sign * distance) % 1
            image = stored - int(sign < 0)
            assert image == sign * r
            for radius in (math.nextafter(r, 0), r, math.nextafter(r, 1)):
                assert 1/8 - radius > distance
                first = image**2 - radius**2 >= 0
                second = radius**2 - image**2 > 0 and image**2 >= (r/2)**2
                assert (first, second) == (radius <= r, radius > r)
                assert (first + second) / image**2 == 4096


def stellar_checks():
    # Sum the work on unequal volumes and compare to the binding energy
    # change from moving mass through a fixed potential difference.
    vl, vr, dm = F(1, 8), F(1, 27), F(2, 7)
    left, right = F(-5, 2), F(-7, 4)
    half = dm * (left - right) / 2
    assert vl * (half / vl) + vr * (half / vr) + dm * (right - left) == 0

    # Verify the first integral and the compactified dragging operator.
    for speed in (-0.6, 0., 0.8):
        hc, nc, n = 1.3, 0.7, 0.8
        log_h = math.log(hc) + math.log(nc / n) - 0.5 * math.log1p(-speed**2)
        assert math.isclose(math.exp(log_h) * n * math.sqrt(1 - speed**2), hc * nc)
    for x in (F(1, 10), F(1, 2), F(9, 10)):
        z, a = 1 - x, x * (1 - x)
        v, dv, ddv = 1 + x + 3*x*x, 1 + 6*x, 6
        u, du = z*z*v, z*z*dv - 2*z*v
        ddu = z*z*ddv - 4*z*dv + 2*v
        for ell in (0, 2, 4):
            angular = ell * (ell + 3)
            direct = a*a*ddu + a*(4 - 2*x)*du - angular*u
            scaled = a*a*ddv + a*(4 - 6*x)*dv + (x*(6*x - 8) - angular)*v
            assert direct == z*z*scaled

    # Resolve a removed impulse into the material and external field parts.
    axis, dp = (F(3, 5), F(4, 5), 0), (2, -5, 4)
    along = sum(b*p for b, p in zip(axis, dp))
    recoil = [p - b*along for b, p in zip(axis, dp)]
    assert sum(b*p for b, p in zip(axis, recoil)) == 0
    assert sum(p*p for p in dp) == along**2 + sum(p*p for p in recoil)


def coupled_checks():
    # Partial densities give the same conversion bound as the total
    # variation of mass fractions, independent of the density units.
    before = (F(1, 2), F(1, 3), F(1, 6))
    after = (F(1, 3), F(1, 4), F(5, 12))
    for rho in (F(1, 10), F(10**7)):
        moved = sum(abs(rho*x - rho*y) for x, y in zip(before, after)) / (2*rho)
        assert moved == sum(max(0, y-x) for x, y in zip(before, after)) == F(1, 4)

    # The Rayleigh line and reactive Hugoniot conserve total enthalpy
    # plus kinetic energy in the shock frame when heat q is included.
    rho0, e0, p0, speed = map(F, (3, 7, 2, 5))
    for y, q in [(F(1, 4), F(0)), (F(2, 5), F(3, 10))]:
        rho, u = rho0/y, speed*y
        p = p0 + rho0*speed**2*(1-y)
        e = e0 + q + (p+p0)*(1-y)/(2*rho0)
        assert p + rho*u**2 == p0 + rho0*speed**2
        assert e + p/rho + u*u/2 == e0 + p0/rho0 + speed**2/2 + q

    # Exact predictor for homologous motion and a volume-weighted
    # nickel fraction equal to the dimensionless second velocity moment.
    x, t, h = F(2), F(3), F(1, 5)
    predictor = x + h*x/t
    assert x + h*(x/t + predictor/(t+h))/2 == predictor
    edges = [F(0), F(1, 4), F(2, 3), F(1)]
    matched = F(0)
    for a, b in zip(edges, edges[1:]):
        matched += (b**3-a**3)*(a*a + b*b - (a*b)**2/(a*a+a*b+b*b))
    assert matched == 1 and F(3, 5)*matched == F(1, 5)/F(1, 3)
    # Triple alpha with unit rate and pure helium. Check symmetry,
    # mass number and charge in the molar basis.
    flux = F(2)**2*F(1, 4)**3/math.factorial(3)
    he, carbon = -3*flux, flux
    assert carbon == F(1, 96) and 4*he + 12*carbon == 2*he + 6*carbon == 0

    # Midpoint or implicit work and diffusion preserve the energy budget.
    for h, theta in [(F(1, 2), F(1, 2)), (F(4), F(1))]:
        initial, heat, t, td2 = map(F, (2, 1, 5, 4))
        loss = h*(1/t + t/td2)
        new = (initial*(1-(1-theta)*loss) + h*heat)/(1 + theta*loss)
        sample = (1-theta)*initial + theta*new
        assert new-initial == h*(heat-sample/t-t*sample/td2)

    # Equal numbers in opposing beams can have current at zero momentum.
    n, p, gamma = F(1, 8), F(3, 4), F(5, 4)
    plus, minus = n, -n
    assert gamma**2 == 1+p**2 and p*(plus+minus) == 0
    assert p/gamma*(plus-minus) == F(3, 20)
    # Densitized mass substitution leaves total energy unchanged.
    d, tau, z, b = F(3), F(2), F(1, 2), F(1, 4000)
    q = d*z
    assert d*(1+2*b*z) + (tau-2*b*q) == d+tau
    lapse, shift, v = F(2, 3), F(1, 5), F(1, 4)
    assert q*(lapse*v-shift) == z*(d*lapse*v-d*shift)


def field_and_binary_checks():
    # Match a nonuniform fine layer to a tangentially varying reconstruction.
    h = F(3, 8)
    coarse = [F(x) for x in (4, 7, 6, 3)]
    fine = [(F(a), F(b)) for a, b in ((9, 8), (7, 7), (3, 1), (6, 8))]
    ghosts = [(3*a-b+2*c)/4 for (a, b), c in zip(fine, coarse)]
    gradient = sum((pair[0]-g)/h for pair, g in zip(fine, ghosts))/4
    assert gradient == (sum(a+b for a, b in fine)/8 - sum(coarse)/4)/(2*h)

    # Recover losses from the post-kick state and test a balanced budget.
    s = F(9, 10)
    q = s*s - 1
    mu, a, v = 3, 7, F(5)
    work = mu*(v*s)**2*q/(2*s*s)
    torque = mu*a*v*s*q/(s*(1+s))
    assert work == mu*((s*v)**2-v*v)/2 and torque == mu*a*v*(s-1)
    for initial, out, added, source in [(3, 2, 4, 0), (50, 6, 2, 5+work), (105, 0, 0, torque)]:
        final = initial + added + source - out
        assert final - initial + out - added - source == 0

    # A uniform imposed current leaves the Gauss difference invariant.
    imposed, left, right = F(7, 11), F(-1, 3), F(4, 5)
    assert (imposed-right)-(imposed-left) == left-right
    # Exact mass shells at two ends of an orbit piece with a lapse gradient.
    u0, u1, g0, g1 = F(0), F(3, 4), F(1), F(5, 4)
    lapse0, lapse1 = F(3, 4), F(7, 8)
    ds = (lapse0+lapse1)/2*(u0+u1)/(g0+g1)
    force = u1-u0 + (lapse1-lapse0)/ds*(g0+g1)/2
    assert lapse1*g1-lapse0*g0 == force*ds

    # For b=3/2, levels 5 and 1 have transverse masses 4 and 2.
    w, b = F(7), F(3, 2)
    p2 = (w*w-36)*(w*w-4)/(4*w*w)
    e = w/2 + 4*b/w
    assert e*e-16 == (w-e)**2-4 == p2
    d, g = 0.003, 0.005
    mean = sum((d-g)**2+4*d*g*math.sin(math.pi*(j+0.5)/16)**2
               for j in range(16))/16
    assert math.isclose(mean, d*d+g*g)
    for z in [F(0), F(1, 5), F(500)]:
        moved = 17*z/(1+z)
        assert moved == z*(17-moved)


def check_source_intervals():
    from fractions import Fraction as Q

    # A signed column points outwards even when B points inwards.
    for bs in (Q(-5), Q(5)):
        ch, cross_term = Q(3), Q(7, 2)
        current = ch - cross_term / bs
        assert (ch - current) * bs == cross_term
    # Add the four budgets before removing the internal transfers.
    delta, loss, cost, drive, field, work, flux, spin = map(Q, (3, 4, 6, 7, -2, 1, 2, 5))
    shell = delta + loss - flux + work
    assert (shell + flux - spin + cost + field - drive
            + drive - field - work == delta + loss + cost - spin)
    a0, a1, w = Q(1, 4), Q(3, 4), Q(5, 12)
    w0, w1, heat = Q(-2), Q(-4), Q(1, 3)
    change = heat - w * (w1 - w0)
    assert change + a1*w1 - a0*w0 == heat + (w-a0)*w0 + (a1-w)*w1
    b, dh, de = Q(1, 5), Q(-1, 12), Q(1, 19)
    assert b*dh - dh**2/2 - de == (b**2 - (b-dh)**2)/2 - de
    rho = (Q(100), Q(1, 500))
    assert sum(heat*r/sum(rho) for r in rho) == heat
    for a, b in ((Q(0), Q(3)), (Q(5), Q(5) + Q(1, 10**12))):
        ratio = (b**5 - a**5) / (b**3 - a**3)
        assert ratio == b*b + a*a - (a*b)**2/(b*b+a*b+a*a)
    assert Q(3, 10) * (2 - Q(1, 3)) == Q(1, 2)


def magnetic_start():
    # Tensor products of two-point Lobatto derivatives on a unit cube.
    def derivative(a, bit):
        return [a[i | bit] - a[i & ~bit] for i in range(8)]

    ax = [i*i + 3*i for i in range(8)]
    ay = [i**3 - i for i in range(8)]
    bx = [-v for v in derivative(ay, 1)]
    by = derivative(ax, 1)
    bz = [x - y for x, y in zip(derivative(ay, 4), derivative(ax, 2))]
    assert all(x + y + z == 0 for x, y, z in zip(
        derivative(bx, 4), derivative(by, 2), derivative(bz, 1)))


def check_discrete_controls():
    # SSPRK(3,3) with a limited stage. The endpoint uses its own prefix.
    u, k0, k1, k2 = map(F, (7, -1, 4, 2))
    stage = (u + k0/4) + k1/4
    prefix = (u + k0/6) + k1/6
    assert stage != prefix
    assert prefix + 2*k2/3 == u + (k0 + k1 + 4*k2)/6
    # The small-transfer branch has to cover both endpoint increments.
    rho, scale = (F(3), F(2)), (F(2), F(7))
    bound = min(rho) / (10**12 * max(scale))
    assert all(bound*s*10**12 <= d for s, d in zip(scale, rho))
    assert 2*bound*max(scale)*10**12 > min(rho)
    beam = float.fromhex('0x1.fffffffffffffp+1023')
    assert (beam/2 + beam/2) + (beam/2 - beam/2) == beam
    # The damped flux is an initial guess, with a positive proper interval.
    alpha, dt, chi = F(3, 4), F(2), F(5)
    guess = F(2) / (1 + alpha*dt*chi)
    assert 0 < guess < 2 and guess + alpha*dt*chi*guess == 2
    # Diagonal A. The solution correction must use s before updating r.
    diag, rhs = (F(2), F(3)), (F(7), F(-1))
    partial = (F(2), F(-1))
    s = [b - d*y for b, d, y in zip(rhs, diag, partial)]
    v = [d*z for d, z in zip(diag, s)]
    omega = sum(t*z for t, z in zip(v, s)) / sum(t*t for t in v)
    x = [y + omega*z for y, z in zip(partial, s)]
    r = [z - omega*t for z, t in zip(s, v)]
    assert r == [b - d*y for b, d, y in zip(rhs, diag, x)]
    assert sum(t*z for t, z in zip(v, r)) == 0
    # A fractional endpoint has only its stored time and the nominal interval.
    def advance(t, n):
        for _ in range(n):
            k = math.floor(t / 0.1)
            t += (k+1)*0.1 - k*0.1
        return t

    assert advance(advance(0.037, 13), 61) == advance(0.037, 74)
    assert 256*13*(10+9)*8 == 2277992 - 1772136 == 505856


def check_sources_and_signals():
    # A scale increasing as 1+t gives unequal impulses in equal times.
    km, kp = math.log(1.5), math.log(2/1.5)
    assert km > kp and math.isclose(km + kp, math.log(2))
    a, b, w, lo, hi = 1, 2, F(7, 5), F(-5, 3), F(-2, 3)
    assert b*hi - a*lo - (w-a)*lo - (b-w)*hi == w*(hi-lo)

    # Integrating adjacent intervals reconstructs the same birth mass.
    f = .25
    def remaining(x):
        return (1+x)*math.exp(-x)
    m = 1.
    for x, y in ((0., .1), (.1, .7), (.7, 2.)):
        original = m / (1-f+f*remaining(x))
        assert math.isclose(original, 1.)
        m -= f*original*(remaining(x)-remaining(y))
    assert math.isclose(m, 1-f+f*remaining(2.))
    for s, n in enumerate((1, 7, 19, 27)):
        assert sum(abs(i)+abs(j)+abs(k) <= s for i in (-1, 0, 1)
                   for j in (-1, 0, 1) for k in (-1, 0, 1)) == n
    assert F(5, 8)*F(4, 5) == F(1, 2)
    for r in (1, 50):
        lost = F(21, r)*(1-F(1, 2))
        assert r*lost*F(74, 210) == F(37, 10)

    # Ray translation, helical rotation and orthogonal polarization.
    def phase(t, az, along):
        return (t-az-along) % 1
    t, u, z, dt = F(1, 8), F(1, 3), F(1, 9), F(5, 7)
    assert phase(t, u, z) == phase(t+dt, u, z+dt) == phase(t+dt, u+dt, z)
    axis = complex(.6, .8)
    assert axis**2 + (1j*axis)**2 == 0
    assert math.isclose(2*(1*(-1j).conjugate()).imag, 2)

    # A staggered carrier recovers both amplitudes at the probe.
    dx, step, omega, kx = 1/16, 1/32, 7., math.pi
    w = 2*math.sin(omega*step/2)/step
    sx = 2*math.sin(kx*dx/2)/(dx*w)
    mu = math.sqrt(1-sx*sx)
    kz = 2*math.asin(dx*w*mu/2)/dx
    assert math.isclose(sum((2*math.sin(k*dx/2)/dx)**2 for k in (kx, kz)), w*w)
    c = math.cos(omega*step/2)*math.cos(kz*dx/2)
    plus, minus = 2+3j, .5-1j
    by, ex = c*(plus+minus), mu*(plus-minus)
    assert abs((by/c+ex/mu)/2-plus) < 1.e-14
    assert abs((by/c-ex/mu)/2-minus) < 1.e-14


def reactive_controls():
    # Manufactured hydrogen cell. Coefficients include n times dt.
    x = z = F(1, 2)
    a, b, q = F(1, 2), F(1, 4), F(1, 4)
    loss = -math.expm1(-math.log(4) * float(z))
    assert math.isclose(loss, .5)
    for old, f in ((F(7, 16), 0), (F(5, 16), F(1, 2))):
        assert x - old == q*f + a*x*z - b*x*x
    assert 2*(1+x) - F(123, 40) == F(74, 10)*q/2 - x*(z+3*x)
    # Half the directed photons are absorbed. Gas and light exchange momentum.
    r, c, h, rho, p = 2, 2, 1, 2, 3
    dp = F(r*h, 2*c)
    assert p + F(r*h, c) == p + dp + F(r*h, 2*c)
    assert dp*(p+dp/2)/rho == ((p+dp)**2-p**2)/(2*rho) == F(13, 16)

    # Calibration and target use different amounts of subcycled work.
    cost = [F(w,t)/F(u,t) for w, t, u in ((4, 2, 80), (9, 3, 150))]
    assert (100*min(cost), 120*max(cost)*F(5, 4)) == (5, 9)
    # Front speeds on unequal time intervals, with a common velocity boost.
    t, path, adv = (0, 1, 3, 6), (0, 3, 11, 26), (0, 1, 3, 6)
    for boost in (0, 23):
        d = [(s+boost*u)-(a+boost*u) for s, a, u in zip(path, adv, t)]
        dt = [b-a for a, b in zip(t, t[1:])]
        v = [F(b-a,h) for a, b, h in zip(d, d[1:], dt)]
        assert v == [2, 3, 4]
        assert sum(u*h for u, h in zip(v, dt))/sum(dt) == F(d[-1]-d[0], t[-1]-t[0])

    # Offset before division, and integrated transmission of two subsegments.
    e0 = 847.
    offsets = [((e0+i*math.ulp(e0))-e0)/e0 for i in range(-2, 3)]
    assert all(a < b for a, b in zip(offsets, offsets[1:]))
    assert offsets[1] == -offsets[3]
    for b in (0., 1.e-15, .4, 20.):
        def transmission(d):
            return -math.expm1(-d)/d if d else 1.
        part = (1 + math.exp(-b/2))*transmission(b/2)/2
        assert math.isclose(transmission(b), part, rel_tol=2.e-15)
    assert math.isclose(2.5*math.log10(10**.4), 1.)
    # Child averaging preserves mass. Positive atmosphere and outflow oppose.
    mass = sum(F(i, 8) for i in range(1, 9))
    assert mass == F(9, 2)
    assert mass - 5 - F(1, 4) + 3*F(1, 4) == 0


def surface_exchange():
    # A single face changes total budgets only by equal and opposite fluxes.
    for u in (F(-2), F(3)):
        left, right = F(2), F(8)
        press = (left + right)/6
        flux = u*((left if u > 0 else right) + press)
        assert flux == (F(-58, 3) if u < 0 else 11)
        assert -(press-left/3) == (press-right/3) == -1
        assert u*(left+left/3) == 4*left*u/3
    # Work paid by radiation includes the quadratic term even from rest.
    for v in (0, 2):
        rho, kick = F(3), F(-1, 2)
        assert (v+kick/(2*rho))*kick == rho*((v+kick/rho)**2-v*v)/2
    for q in (F(0), F(1, 8), F(5)):
        w, h1, star = q/(1+q), F(2), F(20)
        heat = h1 + w*(h1**4-star)
        e1 = star/(1+q) + w*h1**4
        assert h1+e1 == heat+star

    # A common angular velocity and traction, including reversed polarity.
    for sign in (-1, 1):
        zl, zr, ol, ore = 4, 7, F(1, 4), F(1, 2)
        hl, hr = F(sign, 3), F(2*sign, 3)
        omega = (zl*ol + zr*ore + sign*(hr-hl))/(zl+zr)
        tau = sign*(sign*zl*(ol-omega)-hl)
        assert tau == sign*(sign*zr*(omega-ore)-hr)
        assert tau == F(-12, 11)
        assert omega*tau == -omega*sign*(hl+sign*zl*(omega-ol))
    # At fixed D and p/rho^2 the pressure contribution 2pW^2 is constant.
    def momentum(v):
        return (2/math.sqrt(1-v*v)+3+4)*v
    v, eps = .6, 1.e-5
    assert math.isclose((momentum(v+eps)-momentum(v-eps))/(2*eps),
                        2*1.25**3+3+4, rel_tol=1.e-9)
    # Orthogonal E along x, B along z. Only K_xz contributes.
    ex, bz, kxz = F(2), F(-5), F(1, 4)
    parallel = -2*kxz*ex*bz
    assert bz*(parallel/bz) == F(5)
    # Cooling, group photon count, and a charge crossing the right boundary.
    g0, z = 40., .05
    g1 = g0*(1+3*z)**(-1/3)
    assert math.isclose((g0/g1)**3-1, 3*z)
    energy, scales = (4, 9), (2, 3)
    count = sum(F(e, c) for e, c in zip(energy, scales))
    eff = sum(energy)/count
    assert sum(energy)/eff == count == 5 and eff == F(13, 5)
    before, escaped = F(-3, 4), -1
    assert 0-before+escaped == -F(1, 4)
    # A shell with dimensionless speed 108/847 forces an extra bin on the left.
    for speed, expected in [(0, 107), (F(107, 847), 107), (F(108, 847), 109),
                            (F(846, 847), 847)]:
        width = next(d for d in range(107, 848, 2) if F(d, 847) >= speed)
        assert width == expected
    assert (math.ulp(847.)/4-847.)/847. == -1.



def mapped_and_stellar():
    # Sheared affine cell, area matrix G times A equals det(A) I.
    a, g = ((2, 1), (0, 3)), ((3, -1), (0, 2))
    for i in range(2):
        for j in range(2):
            assert sum(g[i][k] * a[k][j] for k in range(2)) == 6 * (i == j)
    # Recover the quadratic with equal weights, preserve constants for unequal ones.
    def blend(p, candidates, z0, weights):
        base = 4 * len(candidates) * z0
        dw = [w - z0 for w in weights]
        return F(base * p + sum(d * q for d, q in zip(dw, candidates)), base + sum(dw))
    assert blend(7, [2, 3], 2, [2, 2]) == blend(7, [7, 7], 4, [6, 2]) == 7
    # Finite-volume work for two unequal cells.
    mass, drop = F(5, 11), F(3, 4)
    volumes = [1, F(1, 8)]
    work = [mass * drop / (2 * v) for v in volumes]
    assert sum(v * w for v, w in zip(volumes, work)) == mass * drop
    # Weighted cold floor and volume-dependent center.
    weights, tau, floor, vol = [1, 4, 1], [1, 6, 3], [3, 4, 3], [2, 1, 3]
    def total(q):
        return sum(w * x for w, x in zip(weights, q))
    delta = [c - t for t, c in zip(tau, floor)]
    plus, minus = [max(0, d) for d in delta], [max(0, -d) for d in delta]
    fraction = F(total(plus), total(minus))
    fixed = [t + p - fraction * m for t, p, m in zip(tau, plus, minus)]
    assert all(t >= c for t, c in zip(fixed, floor)) and total(fixed) == total(tau)
    center = [F(v * total(tau), total(vol)) for v in vol]
    assert total([c + F(1, 3) * (t - c) for t, c in zip(fixed, center)]) == total(tau)
    # Each column of the line filter preserves its own quadrature weight.
    for i, w in enumerate(weights):
        left, mid, right = [F(int(i == j)) for j in range(3)]
        assert total([(left+mid)/2, (left+6*mid+right)/8, (mid+right)/2]) == w
    # Simultaneous reaction leaves the heat rate invariant.
    drive, load, fluid, field = 13, 2, 7, 5
    accel = F(drive - load, fluid + field)
    torque, omega = load + field * accel, F(2, 9)
    assert drive - torque == fluid * accel
    assert (8 - omega * torque) - omega * (5 - torque) == 8 - omega * 5
    # The exterior transfer conserves each component with equal nodal weights.
    for removed in (F(3, 4), F(-1, 5)):
        assert sum(removed * d / 7 for d in (1, 2, 4)) == removed
    # A fixed station can be replenished even while reactions consume fuel.
    x0, xs, x1 = F(1, 2), F(3, 4), F(2, 3)
    assert x0 - x1 - (xs - x1) == F(-1, 4)


def grouped_and_tracer_checks():
    # Band gradients can oppose one another. A common midpoint includes
    # the cross terms in the kinetic energy, even for a kick from rest.
    left, right = (F(11), F(4)), (F(5), F(13))
    dt_area = F(1, 5)
    for u, v in [(F(0), F(0)), (F(-1, 4), F(3, 4)), (F(-1, 4), F(-1, 3))]:
        speed = (u + v) / 2
        flux = [speed * ((l if speed >= 0 else r) + (l+r)/6)
                for l, r in zip(left, right)]
        budget = F(0)
        for vel, volume, rho, sign in [(u, 2, 3, -1), (v, 5, 2, 1)]:
            kicks = [dt_area * (l-r) / (6*volume) for l, r in zip(left, right)]
            end = vel + sum(kicks)/rho
            work = [(vel+end)*k/2 for k in kicks]
            kinetic = rho*(end**2-vel**2)/2
            assert sum(work) == kinetic
            assert kinetic != sum(vel*k + k*k/(2*rho) for k in kicks)
            budget += volume*(kinetic + sum(sign*dt_area*f/volume-w for f, w in zip(flux, work)))
        assert budget == 0

    # Band edges 0, 2, 5, infinity. Test both directions including
    # a large drift and exact zero outer flux.
    initial = [F(2), F(3), F(7)]
    for drift, rates in [(3, [1, F(5, 3), 0]), (-3, [0, F(2, 3), 1])]:
        updated = initial.copy()
        incoming = 0
        for i in ([0, 1, 2] if drift > 0 else [2, 1, 0]):
            q = abs(drift)*rates[i]
            updated[i] = (initial[i]+incoming)/(1+q)
            incoming = q*updated[i]
        assert incoming == 0 and sum(updated) == sum(initial) and min(updated) > 0
        assert (updated[0] < initial[0]) == (drift > 0)
        assert (updated[2] > initial[2]) == (drift > 0)

    # Prescribe a final thermal state and recover its initial gas budget.
    depths, blackbody = [F(2), F(0), F(3)], [F(3), F(4), F(5)]
    for before in [initial, blackbody]:
        after = [(e+b*p)/(1+b) for e, b, p in zip(before, depths, blackbody)]
        h0 = 8 + sum(b*(p-e)/(1+b) for e, b, p in zip(before, depths, blackbody))
        assert h0 + sum(before) == 8 + sum(after)
        assert after[1] == before[1]
        if before == blackbody:
            assert after == before and h0 == 8

    for cutoff in (1.e8, 2.e8):
        start = 1.e7 + math.ulp(cutoff)/2
        end = math.nextafter(cutoff, math.inf)
        assert (cutoff-start)/(end-start) == 1.
        direct = (end-cutoff)/(end-start)
        exact = float((F(end)-F(cutoff))/(F(end)-F(start)))
        assert direct > 0 and abs(direct-exact) <= math.ulp(exact)


def binary_audit_checks():
    # Cross the phase cut in both directions. Antipodes can round inside pi.
    def turns(*points):
        phases = [math.atan2(y, x) for x, y in points]
        return sum(math.remainder(b-a, math.tau)
                   for a, b in zip(phases, phases[1:])) / math.tau

    arc = [(-1, 1), (-1, -1)]
    circle = [(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)]
    for points, result in ((arc, .25), (circle, 1)):
        assert turns(*points) == result
        assert turns(*reversed(points)) == -result
    for y in (F(5, 2**54), F(-5, 2**54)):
        for u, v in ((-1, -y), (-2, -2*y), (-1, y)):
            assert (u < 0 and v-y*u == 0) == (y*v < 0)
        assert .49 < abs(turns((1, y), (-1, y))) < .5

    # Remove the common factor 4 pi / 3. The shifted outer shell includes vacuum.
    for boundary in [1 + F(k, 2**26) for k in (-1, 0, 1)]:
        star = [(0, boundary, 0, 10), (boundary, 2, 1, 8)]
        for last in (2, 3):
            mass = helium = thermal = 0
            for left, right in [(0, 1), (1, last)]:
                m = he = mt = 0
                for inner, outer, x, temp in star:
                    a, b = max(left, inner), min(right, outer)
                    if a < b:
                        dm = (b-a)*(b*b + a*b + a*a)
                        assert dm == b**3 - a**3
                        m += dm
                        he += dm*x
                        mt += dm*temp
                volume = right**3 - left**3
                rho = F(m, volume)
                mass += volume*rho
                helium += volume*rho*F(he, m)
                thermal += volume*rho*F(mt, m)
            assert mass == 8 and mass-helium == boundary**3
            assert thermal == 10*boundary**3 + 8*helium


def precision_checks():
    # Spherical volume and the axisymmetric reference in the spherical limit.
    moment = sum(F((-1)**j * math.comb(6, j), 2*j+3) for j in range(7))
    assert 3*moment == F(1024, 15015)
    # Outside a sphere, D=1. Set s=r*t and remove the dimensional factors.
    potential = sum(F((-1)**j * math.comb(7, j), 2*j+1) for j in range(8))
    assert 2*potential/7 == 4*moment  # |Phi| r = |g| r^2 = G M

    # Three ordered uniform samples partition the tetrahedral weight.
    a, b, c = F(1, 8), F(1, 2), F(7, 8)
    weights = (a, b-a, c-b, 1-c)
    assert sum(weights) == 1 and min(weights) >= 0
    for r in (F(1, 5), 1-F(1, 2**60)):
        left, right = F(2**60), F(25)
        assert left + r*(right-left) == right + (1-r)*(left-right)
    assert float(r) == 1 and float(1-r) > 0

    # Both orderings of the thermal escape test. Strict equality stays bound.
    binding = 2.**55
    for k, u in ((binding, .5), (.5, binding), (binding, 0.), (8., binding-8.)):
        assert k+u == binding
        assert (u > binding-k or k > binding-u) == (F(k)+F(u) > F(binding))

    # Check the stable nickel daughter against high-precision exponentials.
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 80
        for x in (Decimal("1e-16"), Decimal(".001"), Decimal(".01")):
            y = x*Decimal("8.76")/Decimal("111.4")
            exact = 1-(-x).exp()-x*((-y).exp()-(-x).exp())/(x-y)
            series = x*y*sum((-1)**j * sum(x**(j-k)*y**k for k in range(j+1))
                             / math.factorial(j+2) for j in range(6))
            assert abs(series-exact) < Decimal("6e-17")*exact


def orbital_diagnostics():
    # Eq. 222. Round in the same order as the native code. Coarsen only integers.
    nominal, speed = 8000000001., 1.e8
    length = speed*(nominal/speed)
    assert length == math.nextafter(nominal, 0.)
    assert math.floor(16*((-nominal/4)/length + .5))//2 == 1
    a = (2./3)/2 + .5
    assert int(18*a) == 14 and int(18*a)//3 == 4 and int(6*a) == 5
    # The missing corner in a twelve-level refinement of a width-eight cube.
    covered = sum(F(7, 8**j) for j in range(1, 13))
    missing = (1-covered)/8**3
    assert missing == F(1, 32768**3) < F(1, 10**13)

    # Eq. 223. Integrate the two linear modes in a unit cube.
    # The test stores momentum in units of 10^14 in cgs.
    sx, sy = 2, 3
    mean = (sx + sy)*F(1, 2)
    linear = (F(3, 4) + F(3, 20))/6
    translating = (sy*F(1, 5) - sx*F(3, 20))/6
    assert (mean, linear, translating, linear-translating) == (
        F(5, 2), F(3, 20), F(1, 20), F(1, 10))

    # Eq. 224. One binary64 spacing in density can make the first
    # signed isotope ratio negative even though the two ratios sum to one.
    tiny = F(1, 2**52)

    def gained(before, after):
        value = ((1+tiny)*after - before)/tiny
        assert value == after + (after-before)/tiny
        return value

    first = gained(F(3, 4), F(3, 4)-tiny)
    second = gained(F(1, 4), F(1, 4)+tiny)
    assert first == -F(1, 4)-tiny and first+second == 1
    start = F(3*2**52)
    assert gained(start, start) == start
    assert gained(start, start-2) == start-2-2**53

    # Eq. 225. Obtain the mixed state from total energy and momentum,
    # independently of the reduced mass expression for dissipation.
    for rho, gain, v0, vd in ((1, 1, 0, 2), (2, 5, -3, 7)):
        total = rho+gain
        v = F(rho*v0+gain*vd, total)
        energy = rho*(1+F(v0*v0, 2)) + gain*(4+F(vd*vd, 2))
        heat = F(rho*gain, 2*total)*(vd-v0)**2
        final = energy/total - v*v/2
        assert total*(final-1) - gain*(4-1) == heat
        if rho == 1:
            assert (final, heat) == (3, 1)


if __name__ == "__main__":
    mapped_and_stellar()
    surface_exchange()
    reactive_controls()
    check_sources_and_signals()
    magnetic_start()
    check_discrete_controls()
    check_source_intervals()
    if not __debug__:
        raise SystemExit("Enable Python assertions to run equation checks.")
    index()
    flux_moments()
    reconstruction()
    fluid_and_drag()
    radiation()
    gravity_and_diagnostics()
    cold_segment()
    adaptive_checks()
    grain_checks()
    taper_checks()
    treepm_checks()
    phase_checks()
    patch_and_material_checks()
    particle_checks()
    stellar_checks()
    coupled_checks()
    field_and_binary_checks()
    grouped_and_tracer_checks()
    binary_audit_checks()
    precision_checks()
    orbital_diagnostics()
    print("225 indexed equations and selected independent algebra checks passed.")
