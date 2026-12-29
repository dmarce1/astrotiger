import math

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss


class Horizon:
    """Star-shaped MOTS in Cartesian conformal data, W = psi^-2."""

    def __init__(self, L=10, sym="head", axis=None):
        if sym not in ("head", "axial", "binary", "plane", "full"):
            raise ValueError("unknown symmetry")
        self.L = L
        self.axial = sym in ("head", "axial")
        if axis is None:
            axis = 0 if self.axial else 2
        self.rot = (axis + 1) % 3

        def keep(l, m):
            if sym == "head":
                return m == 0 and l % 2 == 0
            if sym == "axial":
                return m == 0
            if sym == "binary":
                return l % 2 == 0 and m % 2 == 0
            if sym == "plane":
                return (l + m) % 2 == 0
            return True

        self.modes = [(l, m) for l in range(L + 1)
                      for m in range(-l, l + 1) if keep(l, m)]
        self.den = np.array([l * (l + 1) + 2 for l, m in self.modes])
        self.grid = self._grid(False)
        self.audit = None

    def _basis(self, mu, ph, deriv=True):
        # Real harmonics normalized to mean square 1, Y00 = 1.
        s = np.sqrt(np.maximum(0., 1. - mu * mu))
        cols = []
        for l, m in self.modes:
            j = abs(m)
            norm = math.sqrt((2 * l + 1) * (2 if j else 1)
                             * math.factorial(l - j) / math.factorial(l + j))
            p = Legendre.basis(l).deriv(j)
            f = norm * s**j * p(mu)
            b = np.cos(j * ph) if m >= 0 else np.sin(j * ph)
            y = f * b
            if not deriv:
                cols.append(y)
                continue
            db = -j * np.sin(j * ph) if m >= 0 else j * np.cos(j * ph)
            cot = mu / s
            df = j * cot * f - norm * s**(j + 1) * p.deriv()(mu)
            u, v = df * b, f * db / s
            vv = cot * u - j * j * y / (s * s)
            uu = -l * (l + 1) * y - vv
            uv = (df - cot * f) * db / s
            cols.append(np.array([y, u, v, uu, uv, vv]))
        return np.stack(cols, axis=-1)

    def _grid(self, audit):
        nt = self.L + 5 + int(audit)
        mu, w = leggauss(nt)
        if self.axial and not audit:
            ph = np.array([0., np.pi / 4])
        else:
            np_ = 5 if self.axial else 2 * nt + 1
            ph = 2 * np.pi * (np.arange(np_) + .5 * audit) / np_
        w = np.repeat(w / (2 * len(ph)), len(ph))
        mu, ph = np.repeat(mu, len(ph)), np.tile(ph, nt)
        st, cp, sp = np.sqrt(1 - mu * mu), np.cos(ph), np.sin(ph)

        def xyz(x, y, z):
            return np.roll(np.column_stack((x, y, z)), self.rot, axis=1)

        n = xyz(st * cp, st * sp, mu)
        et = xyz(mu * cp, mu * sp, -st)
        ep = xyz(-sp, cp, np.zeros_like(mu))
        return w, n, np.stack((et, ep), axis=1), self._basis(mu, ph)

    def radii(self, a, directions):
        """directions are N x 3 Cartesian displacements from the center."""
        x = np.roll(np.asarray(directions, float), -self.rot, axis=1)
        r = np.linalg.norm(x, axis=1)
        mu = np.clip(x[:, 2] / np.where(r > 0, r, 1.), -1., 1.)
        ph = np.arctan2(x[:, 1], x[:, 0])
        return self._basis(mu, ph, False) @ a

    def _eval(self, fields, center, a, grid):
        w, n, e, Y = grid
        h, u, v, uu, uv, vv = np.einsum("bni,i->bn", Y, a)
        if not np.all(h > 0):
            raise FloatingPointError("nonpositive radius")
        g, dg, W, dW, A, K = fields(center + h[:, None] * n)
        # Tangents use the orthonormal angular frame theta, phi/sin(theta).
        dh = np.column_stack((u, v))
        T = h[:, None, None] * e + dh[:, :, None] * n[:, None, :]
        R = np.einsum("nai,nij->naj", T, g)
        q = np.einsum("nai,nbi->nab", R, T)
        detq = q[:, 0, 0] * q[:, 1, 1] - q[:, 0, 1]**2
        detg = np.linalg.det(g)
        if not np.all((detq > 0) & (detg > 0) & (W > 0)):
            raise FloatingPointError("invalid metric or conformal factor")
        qi = q[:, ::-1, ::-1].copy()
        qi[:, 0, 1] *= -1
        qi[:, 1, 0] *= -1
        qi /= detq[:, None, None]
        # Conformal unit normal, contravariant. sn is its covector dot n.
        s = np.cross(R[:, 0], R[:, 1]) / np.sqrt(detg * detq)[:, None]
        sn = h * h * np.sqrt(detg / detq)
        # s_k Gamma^k_ij, contracted below with a symmetric projector.
        C = (np.einsum("nk,nijk->nij", s, dg)
             - .5 * np.einsum("nk,nkij->nij", s, dg))
        B = np.einsum("nai,nij,nbj->nab", T, A + W[:, None, None] * C, T)
        # Unit-sphere covariant Hessian of X, contracted with s_i.
        f = W * sn
        B[:, 0, 0] += f * (uu - h - 2 * u * u / h)
        B[:, 0, 1] += f * (uv - 2 * u * v / h)
        B[:, 1, 0] += f * (uv - 2 * u * v / h)
        B[:, 1, 1] += f * (vv - h - 2 * v * v / h)
        theta = (-np.einsum("nab,nab->n", qi, B)
                 - 2 * np.einsum("ni,ni->n", s, dW) - (2. / 3.) * K)
        rootq = np.sqrt(detq)
        area = 4 * np.pi * np.dot(w, rootq / W**2)
        lam = rootq / (W * detg**(1. / 6.))
        step = np.einsum("ni,n->i", Y[0], w * lam * theta) / self.den
        if not np.all(np.isfinite(step)) or not np.isfinite(area):
            raise FloatingPointError("invalid expansion")
        return step, h, theta, area

    def solve(self, fields, center, seed, contain=(), tol=2.e-7,
              limit=.02, maxiter=100, newton=None, area_tol=.002):
        """None means unresolved. Only plot solutions with result['ok']."""
        c = np.asarray(center, float)
        a = np.zeros(len(self.modes))
        if np.ndim(seed) == 0:
            a[0] = seed
        else:
            a[:] = seed
        if newton is None:
            newton = len(a) <= 18
        points = np.asarray(contain, float).reshape(-1, 3) - c

        def enclosed(x):
            return (not len(points) or np.all(
                self.radii(x, points) > np.linalg.norm(points, axis=1)))

        def evaluate(x):
            return self._eval(fields, c, x, self.grid)

        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                if not enclosed(a):
                    return None
                for it in range(maxiter + 1):
                    r, h, theta, area = evaluate(a)
                    err = np.linalg.norm(r)
                    if err <= tol * a[0]:
                        if self.audit is None:
                            self.audit = self._grid(True)
                        _, _, th2, area2 = self._eval(fields, c, a, self.audit)
                        scale = np.sqrt(area2 / (4 * np.pi))
                        residual = scale * max(np.max(abs(theta)), np.max(abs(th2)))
                        delta = abs(area - area2) / area2
                        return dict(a=a.copy(), center=c.copy(), area=area2,
                                    areal_radius=scale, residual=residual,
                                    area_delta=delta, iterations=it,
                                    ok=bool(residual <= limit and delta <= area_tol))
                    if it == maxiter:
                        return None
                    use_newton = newton and it >= 5
                    if use_newton:
                        eps = 1.e-5 * a[0]
                        J = np.empty((len(a), len(a)))
                        for j in range(len(a)):
                            b = a.copy()
                            b[j] += eps
                            J[:, j] = (evaluate(b)[0] - r) / eps
                        step = np.linalg.solve(J, r)
                    else:
                        step = r
                    dh = np.einsum("ni,i->n", self.grid[3][0], step)
                    factor = min(1., .35 / max(1.e-30, np.max(abs(dh) / h)))
                    for _ in range(12):
                        b = a - factor * step
                        if enclosed(b) and (not use_newton or
                                            np.linalg.norm(evaluate(b)[0]) < err):
                            a = b
                            break
                        factor *= .5
                    else:
                        return None
        except (FloatingPointError, np.linalg.LinAlgError):
            return None


def brill_lindquist(positions, masses):
    """Analytic, time-symmetric puncture data in isotropic coordinates."""
    def fields(x):
        psi = np.ones(len(x))
        grad = np.zeros_like(x, dtype=float)
        for p, m in zip(positions, masses):
            dx = x - p
            r2 = np.einsum("ni,ni->n", dx, dx)
            u = .5 * m / np.sqrt(r2)
            psi += u
            grad -= (u / r2)[:, None] * dx
        g = np.broadcast_to(np.eye(3), (len(x), 3, 3))
        dg = np.zeros((len(x), 3, 3, 3))
        return (g, dg, psi**-2, -2 * psi[:, None]**-3 * grad,
                np.zeros_like(g), np.zeros(len(x)))
    return fields


def controls(near=False):
    zero = np.zeros(3)
    single = brill_lindquist([zero], [1.])
    out = {"single": Horizon(4, "full").solve(single, zero, .8, tol=1.e-10)}
    cases = [(2., 12), (1.4, 16)]
    if near:
        cases += [(1.532, 32), (1.535, 32)]
    for d, L in cases:
        p = np.array([[-d / 2, 0, 0], [d / 2, 0, 0]])
        fields = brill_lindquist(p, [1., 1.])
        out[f"common_{d}"] = Horizon(L, "head").solve(
            fields, zero, 2., contain=p, tol=1.e-9, newton=True)
        if d == 2.:
            out["individual"] = Horizon(12, "axial").solve(
                fields, p[0], .4, contain=p[:1], tol=1.e-9)
    return out
