"""Reduce native OctoII dumps to measured surfaces, curvature and a display slice."""
import argparse
import json
from pathlib import Path

import numpy as np

from horizon import Horizon
from weyl import psi4

PACK = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])


def snapshots(folder):
    return sorted(folder.glob("[sc].[0-9]*"), key=lambda p: int(p.suffix[1:]))


class Snapshot:
    def __init__(self, path):
        with open(path, "rb") as f:
            n, lo, self.h, self.L, self.t, px, py = np.fromfile(f, "=f8", 7)
            self.n, self.orbit = int(n), bool(lo < 0)
            self.track = np.array([px, py, 0.])
            # A central recording retains the full coordinate map. Only its
            # stored index range changes. There are no padding or ghost cells.
            cropped = Path(path).name.startswith("c.")
            m = np.fromfile(f, "=f8", count=1).item() if cropped else n
            if not (1 < m <= n and int(m) == m) or (cropped and lo != -n):
                raise ValueError(f"Invalid recorded domain in {path}")
            self.m = int(m)
            nx = 2*self.m if self.orbit else self.m
            shape = (self.m, self.m, nx, 15)
            if Path(path).stat().st_size != f.tell() + 4*np.prod(shape):
                raise ValueError(f"Incorrect snapshot size in {path}")
            self.raw = np.memmap(f, dtype="=f4", mode="r", offset=f.tell(), shape=shape)
        q = np.arange(-self.m, self.m) + .5
        self.x = self.h*q + (self.L-n*self.h)*(q/n)**9

    def fetch(self, i, j, k):
        """Signed cell indices. Restore vectors and both tensors before interpolation."""
        fx = (j if self.orbit else i) < 0
        fy, fz = j < 0, k < 0
        I = np.where(fx, -1-i, i) + (self.m if self.orbit else 0)
        a = self.raw[np.where(fz, -1-k, k), np.where(fy, -1-j, j), I]
        for ij, flip in ((1, fx ^ fy), (2, fx ^ fz), (4, fy ^ fz)):
            a[..., 2+ij::6] *= np.where(flip, -1., 1.)[..., None]
        return a

    def weights(self, pos, order):
        """Local Cartesian Lagrange basis and first derivatives."""
        start = np.searchsorted(self.x, pos) - order//2
        if np.any((start < 0) | (start+order > len(self.x))):
            raise FloatingPointError("horizon stencil outside grid")
        ids = start[:, None] + np.arange(order)
        dx = pos[:, None] - self.x[ids]
        w, dw = np.ones_like(dx), np.zeros_like(dx)
        for j in range(1, order):
            diff = np.roll(dx, j, axis=1)
            den = diff - dx
            dw = (w + diff*dw) / den
            w *= diff / den
        return ids-self.m, w, dw

    def fields(self, points, order=4):
        (i, x, dx), (j, y, dy), (k, z, dz) = [self.weights(r, order) for r in points.T]
        a = self.fetch(i[:, :, None, None], j[:, None, :, None], k[:, None, None, :])
        # Reuse partial contractions on the two slow axes.
        u = np.einsum("nijkf,nk->nijf", a, z)
        v = np.einsum("nijf,nj->nif", u, y)
        c = np.einsum("nif,ni->nf", v, x)
        d = np.stack((np.einsum("nif,ni->nf", v, dx),
                      np.einsum("nijf,nj,ni->nf", u, dy, x),
                      np.einsum("nijkf,nk,nj,ni->nf", a, dz, y, x)), axis=1)
        return c[:, 2+PACK], d[:, :, 2+PACK], c[:, 0], d[:, :, 0], c[:, 8+PACK], c[:, 1]

    def observe(self, radius):
        ir = np.searchsorted(self.x, radius)
        if ir < 3 or ir+3 > len(self.x):
            raise ValueError("Curvature stencil outside recorded grid")
        k = np.arange(ir-3, ir+3)
        j = np.arange(-3, 3)
        a = self.fetch(j[None, None, :], j[None, :, None], (k-self.m)[:, None, None])
        z = self.x[k]
        r = .5*(z[2]+z[3])
        v = psi4(self.x[j+self.m], self.x[j+self.m], z, a[..., :14])
        return r, v.real, v.imag

    def plane(self):
        j = np.arange(-self.m, self.m)
        q = self.x[self.m]/self.x[self.m+1]
        a, b = (self.fetch(j[None, :], j[:, None], np.array(k)) for k in (0, 1))
        return ((a - q*q*b)/(1-q*q))[..., [14, 1, 0]]

    def mass(self):
        """Independent source integral using stored W and A on the initial slice."""
        if self.t != 0. or self.m != self.n:
            raise ValueError("Need full initial data for the ADM estimate")
        if not self.orbit:
            return 1.
        x = self.x[self.n:]
        h = np.diff(np.r_[0., (x[:-1]+x[1:])*.5, self.L])
        dx = np.r_[h[::-1], h]
        integral = 0.
        for dz, slab in zip(h, self.raw, strict=True):
            a = slab[..., 8:14].astype(float)
            aa = np.einsum("ijf,ijf,f->ij", a, a, [1., 2., 2., 1., 2., 1.])
            source = aa / slab[..., 0].astype(float)**2.5
            integral += dz * (h @ source @ dx)
        # The stored half-turn and reflection domain has 1/4 of the volume.
        return 2*.453 + integral/(4*np.pi)


def area_screen(meta):
    """Reject disconnected detections and gross area drift in these two movies."""
    common = [s for s in meta["solutions"] if s and s["common"]]
    detected = "".join("1" if s and s["common"] else "0" for s in meta["solutions"])
    if "111" not in detected:
        raise ValueError("Need at least three consecutive enclosing surfaces")
    scale = 16*np.pi*meta["mass"]**2
    peak = max(s["area"] for s in common)
    print("Maximum measured common area", peak, "Schwarzschild scale", scale)
    # Finite-domain diagnostic, not a theorem for dynamical trapped surfaces.
    if not np.isfinite(peak + scale) or peak > 1.01*scale:
        raise ValueError("Check horizon area drift before making a film")


def solve_sequence(paths, degree, order, individual_limit=.02, maxiter=65):
    """Track the outer common branch backwards, then individuals forwards.

    A failed solve is never a measurement of nonexistence. Retain only
    independently sampled roots. Exact pi symmetry supplies the other hole.
    """
    orbit = Snapshot(paths[-1]).orbit
    common = Horizon(degree, "binary" if orbit else "head")
    separate = Horizon(degree, "plane" if orbit else "axial")
    t = np.linspace(0., 2*np.pi, 241)
    directions = np.column_stack((np.cos(t), np.sin(t), np.zeros_like(t)))
    solutions = [None] * len(paths)
    for both, finder in ((True, common), (False, separate)):
        seed = None
        misses = 0
        for ix in (reversed(range(len(paths))) if both else range(len(paths))):
            if solutions[ix] is not None:
                break
            snap = Snapshot(paths[ix])
            center = np.zeros(3) if both else snap.track
            points = [snap.track, -snap.track] if both else [snap.track]
            radius = (1.1 if both else (.17 if orbit else .21))
            if both:
                radius = max(radius, np.linalg.norm(snap.track)*1.25)
            result = finder.solve(lambda p: snap.fields(p, order), center,
                                  radius if seed is None else seed, points,
                                  limit=.02 if both else individual_limit,
                                  maxiter=maxiter, tol=2.e-6 if orbit else 2.e-7)
            if result is None:
                misses += 1
                print(ix, "common" if both else "single", "unresolved", flush=True)
                if both and misses >= 3:
                    break
                seed = None
                continue
            misses = 0
            seed = result["a"]
            enclosed = np.linalg.norm(snap.track)*2 < finder.radii(
                seed, -snap.track[None, :])[0]
            ok = result["ok"] and (both or not enclosed)
            print(ix, "common" if both else "single", "pass" if ok else "reject",
                  "%.6g %.4g %.3g %d" % (result["area"], result["residual"],
                                         result["area_delta"], result["iterations"]), flush=True)
            if ok:
                outline = center + finder.radii(seed, directions)[:, None]*directions
                solutions[ix] = dict(common=both, area=result["area"],
                                     residual=result["residual"], delta=result["area_delta"],
                                     contour=outline[:, :2].tolist())
    return solutions


def reduce(folder, degree=None, order=4, radius=None, every=1, maxiter=65, initial=None):
    paths = snapshots(folder)[::every]
    first = Snapshot(paths[0])
    if first.t != 0. or len(paths) < 2:
        raise ValueError("Need an initial frame and evolution")
    full = Snapshot(initial) if initial else first
    if initial:
        m, n = first.m, first.n
        if (full.n, full.h, full.L, full.t, full.orbit) != (n, first.h, first.L, 0., True):
            raise ValueError("Wrong initial grid")
        np.testing.assert_array_equal(first.track, full.track)
        np.testing.assert_array_equal(first.x, full.x[n-m:n+m])
        for slab, reference in zip(first.raw, full.raw[:m, :m, n-m:n+m], strict=True):
            if not np.array_equal(slab, reference):
                raise ValueError("Initial crop differs from the native fields")
        print("Initial crop matches all 15 fields", m, n)
    orbit = first.orbit
    models = solve_sequence(paths, degree or (6 if orbit else 12), order, maxiter=maxiter)
    wave, track, time, plane = [], [], [], []
    for p in paths:
        a = Snapshot(p)
        if not np.isfinite(a.raw).all():
            raise ValueError(f"Nonfinite fields in {p}")
        wave.append(a.observe(radius or (2. if orbit else 1.4)))
        time.append(a.t)
        track.append(a.track[:2])
        plane.append(a.plane())
    if np.any(np.diff(time) <= 0) or not np.all(np.isfinite(wave)):
        raise ValueError("Invalid simulation sequence")
    idx = [i for i, s in enumerate(models) if s and s["common"]]
    if not idx:
        raise ValueError("No verified common horizon in these data")
    print("Resolved common", time[idx[0]], "through", time[idx[-1]], "frames", len(idx))
    summary = dict(orbit=orbit, mass=full.mass(), n=first.n, h=first.h, edge=first.L,
                   degree=degree or (6 if orbit else 12), order=order, solutions=models)
    (folder/"surfaces.json").write_text(json.dumps(summary, allow_nan=False))
    np.savez(folder/"frames.npz", time=time, track=track, wave=wave, plane=plane, x=first.x,
             ray=full.raw[0, 0, :, -1], ray_x=full.x, last=a.raw[0, 0, :, -1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--degree", type=int)
    parser.add_argument("--order", type=int, choices=[4, 6], default=4)
    parser.add_argument("--radius", type=float)
    parser.add_argument("--every", type=int, default=1)
    reduce(**vars(parser.parse_args()))
