"""Independent checks of weighted DG3 histories and one-sided equatorial traces."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from leaf_history import HEADER, History, MS


class DgRun(History):
    def __init__(self, prefix):
        super().__init__(prefix)
        dg, transfers = [], []
        self.setup = None
        with self.path("txt").open() as f:
            for line in f:
                if line.startswith("# setup "):
                    _, _, shift, ctt, regrid, cfl, padded = line.split()
                    if (self.setup is not None or dg or transfers or shift not in ("driver", "frozen")
                            or not 12 <= int(ctt) <= 128 or int(regrid) < 0 or not 0 < float(cfl) <= 1
                            or padded not in ("0", "1") or padded == "1" and not self.mesh.py):
                        raise ValueError("Invalid gauge or mesh setup")
                    self.setup = dict(shift=shift, ctt=int(ctt), regrid=int(regrid),
                                      cfl=float(cfl), padded=padded == "1")
                if line.startswith("# DG3 "):
                    dg.append(list(map(float, line.split()[2:])))
                if line.startswith("# remap "):
                    transfers.append(list(map(float, line.split()[2:])))
        d = np.array(dg)
        if d.shape != (len(self.t), 8) or not np.isfinite(d).all():
            raise ValueError("Missing or invalid DG counters")
        if (np.any(d[0]) or np.any(d[:, :5] % 1) or np.any(d[:, 0] != np.arange(len(d)))
                or np.any(np.diff(d[:, 1:5], axis=0) < 0)):
            raise ValueError("Nonmonotone DG counters")
        _, self.updates, self.limited, self.retries, self.vetoes, self.energy, dt_min, dt_max = d.T
        dt = np.diff(self.t)/np.diff(self.step)
        if (np.any(dt_min[1:] <= 0) or np.any(dt_min[1:] > dt*(1+1.e-10))
                or np.any(dt_max[1:] < dt*(1-1.e-10)) or np.any(dt_max < dt_min)):
            raise ValueError("Invalid accepted timesteps")
        self.dt = [float(min(dt_min[1:])), float(max(dt_max[1:]))]
        times = np.diff(self.step)
        changes = np.diff(self.changes)
        counts = np.diff(self.updates)
        if (np.any(counts <= 0) or np.any(np.diff(self.limited) > counts)
                or np.any((changes == 0) & (counts != times*np.array(self.cells[:-1])))):
            raise ValueError("Element update mismatch")
        self.raw = self.adjusted = 0.
        self.check_transfers(transfers)
        self.ratio = np.array(self.center)/self.peak

    def check_transfers(self, transfers):
        """Reconstruct every output counter, including equal-size topology changes."""
        last, cells, total = 0, self.cells[0], 0
        index = grows = shrinks = 0
        previous_t = 0.
        if len(transfers) != self.changes[-1]:
            raise ValueError("Incorrect number of mesh transfers")
        for j, end in enumerate(self.step):
            while index < len(transfers) and transfers[index][0] <= end:
                step, t, old, new, delta, reset, residual = transfers[index]
                if (not all(map(math.isfinite, transfers[index])) or not j
                        or not max(previous_t, self.t[j-1]) < t <= self.t[j]
                        or (step == end) != (t == self.t[j])
                        or not step.is_integer() or step <= max(last, self.step[j-1]) or cells != old
                        or not (new > 0 and new.is_integer()) or abs(abs(delta-reset)-residual) > 1.e-25
                        or not 0 <= residual <= 1.e-10*self.mass[0]):
                    raise ValueError("Invalid regrid ledger")
                if self.setup and (not self.setup["regrid"] or step % self.setup["regrid"]):
                    raise ValueError("Transfer outside declared regrid cadence")
                total += (step-last)*old
                last, cells, previous_t = step, new, t
                grows += new > old
                shrinks += new < old
                self.raw = max(self.raw, abs(delta))
                self.adjusted = max(self.adjusted, residual)
                index += 1
            if (index != self.changes[j] or cells != self.cells[j]
                    or grows != self.grows[j] or shrinks != self.shrinks[j]
                    or total+(end-last)*cells != self.updates[j] or self.adjusted != self.remap[j]):
                raise ValueError("Regrid history disagrees with saved elements")

    def sheet(self, j):
        rows = np.asarray(list(self.leaves(j)))
        with self.path(str(j)+".dg").open("rb") as f:
            if HEADER.unpack(f.read(HEADER.size)) != (
                    self.mesh.width, self.mesh.levels, self.mesh.length,
                    self.t[j], self.step[j], self.mesh.sep, self.mesh.py):
                raise ValueError("Inconsistent trace header")
            raw = f.read()
        if len(raw) != len(rows)*22*8:
            raise ValueError("Missing face traces")
        a = np.frombuffer(raw, dtype="=f8").reshape(-1, 22)
        if not np.array_equal(a[:, :4], rows[:, :4]) or not np.isfinite(a).all():
            raise ValueError("Face and element coverage disagree")
        data = a[:, 4:].reshape(-1, 3, 3, 2)
        if (data[..., 0].min() <= 0 or data[..., 0].max() > self.peak[j]*(1+1.e-12)
                or data[..., 1].min() < 0):
            raise ValueError("Invalid physical values")
        return a[:, :4], data

    def audit(self):
        report = super().audit()
        pressure, jump, changes = 0., 0., 0
        previous = None
        levels = set()
        for j in range(len(self.t)):
            mesh, data = self.sheet(j)
            pressure = max(pressure, float(data[..., 1].max()))
            radius = abs(mesh[:, :2]).max(axis=1)
            inside = mesh[radius < self.span + mesh[:, 2]/2]
            view = set(map(tuple, inside))
            levels.update(inside[:, 3])
            if previous is not None and previous != view:
                changes += 1
            previous = view
            center = np.flatnonzero(radius < mesh[:, 2])
            if len(center) != 4:
                raise ValueError("Incomplete quarter traces")
            plus = [data[i, int(mesh[i, 0] < 0)*2, int(mesh[i, 1] < 0)*2, 0] for i in center]
            jump = max(jump, abs(np.mean(plus)-self.center[j])/self.peak[j])
        report.update(order=3, setup=self.setup, dt=self.dt, updates=int(self.updates[-1]),
                      limited=int(self.limited[-1]), predictor_fallbacks=int(self.retries[-1]),
                      vetoes=int(self.vetoes[-1]), max_energy_reset=float(max(abs(self.energy))),
                      final_energy_reset=self.energy[-1], max_raw_remap=self.raw,
                      max_face_pressure=pressure, max_midplane_asymmetry=float(jump),
                      max_ratio=float(max(self.ratio)), end_ratio=self.ratio[-1],
                      view_changes=changes, view_levels=sorted(map(int, levels)))
        for name, fraction in (("bridge", .1), ("dense", .9)):
            at = np.flatnonzero((self.ratio[1:] > fraction) & (self.ratio[:-1] > fraction))
            report[name+"_ms"] = self.t[at[0]]*MS if at.size else None
        return report

    @property
    def span(self):
        return min(30., self.mesh.length/2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    args = parser.parse_args()
    print(json.dumps(DgRun(args.prefix).audit(), indent=2, allow_nan=False))
