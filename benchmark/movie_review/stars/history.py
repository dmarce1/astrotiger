"""Read only accepted SSPRK steps. Audit symmetry, the mass budget and contact."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from tools import physical_constants as pc


KM = (1.e-5 * pc.SOLAR_GRAVITATIONAL_RADIUS)
MS = .00492549
UNIT = pc.SOLAR_MASS / ((KM * 1.e5) ** 3) / 1.e14  # 10^14 g/cm^3
FLOOR = 1.e-10
RISO = 7.0466608005
TARGET = 1.5382291712
COLS = "step t peak lapse mass floor out repair H M xx xy heat center".split()


class Run:
    def __init__(self, prefix, stats):
        table = np.loadtxt(stats, ndmin=2)
        if table.shape[1] != len(COLS) or len(table) < 2 or not np.isfinite(table).all():
            raise ValueError("Invalid diagnostic history")
        self.prefix = Path(prefix)
        for key, column in zip(COLS, table.T, strict=True):
            setattr(self, key, column)
        if (self.step[0] or self.t[0] or np.any(self.step % 1 != 0)
                or np.any(np.diff(self.step) <= 0) or np.any(np.diff(self.t) <= 0)
                or np.any(self.lapse <= 0) or np.any(self.peak <= 0)
                or np.any(self.center < 0) or np.any(self.heat < 0)):
            raise ValueError("Unphysical or unordered history")
        interval = np.diff(self.step)
        if (np.any(interval[:-1] != interval[0]) or interval[-1] > interval[0]
                or not np.allclose(self.t, self.step*(self.t[-1]/self.step[-1]),
                                   rtol=2.e-14, atol=0)):
            raise ValueError("Missing frame or inconsistent timestep")
        n, lo, self.h, self.edge, _, self.sep, self.py = np.fromfile(
            self.path(0), dtype="=f8", count=7)
        self.n, self.lo = int(n), int(lo)
        if (n != self.n or n < 12 or self.sep < 0 or self.py < 0 or (self.py and not self.sep)
                or lo != (-n if self.py else 0) or
                not (self.h > 0 and self.edge >= n * self.h)):
            raise ValueError("Bad mesh metadata")
        self.case = 2 if self.py else int(self.sep > 0)
        i = np.arange(-self.n, self.n) + .5
        self.x = self.h*i + (self.edge-self.h*n)*(i/n)**9
        self.ms = self.t * MS
        self.balance = self.mass-self.mass[0] - (self.floor-self.floor[0]) + self.out
        self.angle = .5*np.unwrap(np.arctan2(self.xy, self.xx))
        self.r = np.sqrt(self.x[self.n:]**2 + 2*self.x[self.n]**2)
        self.reference = self.plane(0)[self.n, self.n:, 0]
        if self.case == 0:
            outside = self.r > RISO
            z = .7/self.r[outside]
            alpha = self.plane(0)[self.n, self.n:, 2]
            np.testing.assert_allclose(alpha[outside], (1-z)/(1+z), atol=2.e-6, rtol=0)
        else:
            atmosphere = (2*self.edge)**3 * FLOOR
            if abs(self.mass[0]-atmosphere-2*TARGET) > .12*atmosphere+4.e-5:
                raise ValueError("Binary baryon target mismatch")

    def path(self, j):
        return self.prefix.with_name(self.prefix.name+"."+str(int(self.step[j])))

    def plane(self, j):
        # The recorded cell centers are in the first layer above z = 0.
        with self.path(j).open("rb") as stream:
            head = np.fromfile(stream, dtype="=f8", count=7)
            fields = np.fromfile(stream, dtype="=f8").reshape(self.n, self.n-self.lo, 7)
        if not np.allclose(head, [self.n, self.lo, self.h, self.edge, self.t[j],
                                  self.sep, self.py], rtol=2.e-14, atol=0):
            raise ValueError(f"Inconsistent snapshot {j}")
        if (not np.isfinite(fields).all() or np.any(fields[..., 0] <= 0)
                or np.any(fields[..., 1] < 0) or np.any(fields[..., [2, 6]] <= 0)
                or fields[..., 0].max() > self.peak[j]*(1+1.e-13)
                or not np.isclose(fields[0, -self.lo, 0], self.center[j], rtol=2.e-14, atol=0)):
            raise ValueError(f"Invalid slice {j}")
        if self.lo:
            result = np.concatenate((fields[::-1, ::-1], fields))
            result[:self.n, :, 3:5] *= -1
        else:
            half = np.concatenate((fields[:, ::-1], fields), axis=1)
            half[:, :self.n, 3] *= -1
            result = np.concatenate((half[::-1], half))
            result[:self.n, :, 4] *= -1
        return result

    def audit(self):
        pmax = 0.
        for j in range(len(self.t)):
            pmax = max(pmax, self.plane(j)[..., 1].max())
        report = dict(frames=len(self.t), final_ms=self.ms[-1], max_heat_pressure=float(pmax),
                      baryons=self.mass[0], max_balance=float(abs(self.balance).max()),
                      max_floor=float(abs(self.floor-self.floor[0]).max()),
                      max_tau_repair=float(abs(self.repair-self.repair[0]).max()),
                      max_H=float(self.H.max()), max_M=float(self.M.max()),
                      min_lapse=float(self.lapse.min()), peak_density=float(self.peak.max()),
                      max_peak_drift=float(abs(self.peak/self.peak[0]-1).max()))
        if self.case:
            for name, threshold in (("bridge", .1), ("dense_center", .9)):
                crossed = self.center > threshold*self.peak
                j = np.flatnonzero(crossed[:-1] & crossed[1:])
                report[name+"_ms"] = float(self.ms[j[0]]) if j.size else None
                if j.size and self.py:
                    report[name+"_degrees"] = float(np.degrees(self.angle[j[0]]-self.angle[0]))
        if report["max_balance"] > 1.e-8 or report["max_floor"] > .005*self.mass[0]:
            raise ValueError(f"Mass check failed: {report}")
        return report


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(Run(*sys.argv[1:]).audit(), indent=2))
