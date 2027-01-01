"""Audit the native AMR solver records before creating a movie or comparing grids."""
import argparse
from array import array
from dataclasses import dataclass
import json
import math
from pathlib import Path
from struct import Struct

from stellar_units import MS

HEADER = Struct("=7d")
ROW = Struct("=11d")
COLUMNS = ("frame step t peak lapse mass floor out balance H M theta reduction "
           "xx xy heat center cells changes remap grows shrinks").split()


@dataclass(frozen=True)
class Slice:
    width: int
    levels: int
    length: float
    sep: float
    py: float

    def h(self, level):
        return self.length/(self.width << level)


class History:
    def __init__(self, prefix):
        self.prefix = Path(prefix)
        with self.path(0).open("rb") as f:
            width, levels, length, _, _, sep, py = HEADER.unpack(f.read(HEADER.size))
        if not (width.is_integer() and 4 <= width <= 256 and levels.is_integer()
                and 0 <= levels <= 6 and 40 <= length <= 4096
                and (sep, py) in ((0., 0.), (20., .29))):
            raise ValueError("Bad experiment header")
        self.mesh = Slice(int(width), int(levels), length, sep, py)
        self.count = []
        for key in COLUMNS:
            setattr(self, key, array("d"))
        with self.path("txt").open() as f:
            for line in f:
                if line.startswith("#"):
                    continue
                values = [float(x) for x in line.split()]
                if len(values) != len(COLUMNS)+1+levels or not all(map(math.isfinite, values)):
                    raise ValueError("Truncated or non-finite history")
                for key, v in zip(COLUMNS, values[:len(COLUMNS)], strict=True):
                    getattr(self, key).append(v)
                self.count.append(tuple(values[len(COLUMNS):]))
        if len(self.t) < 2 or self.t[0] or self.step[0] or self.changes[0] or self.floor[0] or self.out[0]:
            raise ValueError("Missing initial conditions")
        for j, counts in enumerate(self.count):
            integers = (*counts, self.cells[j], self.changes[j], self.grows[j], self.shrinks[j], self.step[j])
            if not all(x.is_integer() and x >= 0 for x in integers):
                raise ValueError("Nonintegral cell, step or change counts")
            if (self.frame[j] != j or self.t[j] != j*self.t[1]
                    or (j and (self.step[j] <= self.step[j-1] or self.changes[j] < self.changes[j-1]))
                    or self.grows[j]+self.shrinks[j] > self.changes[j]
                    or sum(counts) != self.cells[j]
                    or sum(n/8**l for l, n in enumerate(counts)) != width**3
                    or (j and self.changes[j] == self.changes[j-1] and counts != self.count[j-1])):
                raise ValueError("Inconsistent leaf inventory or sample times")
            balance = self.mass[j]-self.mass[0]-self.floor[j]+self.out[j]
            if (not (0 < self.center[j] <= self.peak[j]*(1+1.e-12) and self.lapse[j] > 0)
                    or min(self.H[j], self.M[j], self.theta[j], self.reduction[j], self.heat[j]) < 0
                    or abs(balance-self.balance[j]) > 1.e-13 or abs(balance) > 1.e-9*self.mass[0]
                    or not 0 <= self.remap[j] <= 1.e-10*self.mass[0]):
                raise ValueError("Invalid diagnostics or mass budget")

    def path(self, suffix):
        return self.prefix.with_name(f"{self.prefix.name}.{suffix}")

    def leaves(self, j):
        """Return one actually recorded z=0+ leaf sheet after checking exact coverage."""
        s = self.mesh
        n = s.width << s.levels
        finest = s.h(s.levels)
        with self.path(j).open("rb") as f:
            head = HEADER.unpack(f.read(HEADER.size))
            if head != (s.width, s.levels, s.length, self.t[j], self.step[j], s.sep, s.py):
                raise ValueError("Mismatched frame")
            data = f.read()
        if len(data) % ROW.size:
            raise ValueError("Partial leaf")
        covered = [0]*n
        count = [0]*(1+s.levels)
        for row in ROW.iter_unpack(data):
            x, y, dx, level, rho, p, lapse, vx, vy, k, w = row
            if (not all(map(math.isfinite, row)) or not level.is_integer() or not 0 <= level <= s.levels
                    or not (0 < rho <= self.peak[j]*(1+1.e-12) and p >= 0 and lapse > 0 and w > 0)):
                raise ValueError("Bad recorded cell")
            level = int(level)
            count[level] += 1
            stride = 1 << (s.levels-level)
            i, q = (round((a+s.length/2-dx/2)/finest) for a in (x, y))
            if (not 0 <= min(i, q) <= max(i, q) <= n-stride or i % stride or q % stride
                    or not math.isclose(dx, s.h(level), rel_tol=2.e-14)
                    or abs((i+stride/2)*finest-s.length/2-x) > 1.e-11*s.length
                    or abs((q+stride/2)*finest-s.length/2-y) > 1.e-11*s.length):
                raise ValueError("Leaf misaligned with solver lattice")
            mask = ((1 << stride)-1) << i
            for r in range(q, q+stride):
                if covered[r] & mask:
                    raise ValueError("Overlapping leaves")
                covered[r] |= mask
        if (any(line != (1 << n)-1 for line in covered) or
                any(a > b for a, b in zip(count, self.count[j], strict=True))):
            raise ValueError("Missing or unreported leaves")
        return ROW.iter_unpack(data)

    def audit(self):
        pmax = 0.
        changed = 0
        last = None
        present = set()
        for j in range(len(self.t)):
            geometry = set()
            for row in self.leaves(j):
                geometry.add(row[:4])
                present.add(int(row[3]))
                pmax = max(pmax, row[5])
            if last is not None and geometry != last:
                changed += 1
                if self.changes[j] == self.changes[j-1]:
                    raise ValueError("Unreported mesh change")
            last = geometry
        if not self.mesh.levels and self.changes[-1]:
            raise ValueError("Uniform mesh changed")
        return dict(frames=len(self.t), steps=int(self.step[-1]), final_ms=self.t[-1]*MS,
                    min_cells=int(min(self.cells)), max_cells=int(max(self.cells)),
                    changes=int(self.changes[-1]), visible_changes=changed, levels=sorted(present),
                    max_remap=max(self.remap), max_balance=max(map(abs, self.balance)),
                    floor=self.floor[-1], out=self.out[-1], max_floor=max(map(abs, self.floor)),
                    initial_mass=self.mass[0], peak_density=max(self.peak), max_heat_pressure=pmax,
                    max_H=max(self.H), max_M=max(self.M), max_theta=max(self.theta),
                    max_reduction=max(self.reduction), min_lapse=min(self.lapse))


def compare(uniform, adaptive):
    a, b = History(uniform), History(adaptive)
    x, y = a.mesh, b.mesh
    if (x.levels or not y.levels or (x.width, x.length, x.sep, x.py) !=
            (y.width << y.levels, y.length, y.sep, y.py) or a.t != b.t):
        raise ValueError("Not a matched uniform/AMR pair")
    if not math.isclose(a.peak[0], b.peak[0], rel_tol=1.e-9):
        raise ValueError("Initial stellar maxima disagree")
    result = dict(uniform=a.audit(), adaptive=b.audit(), same_step_counts=a.step == b.step,
                  max_peak_difference=max(abs(u-v)/u for u, v in zip(a.peak, b.peak, strict=True)),
                  max_lapse_difference=max(abs(u-v) for u, v in zip(a.lapse, b.lapse, strict=True)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix")
    parser.add_argument("--uniform")
    args = parser.parse_args()
    report = compare(args.uniform, args.prefix) if args.uniform else History(args.prefix).audit()
    print(json.dumps(report, allow_nan=False, indent=2))
