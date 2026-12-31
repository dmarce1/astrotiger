"""Check a measured front track and tracer motion on each interval's frozen owner map."""
import argparse
import csv
import json
from pathlib import Path
import struct

from measure import require


def partition(path, expected):
    with path.open() as stream:
        w, b, length = next(stream).split()
        width, block, size = int(w), int(b), float(length)
        owners = {}
        for line in stream:
            level, i, j, k, site = map(int, line.split())
            key = level, i, j, k
            require(key not in owners and 0 <= level <= 14 and site in (0, 1), "Invalid patch")
            owners[key] = site
    require(block > 0 and width % block == 0 and size > 0, "Wrong octree dimensions")
    require([block**3*sum(v == s for v in owners.values()) for s in (0, 1)] == expected,
            "Partition counts differ from owners")
    depth = max(key[0] for key in owners)

    def locate(position):
        x = tuple(v/size + .5 for v in position)
        require(all(0 <= v < 1 for v in x), "Point outside the domain")
        for level in range(depth+1):
            scale = width << level
            key = (level, *(int(v*scale)//block for v in x))
            if key in owners:
                return owners[key]
        raise ValueError("Position missing from octree")
    return locate


def crossings(report, run, track=None):
    require(report["audit"] and report["manifest"]["localities"] == 2, "Need two-owner audit")
    points = {}
    if track:
        with track.open() as f:
            for row in csv.DictReader(f):
                cycle = int(row["cycle"])
                require(cycle not in points, "Ambiguous front position")
                points[cycle] = tuple(float(row[d+"_cm"]) for d in "xyz")
    result = []
    with (run/"tracers.bin").open("rb") as left, (run/"tracers.bin").open("rb") as right:
        magic, n, species = struct.unpack("<8sQQ", left.read(24))
        require(magic == b"O2TRAC01" and species == 13 and n, "Wrong tracer format")
        for step in report["intervals"]:
            start = step["cycle"]-1
            locate = partition(run/f"owners_{start}.txt", [x["cells"] for x in step["owners"]])
            stride = 8 + 80*n
            offset = 8*(19 + 14*n) + stride*start + 8
            left.seek(offset)
            right.seek(offset+stride)
            count, first = 0, None
            for i in range(n):
                a, b = (struct.unpack("<3d56x", f.read(80)) for f in (left, right))
                if locate(a) != locate(b):
                    count += 1
                    if first is None:
                        first = i
            front = None
            if track:
                front = locate(points[start]) != locate(points[start+1])
            result.append(dict(cycle=start+1, tracer_crossings=count, first_tracer=first,
                               front_crossing=front))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("run", type=Path)
    p.add_argument("--track", type=Path, help="independently identified front, cycle,x_cm,y_cm,z_cm")
    a = p.parse_args()
    print(json.dumps(crossings(json.loads(a.report.read_text()), a.run, a.track), indent=2))
