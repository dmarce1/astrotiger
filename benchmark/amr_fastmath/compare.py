import array
import math
import sys
from pathlib import Path

name = sys.argv[1]
def read(folder):
    a = array.array("d")
    a.frombytes((Path(folder) / (name + ".bin")).read_bytes())
    return a

a, b = read("base"), read("trial")
assert len(a) and len(a) == len(b)
count, absolute, scaled = 0, 0., 0.
for x, y in zip(a, b):
    assert math.isfinite(x) and math.isfinite(y)
    count += (x != y)
    d = abs(x-y)
    absolute = max(absolute, d)
    scaled = max(scaled, d / max(abs(x), abs(y), 1.))
print(name, len(a), "samples", count, "changed", absolute, "max absolute", scaled, "max scaled")
if name == "sphere":
    assert a.tobytes() == b.tobytes()
else:
    assert scaled < 2.e-12
