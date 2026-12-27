"""Compare coarse/fine interface and interior errors at fixed physical volume."""
import math
from pathlib import Path

from budget import fit, read
from split import save

folder = Path("runs")
uniform = read(folder)
sync, sub = [read(folder, model="cube", sub=c) for c in (0, 1)]
assert set(sync) == set(sub) == {8, 12, 16, 20, 24, 32}
output = []
for c, rows in enumerate((sync, sub)):
    last = None
    for n, r in sorted(rows.items()):
        b = r["b_l2"]
        fraction = r["interface_volume"]
        near = r["interface_b_rms"]
        outside = math.sqrt((b*b - fraction*near*near) / (1 - fraction))
        def rate(key):
            return math.log(rows[last][key]/r[key])/math.log(n/last) if last else None
        item = dict(n=n, sub=c, b_l2=b, rate=rate("b_l2"), scaled=b*n**3,
                    uniform_ratio=b/uniform[n]["b_l2"], sub_sync_ratio=sub[n]["b_l2"]/sync[n]["b_l2"],
                    interface_rms=near, interface_rate=rate("interface_b_rms"),
                    interior_rms=outside, interface_volume=fraction, fraction_b2=fraction*(near/b)**2)
        for k in ("deg0", "deg1", "deg2", "deg3", "deg4"):
            item[k] = r[k]*n**3
        output.append(item)
        print(c, n, *(f"{x:.7g}" if x is not None else "-" for x in list(item.values())[2:]))
        last = n
    ns = sorted(rows)
    print("AMR order", c, fit(rows, ns), "last three", fit(rows, ns[-3:]))
    print("16-32", fit(rows, [16,32]), "uniform equal-width fit", fit(uniform, ns))
    print("24-32", fit(rows, [24,32]), "interface order 16-32",
          math.log2(rows[16]["interface_b_rms"]/rows[32]["interface_b_rms"]))
    print("largest div, jump, drift", *(max(r[k] for r in rows.values()) for k in ("divergence","jump","drift")))
save("comparison.csv", output)
