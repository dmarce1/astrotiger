"""Validate HPX process placement, solver parity and analytic errors."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qb_multigrid"))
from summarize import columns, read


def placement(path, sites, workers):
    ranks, cores, hosts = set(), set(), {}
    for line in path.read_text().splitlines():
        if not line.startswith("QB_POOL "):
            continue
        _, rank, host, cpu, count, *mask = line.split()
        rank = int(rank)
        if (rank in ranks or int(count) != workers or len(mask) != workers or cpu not in mask
                or len(set(mask)) != workers or any((host, c) in cores for c in mask)):
            raise ValueError(("Duplicate or misplaced HPX worker", line, path))
        ranks.add(rank)
        cores.update((host, c) for c in mask)
        if hosts.setdefault(rank // (sites // 4), host) != host:
            raise ValueError(("Interleaved ranks", path))
    if ranks != set(range(sites)) or len(set(hosts.values())) != 4:
        raise ValueError(("Missing ranks or hosts", path))
    return cores


def validate(directory):
    fields, costs, errors, trials = {}, {}, {}, {}
    for width in (128, 256):
        for total in (16, 32, 64, 128):
            for workers in (1, 2, 4):
                sites = total // workers
                path = directory / f"4_{sites}_{workers}_{width}.csv"
                placement(path.with_suffix(".err"), sites, workers)
                expected = {(bc, name) for bc in ("periodic", "isolated")
                            for name in ("color", "paired", "selective", "fft2", "fft4")}
                for row in read(path):
                    bc, name = row["boundary"], row["solver"]
                    expected.remove((bc, name))
                    if (row["nodes"], row["sites"], row["n"]) != (4, sites, width):
                        raise ValueError(("Wrong launch", row))
                    mg = not name.startswith("fft")
                    if mg:
                        if (row["cutoff"] != 16 or not 0 < row["cycles"] <= 50
                                or float(row["residual"]) > 1.e-11):
                            raise ValueError(("Multigrid convergence", row))
                        # Same slab decomposition and sweep count must reproduce
                        # the fields and the ordered local folds exactly.
                        key = width, bc, sites, name == "selective"
                        value = row["digest"], row["cycles"], row["residual"]
                        if fields.setdefault(key, value) != value:
                            raise ValueError(("Changed multigrid field", row))
                    elif row["cycles"] or row["cutoff"] or float(row["residual"]):
                        raise ValueError(("FFT diagnostics", row))
                    key = width, bc, sites, name
                    traffic = row["packets"], row["bytes"]
                    if mg and costs.setdefault(key, traffic) != traffic:
                        raise ValueError(("Changed MG traffic", row))
                    norm = float(row["phi_l2"]), float(row["force_l2"])
                    reference = errors.setdefault((width, bc, "mg" if mg else name), norm)
                    if any(not math.isclose(x, y, rel_tol=1.e-8, abs_tol=1.e-10)
                           for x, y in zip(reference, norm)):
                        raise ValueError(("Analytic error changed", row))
                    row.update(workers=workers, cores=total)
                    trials[width, bc, total, workers, name] = row
                if expected:
                    raise ValueError(("Missing methods", path, expected))
    for (width, bc, sites, name), (packets, _) in costs.items():
        if name == "paired" and packets >= costs[width, bc, sites, "color"][0]:
            raise ValueError(("No packet savings", width, bc, sites))
    return trials


def plot(results):
    # Separate axes by grid size. The vertical axis is logarithmic in ms.
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 680" width="920" height="680">',
           '<title>Four-node Queen Bee gravity solve times by workers per locality</title>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="sans-serif" font-size="13" fill="#182d42">']
    def label(x, y, value, style="", anchor="middle"):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" {style}>{value}</text>')

    def line(x, y, end, color, width=1, extra=""):
        svg.append(f'<line x1="{x}" x2="{end}" y1="{y}" y2="{y}" stroke="{color}" '
                   f'stroke-width="{width}" {extra}/>')

    label(460, 27, "Queen Bee 4   /   Warm gravity solve, ms", 'font-weight="bold" font-size="19"')
    colors = {1: "#2356a9", 2: "#ba4104", 4: "#007963"}
    dashed = 'stroke-dasharray="6 4"'
    for i, (workers, color) in enumerate(colors.items()):
        x = 49 + 140 * i
        line(x, 55, x + 27, color, 3)
        label(x + 33, 60, f"{workers} worker" + ("s" if workers > 1 else ""), anchor="start")
    for x, name, pattern in [(492, "Selective multigrid", ""), (695, "FFT order 4", dashed)]:
        line(x, 55, x + 36, "#182d42", 2, pattern)
        label(x + 44, 60, name, anchor="start")
    totals = (16, 32, 64, 128)
    for row, n in enumerate((128, 256)):
        for col, bc in enumerate(("periodic", "isolated")):
            x0, y0 = 76 + 450 * col, 111 + 274 * row
            label(x0 + 171, y0 - 16, f"{bc.title()}   {n}³", 'font-weight="bold" font-size="16"')
            ticks = [2, 5, 10, 20, 50, 100, 200] if n == 128 else [10, 20, 50, 100, 200, 500, 1000, 2000]

            def height(v):
                return round(y0 + 204 * math.log(ticks[-1] / v) / math.log(ticks[-1] / ticks[0]), 1)

            for tick in ticks:
                y = height(tick)
                line(x0, y, x0 + 342, "#dce4eb")
                label(x0 - 9, y + 4, tick, anchor="end")
            for j, total in enumerate(totals):
                label(x0 + j * 114, y0 + 225, total)
            for name, pattern in [("selective", ""), ("fft4", dashed)]:
                for workers, color in colors.items():
                    points = []
                    for j, total in enumerate(totals):
                        time = results[n, bc, total, workers, name]["solve_ms"]
                        x, y = x0 + j * 114, height(time)
                        points.append(f"{x},{y}")
                        svg.append(f'<circle cx="{x}" cy="{y}" r="3" fill="{color}">'
                                   f'<title>{workers} per locality, {total} cores, {name} '
                                   f'{time:.2f} ms</title></circle>')
                    path = " ".join(points)
                    svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" '
                               f'points="{path}" {pattern}/>')
    label(460, 649, "Total physical cores across four nodes")
    label(460, 670, "One, two or four HPX workers per locality   •   Logarithmic time axis   •   Lower is faster")
    svg.append("</g></svg>")
    Path("workers.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    results = validate(Path(sys.argv[1]))
    with open("workers.csv", "w", newline="") as out:
        writer = csv.DictWriter(out, ["cores", "workers", *columns, "solve_ms", "force_ms"],
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(results[key] for key in sorted(results))
    plot(results)
    print("Verified", len(results), "measurements")
