"""Recompute selected paper measurements from the later studies, without a solver."""
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent / "studies"


def read(name):
    with (ROOT / (name + ".csv")).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def groups(rows, *keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[k] for k in keys)].append(row)
    return result


def column(rows, name):
    return [float(row[name]) for row in rows]


def check(value, reference):
    if not math.isclose(value, float(reference), rel_tol=2e-8, abs_tol=1e-15):
        raise ValueError(f"{value} does not match {reference}")


def patch_cost():
    runs = read("hpx/hpx_patches_integrated")
    gains = defaultdict(list)
    for (count, _, _), case in groups(runs, "patches", "integrator", "subcycle").items():
        pair = groups(case, "parallel")
        times = [median(column(pair[(mode,)], "seconds")) for mode in ("0", "1")]
        gains[int(count)].append(times[0] / times[1])
    for patches, values in sorted(gains.items()):
        print(f"HPX {patches:3d} patches  {min(values):.2f}–{max(values):.2f}x")
    for (method,), trials in groups(read("hpx/amr_distributed"), "integrator").items():
        payload = {r["batch_cycles"]: int(r["halo_bytes"]) + int(r["transfer_bytes"]) for r in trials}
        print(f"{method}  payload reduction {1-payload['0']/payload['1']:.1%}")


def simd():
    batches = read("simd/raw")
    times = {(r["kernel"], r["mode"], r["round"]): float(r["ns_per_unit"]) for r in batches}
    rows = read("simd/speedups")
    for row in rows:
        kernel = row["kernel"]
        for control in ("scalar", "auto", "old"):
            ratios = [times[kernel, control, str(i)] / times[kernel, "simd", str(i)]
                      for i in range(1, int(row["rounds"]) + 1)]
            check(median(ratios), row["vs_" + control])
    print("SIMD", len(batches), "batches,", len(rows), "cases, wins over scalar and compiler only",
          *(sum(v > 1 for v in column(rows, col)) for col in ("vs_scalar", "vs_auto")))
    for (kernel,), trials in groups(read("simd/combined_raw"), "kernel").items():
        pairs = groups(trials, "round")
        ratios = []
        for pair in pairs.values():
            t = {r["mode"]: float(r["ns_per_unit"]) for r in pair}
            ratios.append(t["earlier"] / t["latest"])
        print(f"{kernel}  {median(ratios):.4f}x")


def cuda():
    keys = ("family", "kernel", "variant", "side", "cells", "scope")
    for (host,), rows in groups(read("cuda/speedups"), "host").items():
        raw = read("cuda/" + {"MrCharlie": "mr", "Queen Bee": "qb"}[host])
        # The benchmark moves the CPU execution mode to cpu_path in the summary.
        for sample in raw:
            sample["variant"] = sample["variant"].replace(" scalar", "")
        samples = groups(raw, *keys)
        for row in rows:
            paired = samples.pop(tuple(row[k] for k in keys))
            check(len(paired), row["rounds"])
            cpu, gpu = (median(column(paired, f"{name}_us")) for name in ("cpu", "gpu"))
            check(cpu / gpu, row["speedup"])
            ratios = sorted(column(paired, "speedup"))
            for p in (10, 90):
                x = (len(ratios) - 1) * p / 100
                i = int(x)
                check(ratios[i] + (x - i) * (ratios[i + 1] - ratios[i]), row[f"p{p}_paired"])
        if samples:
            raise ValueError(f"Missing summaries for {len(samples)} CUDA variants")
        for (scope,), trials in groups(rows, "scope").items():
            wins = sum(q > 1 for q in column(trials, "speedup"))
            print(f"{host} {scope}  {wins}/{len(trials)} faster")
        print(f"{len(raw)} samples, maximum scaled error {max(column(raw, 'max_scaled_error')):.3g}")


def fluids():
    for (level,), rows in groups(read("sedov/profiles"), "levels").items():
        deficit = 1 - max(column(rows, "rho_rotating")) / max(column(rows, "rho_fixed"))
        difference = max(map(abs, column(rows, "rotating_minus_fixed")))
        print(f"Sedov L{level}  peak deficit {deficit:.2%}, maximum difference {difference:.5f}")
    for row in read("srhd/mean_runtime_ratio"):
        check(float(row["amr_s"]) / float(row["uniform_s"]), row["amr_over_uniform"])
        if float(row["geometric_mean_L1"]) == .005:
            print(row["solver"], "patch / uniform", row["amr_over_uniform"])
    for sample, tag in (("baseline", "before"), ("optimized", "after")):
        runs = read("mhd/" + sample)
        trials = groups(runs, "dimensions", "width", "stepping")
        for row in read("mhd/comparison"):
            for mode, prefix in (("synchronized", "sync"), ("subcycle", "sub")):
                case = trials[row["dimensions"], row["width"], mode]
                check(median(column(case, "wall_s")), row[f"{prefix}_{tag}_s"])
        print(f"CT {sample}  {len(runs)} runs, peak divergence {max(column(runs, 'divB_modal_max')):.4g},"
              f" peak normal jump {max(column(runs, 'Bn_jump_max')):.4g}")


def catalog():
    runs = read("catalog/runs")
    print("Catalog", len(runs), "runs,", len(groups(runs, "case")), "problems")
    for row in read("catalog/radiation_differences"):
        name = row["problem"]
        if name in ("emitting_sphere", "dusty_shell"):
            energies = []
            for rank in range(1, 4):
                data = read(f"catalog/{name}_m{rank}")
                radius = column(data, "r")
                energy = column(data, "E")
                weights = [j * (j + 1) + 1/3 for j in range(len(data))]
                energies.append([w * e for w, e in zip(weights, energy)])
                if name == "emitting_sphere":
                    mae = sum(abs(a - b) for a, b in zip(energy, column(data, "E_exact"))) / len(data)
                    print(f"{name} M{rank}  mean absolute energy error {mae:.6g}")
                else:
                    mass = [w * rho for w, rho in zip(weights, column(data, "rho"))]
                    mean = sum(m * r for m, r in zip(mass, radius)) / sum(mass)
                    print(f"{name} M{rank}  mean radius {4 * mean / (radius[0] + radius[-1]):.5f}")
            for i, j in ((1, 2), (1, 3), (2, 3)):
                a, b = energies[i - 1], energies[j - 1]
                check(sum(abs(x - y) for x, y in zip(a, b)) / sum(a), row[f"L1_M{i}_M{j}"])
        print(name, *(f"{100*float(row[k]):.2f}" for k in ("L1_M1_M2", "L1_M1_M3", "L1_M2_M3")))


if __name__ == "__main__":
    patch_cost()
    simd()
    cuda()
    fluids()
    catalog()
