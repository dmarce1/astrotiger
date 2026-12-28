"""Audit the effective gravity width and ownership of the five pinned A1 controls."""

import argparse
import csv
import json
import math
from pathlib import Path
import sys

CASES = ("jeans_stable", "jeans_unstable", "gravitating_slab", "sedov_3d", "cosmology_3d")
HERE = Path(__file__).resolve().parent


def require(ok, *detail):
    if not ok:
        raise ValueError(*detail)


def inspect(name, row, config):
    mesh, traffic, setup = (row[k] for k in ("mesh", "traffic", "setup"))
    mixed = config[0] == "gravity3_dm"
    base = int(setup["width"])
    end = .0001 if name == "cosmology_3d" else .00001
    require(config[0] in ("gravity3", "gravity3_dm") and float(setup["final_time"]) == end
            and setup["order"] == "3" and mesh["dimensions"] == "3", name, "control")
    require(base == config[1] and row["problem"] == setup["problem"] == name
            and row["result"] == "matched" and setup["integrator"] == "rk", name, "setup")
    cells = int(mesh["cells"])
    require(mesh["layout"] == "octree" and mesh["finest_level"] == "1"
            and mesh["stepping"] == "synchronized" and mesh["fine_steps"] == "1"
            and int(mesh["cell_updates"]) == cells and base**3 < cells < (2*base)**3, name, "hierarchy")
    width = 4 if mixed else 2
    while width**3 < cells:
        width *= 2
    require(traffic["localities"] == 2 and 0 < traffic["console_owned_gas_cells"] < cells
            and traffic["poisson_cycles"] == 48 and traffic["poisson_cells"] == 2*width**3
            and traffic["remote_poisson_cells"] == width**3
            and 0 < traffic["poisson_bytes"] <= traffic["gravity_bytes"]
            and 0 < traffic["poisson_buffers"] <= traffic["gravity_buffers"],
            name, "two slab solves")
    if mixed:
        particles = 512 if name == "cosmology_3d" else 177
        require(row["comparison"] == "exact" and len(row["outputs"]) == 1
                and row["outputs"][0][1:3] == [mesh["patches"], "0+1"]
                and 0 < traffic["console_owned_particles"] < particles
                and traffic["remote_particle_steps"] > 0, name, "mixed checkpoint")
        if name == "cosmology_3d":
            require(all(traffic["lpt_"+key] > 0 for key in
                        ("remote_particles", "remote_cells", "deposit_bytes", "deposit_packets")),
                    name, "2LPT")
    else:
        require(row["comparison"] == "exact diagnostics", name, "gas diagnostics")
        fields = dict(w.split("=", 1) for line in row["diagnostics"]
                      for w in line.split() if "=" in w)
        require(fields["gravity"] == "periodic" and int(fields["poisson_width"]) == width
                and fields["steps"] == "1" and 0 <= float(fields["residual"]) < 1.e-10
                and math.isfinite(float(fields["density_l1"])), name, "field")
    return [name, base, cells, 2*base, width, traffic["poisson_cells"],
            traffic["remote_poisson_cells"], traffic["poisson_bytes"], traffic["poisson_buffers"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", nargs="+", type=Path,
                        help="A1 results.json or JSONL files from check_amr_coverage.py")
    args = parser.parse_args()
    rows = {}
    for path in args.evidence:
        if path.suffix == ".json":
            data = json.loads(path.read_text())["cases"].values()
        else:
            data = (json.loads(line) for line in path.read_text().splitlines() if line.strip())
        for row in data:
            name = row.get("problem")
            if name in CASES and row["result"] != "unavailable":
                require(name not in rows, name, "duplicate control")
                rows[name] = row
    manifest = json.loads((HERE.parent / "amr_coverage.json").read_text())["cases"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("problem", "base_width", "leaves", "finest_width", "field_width",
                     "poisson_cells", "remote_poisson_cells", "poisson_bytes", "poisson_buffers"))
    for name in CASES:
        writer.writerow(inspect(name, rows[name], manifest[name]))


if __name__ == "__main__":
    main()
