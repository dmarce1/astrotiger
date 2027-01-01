"""Create a private observer around the current synchronized Euler-Poisson stages."""
from pathlib import Path
import sys

src, target = map(Path, sys.argv[1:])
if target.suffix != ".inc" or src.name != "self_gravity_run.cpp":
    raise ValueError("Expected Euler-Poisson source and a scratch include file")
text = src.read_text()
hooks = [
    ("    struct Evolution {", '#include "binary_leaves.ipp"\n\n'),
    ("        Run const& run;", "        Composite leaves;\n"),
    ("            field(dest);", "            leaves.restrictToLeaves(dest);\n"),
    ("                for (auto const& item : escaping)", "                leaves.averagePotential(phi);\n"),
    ("            for (auto& w : dest) {", "            leaves.restrictToLeaves(dest);\n"),
    ("            Integrated const start = measureAndTrack(0, end);",
     "            if (binary) {\n"
     "                leaves.adapt(mesh, u, 0);\n"
     "                if (!leaves.coarse.empty()) field(u);\n"
     "            }\n"
     "            int sample = 0;\n"),
    ("                current = steps ? measureAndTrack(time, end) : start;",
     "                if (binary && steps && steps % 4 == 0 && time < end) {\n"
     "                    leaves.adapt(mesh, u, steps);\n"
     "                    field(u);\n"
     "                }\n"),
    ("                total.rotation += dv * cell[3] * frame.centrifugal(x);",
     "            });\n"
     "            if (!leaves.coarse.empty() && change.delta != 0) {\n"
     "                leaves.restrictToLeaves(u);\n"
     "                double projected = 0;\n"
     "                mesh.each([&](std::size_t p, int i, int j, int k) {\n"
     "                    Vec x = mesh.point(i, j, k);\n"
     "                    x[0] -= frame.axis;\n"
     "                    projected += components::crossZ(x, inertialMomentum(u[p], x, dv*u[p][3]));\n"
     "                });\n"
     "                leaves.rotationError += std::abs(projected-total.gridAngular);\n"
     "                total.gridAngular = projected;\n"
     "            }\n"
     "            mesh.each([&](std::size_t p, int i, int j, int k) {\n"
     "                auto const x = mesh.point(i, j, k);\n"
     "                auto const &cell = u[p];\n"),
    ("                maxEnergy = std::max(maxEnergy, std::abs(defect));",
     "                if (sample <= frames && time >= (sample == frames ? end : end * sample / frames))\n"
     "                    leaves.save(*this, start, current, steps, time / period, defect, sample++);\n"),
    ("                Budget const saved = budget;",
     "                if (sample <= frames) dt = std::min(dt, (sample == frames ? end : end * sample / frames) - time);\n"),
]
for anchor, insert in hooks:
    if text.count(anchor) != 1:
        raise ValueError(f"Expected one insertion point for {anchor}")
    text = text.replace(anchor, insert + anchor)
target.write_text(text)
