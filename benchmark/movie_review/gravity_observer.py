"""Generate a temporary Euler–Poisson source include with an accepted-step observer."""
import argparse
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("source", type=Path, help="src/self_gravity_run.cpp")
parser.add_argument("output", type=Path, help="scratch/self_gravity_frames.inc")
args = parser.parse_args()
if args.output.suffix != ".inc":
    parser.error("Use a private .inc file for the generated copy")
text = args.source.read_text()
hooks = [
    ("    Profile radialReference(int n, int bins, double target) {",
     "    void radialFrame(Grid const &, double, double);\n\n"),
    ("        for (double time = 0; time < target;) {",
     "        if (bins == n) radialFrame(u, 0, target);\n"),
    ("        }\n\n        Profile profile(bins);",
     "            if (bins == n) radialFrame(u, time, target);\n"),

    ("    struct Evolution {",
     "    void gravityFrame(auto const &, auto const &, auto const &, int, double, double);\n\n"),
    ("                maxEnergy = std::max(maxEnergy, std::abs(defect));",
     "                if (!control)\n"
     "                    gravityFrame(*this, start, current, steps, time / period, defect);\n"),
]
for anchor, insert in hooks:
    if text.count(anchor) != 1:
        raise ValueError(f"Expected one Euler–Poisson insertion point at {anchor!r}")
    text = text.replace(anchor, insert + anchor)
args.output.write_text(text)
