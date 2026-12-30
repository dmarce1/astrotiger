"""Specialize copies of the frozen radial benchmark. Never edit live solver headers."""

import argparse
import hashlib
from pathlib import Path


def checked(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Wrong frozen source: {path}")
    return data.decode()


def replace(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected a single occurrence of {old!r}")
    return text.replace(old, new)


# Only the two-wet-state HLLC path uses this block. Vacuum fans, the DG
# volume terms and explicit surface penalties are outside this function.
BLEND = """        if constexpr (riemannSolver == RiemannSolver::hllc) {
            if (radial_test::weight != 1.) {
                for (int i = 0; i < kFields; ++i) {
                    T const mean = kHalf * (fL[i] + fR[i]);
                    F[i] = radial_test::weight == 0. ? mean :
                        mean + radial_test::weight * (F[i] - mean);
                }
            }
        }
"""

# Protect the dilute edge in the second experiment. Density is one at
# the SCF center. Retain the original flux bitwise below the threshold.
INTERIOR = """        if constexpr (riemannSolver == RiemannSolver::hllc) {
            if (radial_test::weight != 1.) {
                T const r = min(uL.getDensity(), uR.getDensity());
                T const ramp = min(T(kOne), max(T(kZero), r * T(1000.) - T(kOne)));
                T const w = T(kOne) - ramp * (kOne - radial_test::weight);
                for (int i = 0; i < kFields; ++i) {
                    T const mean = kHalf * (fL[i] + fR[i]);
                    T changed = mean + w * (F[i] - mean);
                    where(w == kZero, changed) = mean;
                    where(w < kOne, F[i]) = changed;
                }
            }
        }
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path, help="Directory containing the original benchmark")
    parser.add_argument("include", type=Path, help="Pinned old or mixed include directory")
    parser.add_argument("method", choices=("old", "mixed"))
    parser.add_argument("out", type=Path, help="New private scratch directory")
    parser.add_argument("--interior", action="store_true")
    args = parser.parse_args()
    root, out = args.benchmark, args.out
    out.mkdir(parents=True, exist_ok=False)
    radial = checked(root / "nodal_hermite_radial.cpp",
                     "11476f7a029e3e5e86201b65cbff4adc2a7e420b8f1b4396e73c9f82e6468d9e")
    start, sep, _ = radial.partition("int main(int argc, char **argv) try {")
    if not sep:
        raise ValueError("No radial trajectory helper")
    (out / "trajectory.hpp").write_text(start)
    pool = checked(root / "nodal_hermite_long.hpp",
                   "7898dce4797285613c34d5f9c9804da37a6cf4c4ac29117f636876dcb93b6f26")
    pool = replace(pool, "side = 16, n = 32, width = 16,",
                   "side = STAR_SIDE, n = std::bit_ceil(2u * side), "
                   "width = 4 + 2 * std::min(6, n / 4),")
    pool = replace(pool, "block / 256, block / 16 % 16, block % 16,",
                   "block / (side * side), block / side % side, block % side,")
    pool = replace(pool, "gravity::Solver>(n, 10.,", "gravity::Solver>(n, 10. * n / (2 * side),")
    pool = replace(pool, "Long run requires the 16 cubed jet3 setup", "Incorrect jet3 geometry")
    (out / "nodal_hermite_long.hpp").write_text(pool)

    # Quoted includes must find the overlay even when nested in other
    # headers. Extract the pinned directory into a private copy first.
    manifest = Path(__file__).with_name("inputs.txt")
    for line in manifest.read_text().splitlines():
        method, name, digest = line.split()
        if method not in ("both", args.method):
            continue
        target = out / name
        target.parent.mkdir(parents=True, exist_ok=True)
        source = checked(args.include / name, digest)
        if name == "euler_state.hpp":
            marker = "        return F;\n    }\n    bool sanityCheck() const"
            source = replace(source, marker, (INTERIOR if args.interior else BLEND) + marker)
        target.write_text(source)
    (out / "projection.hpp").write_text(
        ("#define RADIAL_INTERIOR 1\n" if args.interior else "") +
        f'inline constexpr char projection[] = "{args.method}";\n')


if __name__ == "__main__":
    main()
