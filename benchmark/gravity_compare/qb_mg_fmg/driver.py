"""Reuse the analytic inputs, force timings and HPX placement checks from qb_multigrid."""
from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text()
start = source.index("    void run([[maybe_unused]]")
end = source.index("\n};", start)
source = source[:start] + """    void run(int) const {
        int const order = setting("MG_ORDER");
        auto const test = [&](char const *name, bool prefix, bool nested) {
            if (!dist::rank()) {
                setenv("OCTOII_POISSON_NORM", prefix ? "prefix" : "full", 1);
                setenv("OCTOII_POISSON_START", nested ? "fmg" : "zero", 1);
            }
            multigrid(16, name, "tree", "spaced", "paired", periodic ? "fine" : "one");
        };
        // Discard the first solver in both processes. Its timing was
        // systematically different in the original worker profile.
        test("warmup", false, false);
        if (!order) {
            test("original", false, false);
            return;
        }
        auto const fft = [&] {
            measure<gravity::DistributedFft>("fft4", 0,
                periodic ? Boundary::periodic : Boundary::multipole, 3, 4);
        };
        if (order == 1) {
            test("halo", false, false);
            test("prefix", true, false);
            test("fmg", true, true);
            fft();
        } else {
            fft();
            test("fmg", true, true);
            test("prefix", true, false);
            test("halo", false, false);
        }
    }""" + source[end:]
needle = "void benchmark() {"
source = source.replace(needle, '''#include "checks.hpp"

void benchmark() {
    if (setting("MG_CHECK")) {
        checkSolvers();
        return;
    }''')
Path(sys.argv[2]).write_text(source)
