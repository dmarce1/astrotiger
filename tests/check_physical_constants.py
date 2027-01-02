#!/usr/bin/env python3
"""Flag physical constant literals in source and executable configuration."""
from functools import lru_cache
import math
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools import physical_constants as pc

# These paths have specific provenance: the authority, generated bindings,
# published-value assertions, and unmodified upstream reference source.
EXEMPT = {
    "include/physical_constants.hpp",
    "tools/physical_constants.py",
    "third_party/helmholtz/tests/physical_constants.inc",
    "tests/check_physical_constants.cpp",
    "third_party/helmholtz/third_party/timmes/const.dek",
    "third_party/helmholtz/third_party/timmes/helmholtz.f90",
}
TABLES = {"data/bsk24/bsk24_segments.cpp", "src/m34_predict.hpp"}
DATA_PREFIX = ("data/opal/", "data/tops/", "third_party/helmholtz/src/embedded/")
SUFFIX = {
    ".c", ".cc", ".cpp", ".cu", ".cuh", ".f", ".f90", ".h", ".hh", ".hpp",
    ".ipp", ".in", ".dek", ".cmake", ".py", ".sh", ".yml", ".yaml", ".inc",
}
NUMBER = re.compile(
    r"(?<![\w.])(?:\d(?:[\d'_]*\d)?(?:\.[\d'_]*\d|\.)?|\.\d[\d'_]*)"
    r"(?:[eEdD][+-]?\d+)?[fFlL]?(?![\w.])"
)
# Decimal unit conversions used in this tree and commonly copied from tables
# (SI, cgs, km/s, keV, mpc). Compare values, so alternate spellings are covered.
# For ambiguous magnitudes require a name on the source line.
SPECS = (
    ("SPEED_OF_LIGHT", (0, -2, -5), .011, r"light|\bc\s*=|\bcsi\b"),
    ("GRAVITATIONAL_CONSTANT", (0, -1, -3), .012, r"grav|newton|\bg\b"),
    ("PLANCK", (0, -7), .01, r"planck|\bh\b"),
    ("REDUCED_PLANCK", (0, -7), .01, r"hbar|planck"),
    ("BOLTZMANN", (0, -7), .01, r"boltzmann|\bk(?:b|erg)?\b"),
    ("AVOGADRO", (0,), .012, r"avogadro|\bn_?a\b|\bavo\b"),
    ("ATOMIC_MASS", (0, -3), .0017, r"atomic|amu|\bm_u\b"),
    ("ELECTRON_MASS", (0, -3), .002, r"electron|\bme\b"),
    ("PROTON_MASS", (0, -3), .004, r"proton|hydrogen|\bm_?p\b"),
    ("NEUTRON_MASS", (0, -3), .004, r"neutron|\bm_?n\b"),
    ("DEUTERON_MASS", (0, -3), .004, r"deuteron|\bm_?d\b"),
    ("HYDROGEN_RELATIVE_MASS", (0,), 1.e-5, r"protium|hydrogen"),
    ("DEUTERIUM_RELATIVE_MASS", (0,), 1.e-5, r"deuterium|\bm_?d\b"),
    ("HELIUM4_RELATIVE_MASS", (0,), 1.e-7, r"helium.?4|\bhe4\b"),
    ("NEUTRON_RELATIVE_MASS", (0,), 1.e-5, r"neutron|\bm_?n\b"),
    ("ELECTRON_VOLT", (0, -7, 6), .01, r"erg|electron.?volt|\beV\b|mev"),
    ("MOLAR_ENERGY_PER_MEV", (0,), .001, r"molar|mev"),
    ("WAVENUMBER_TO_KELVIN", (0, -2), 1.e-5, r"wavenumber|hc"),
    ("THOMSON_CROSS_SECTION", (0, -4), .01, r"thomson|sigma"),
    ("RADIATION_CONSTANT", (0, -1), .006, r"radiation|\bar\b|\basol\b"),
    ("STEFAN_BOLTZMANN", (0, -3), .006, r"stefan|sigma|\bssol\b"),
    ("SOLAR_MASS", (0, -3), .011, r"sun|solar|msol|msun"),
    ("SOLAR_MASS_PARAMETER", (0, -6), .003, r"sun|solar|gm"),
    ("SOLAR_RADIUS", (0, -2, -5), .01, r"sun|solar|rsol|rsun"),
    ("SOLAR_LUMINOSITY", (0, -7), .025, r"sun|solar|lsol|lsun"),
    ("ASTRONOMICAL_UNIT", (0, -2, -5), .004, r"\bau\b|astronomical"),
    ("PARSEC", (0, 3, 6, -2, 4), .006, r"parsec|\bpc\b|mpc|kpc"),
    ("ELEMENTARY_CHARGE", (0,), .006, r"charge|\bqe\b"),
    ("ELECTRON_REST_ENERGY_KEV", (0, -3), .0015, r"rest|electron"),
    ("ELECTRON_REDUCED_COMPTON_WAVELENGTH", (0, -2), .004, r"compton|lambda"),
    ("CRITICAL_MAGNETIC_FIELD", (0, -4), .006, r"schwinger|gauss|critical|field"),
    ("GAS_CONSTANT", (0, -7, -4), .002, r"\bgas_?constant\b|gasConstant|\bR\b"),
    ("FINE_STRUCTURE", (0,), .003, r"alpha|fine"),
    ("JULIAN_YEAR", (0,), .003, r"year|sec"),
    ("HYDROGEN_IONIZATION", (0, -7), .002, r"ioniz|threshold"),
    ("HELIUM_IONIZATION", (0, -7), .002, r"ioniz|threshold"),
    ("HELIUM_PLUS_IONIZATION", (0, -7), .002, r"ioniz|threshold"),
)
MATCHERS = [
    (name, getattr(pc, name) * 10**shift, tolerance, re.compile(context, re.I))
    for name, shifts, tolerance, context in SPECS for shift in shifts
]


# The eV form is also a common model parameter in tabulated Saha data
# and calibrated Abel rates. Match an explicit energy or heating formula.
HYDROGEN_EV = pc.HYDROGEN_IONIZATION / pc.ELECTRON_VOLT
HEATING = re.compile(r"ionization|ionisation|\b(?:excess|heat)\b|\bthreshold\s*=\s*[\d.]", re.I)


def duplicate(token, line):
    raw = token.rstrip("fFlL").replace("'", "").replace("_", "").lower().replace("d", "e")
    try:
        value = float(raw)
    except ValueError:
        return None
    if not math.isfinite(value) or value <= 0:
        return None
    # Distinctive mantissas catch literal copies even without a descriptive
    # name. Rounded values also match when the quantity name supplies context.
    mantissa = raw.split("e")[0].replace(".", "").lstrip("0").rstrip("0")
    for name, reference, tolerance, context in MATCHERS:
        if abs(value / reference - 1) <= tolerance and (
            context.search(line) or len(mantissa) >= 4 and abs(value / reference - 1) <= min(tolerance, .0001)
        ):
            return name
    if abs(value / HYDROGEN_EV - 1) <= .0002 and (HEATING.search(line) or len(mantissa) >= 9):
        return "HYDROGEN_IONIZATION"
    if len(mantissa) >= 6 and abs(value - pc.PI) < .00001:
        return "PI"
    return None


def scan(path):
    source = (ROOT / path).read_text(errors="replace")
    suffix = Path(path).suffix.lower()
    if suffix in {".f", ".f90", ".dek"}:
        comment = "!"
    elif suffix in {".cmake", ".py", ".sh", ".yml", ".yaml"} or Path(path).name == "CMakeLists.txt":
        comment = "#"
    else:
        comment = "//"
        # Preserve line numbers and keep multiplication or negation at
        # the start of an expression, including after a block comment.
        source = re.sub(r"/\*.*?\*/", lambda m: " " + "\n" * m[0].count("\n"), source, flags=re.S)
    for index, line in enumerate(source.splitlines(), 1):
        if suffix in {".f", ".dek"} and line.startswith(("*", "c", "C")):
            continue
        line = line.split(comment, 1)[0]
        for match in NUMBER.finditer(line):
            token = match[0]
            if name := duplicate(token, line):
                yield f"{path}:{index}: {token} resembles {name}; use PhysicalConstants or its generated binding"


def source_paths():
    # CMake identifies a build tree by CMakeCache.txt. Skip generated files
    # only below the source root, and always check tracked files there.
    @lru_cache(maxsize=None)
    def in_build_tree(directory):
        if directory == ROOT:
            return False
        return (directory / "CMakeCache.txt").is_file() or in_build_tree(directory.parent)

    entries = subprocess.check_output(
        ["git", "ls-files", "-zt", "--cached", "--others", "--exclude-standard"], cwd=ROOT
    )
    for entry in os.fsdecode(entries).split("\0"):
        if not entry:
            continue
        path = entry[2:]
        if entry.startswith("? ") and in_build_tree((ROOT / path).parent):
            continue
        yield path


def main():
    failures = [
        result
        for path in sorted(set(source_paths()))
        if path not in EXEMPT and path not in TABLES
        and not (path.startswith(DATA_PREFIX) and Path(path).suffix in {".inc", ".cpp"})
        and (Path(path).suffix in SUFFIX or Path(path).name == "CMakeLists.txt")
        and (ROOT / path).is_file() and not (ROOT / path).is_symlink()
        for result in scan(path)
    ]
    if failures:
        print("\n".join(failures), file=sys.stderr)
        return 1
    print("No duplicated physical constants found")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
