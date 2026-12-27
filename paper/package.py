"""Package the manuscript and just the inputs needed to repeat its reductions."""
import argparse
from hashlib import sha256
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZIP_DEFLATED, ZipFile

from collect import CATALOG


def add_files(bundle, root, prefix, *patterns):
    files = set()
    for pattern in patterns:
        matches = list(root.glob(pattern))
        if not matches:
            raise FileNotFoundError(root / pattern)
        files.update(matches)
    for path in sorted(files):
        bundle.write(path, f"{prefix}/{path.relative_to(root).as_posix()}")


# Unmodified AASTeX 7.0.2 class and AAS v7 (2025) bibliography style.
AAS_FILES = {
    "aastex702.cls": "0ee51ff72a4d0b608a1885e87cddad4bcb41efacb852889de97637671c74d8ad",
    "aasjournalv7.bst": "ac5d72dbf3ecb36cd6c651fb514935ccd32f1365bb91085bbfb4de941ebc99a8",
}


def journal_files(paper, aastex_dir):
    # Use local support files in an extracted archive, or the published ZIP
    # when working from Git. An explicit directory supports a clean bootstrap.
    if aastex_dir is None and not all((paper / name).is_file() for name in AAS_FILES):
        with ZipFile(paper / "octoII-source.zip") as bundle:
            files = {name: bundle.read(f"paper/{name}") for name in AAS_FILES}
    else:
        files = {name: ((aastex_dir or paper) / name).read_bytes() for name in AAS_FILES}
    for name, content in files.items():
        if sha256(content).hexdigest() != AAS_FILES[name]:
            raise ValueError(f"Unexpected AAS support file: {name}")
    return files


def package(run, destination, aastex_dir=None):
    paper = Path(__file__).resolve().parent
    for name in (paper / "data").glob("*.csv"):
        if (run / "data" / name.name).read_bytes() != name.read_bytes():
            raise ValueError(f"Regenerated table differs from {name.name}")
    tests = ET.parse(run / "tests.xml").getroot()
    for case in tests.findall("testcase"):
        if case.get("name") in CATALOG:
            continue
        for node in case.findall("system-out"):
            case.remove(node)
    beams = ET.parse(run / "measurements/beams.xml").getroot()
    for case in beams.iter("testcase"):
        if "file" in case.attrib:
            case.set("file", Path(case.get("file")).name)
    support = journal_files(paper, aastex_dir)
    with ZipFile(destination, "x", compression=ZIP_DEFLATED) as bundle:
        for name, content in support.items():
            bundle.writestr(f"paper/{name}", content)
        add_files(bundle, paper, "paper", "README.md", "citation_audit.md", "equation_audit.md", "methods.csv", "*.tex", "*.bib", "*.py", "*.sh",
                  "*.cpp", "controls/wave/*", "controls/*.csv", "controls/*.py", "controls/*.cpp", "controls/*.sh",
                  "alfven/*.cpp", "alfven/CMakeLists.txt", "data/*.csv", "studies/*/*.csv", "studies/update/*.py", "figures/*.pdf")
        bundle.writestr("records/tests.xml", ET.tostring(tests))
        bundle.writestr("records/measurements/beams.xml", ET.tostring(beams))
        add_files(bundle, run / "measurements", "records/measurements",
                  "multigroup.log", "adaptive.log", "rotation.csv", "radial.csv", "sod_amr/hll*_*.csv",
                  "gravity.log", "magnetic.log", "targets.log", "patches.log",
                  "ensman/*/console.log", "exchange/*/radiation_m*.csv", "sod/hll*_*.csv",
                  "amr.csv", "leaves.csv", "restart.csv", "mixed_contact.csv", "alfven.csv",
                  "mms_hydro.csv", "mms_radiation.csv", "mms_coupled.csv")
        bench = run / "src/benchmark"
        add_files(bundle, bench, "records/src/benchmark",
                  "srhd_sod/mesh_comparison/*_ratio.csv",
                  "srhd_sod/mesh_comparison/*/timings.csv", "srhd_sod/mesh_comparison/*/errors.csv",
                  "srhd_sod/amr_results/errors.csv", "srhd_sod/amr_results/timings.csv",
                  "helmholtz_comparison/density_bound/results/summary.csv",
                  "helmholtz_comparison/density_bound/results/profiles.csv",
                  "srhd_sod/compare.py", "srhd_sod/results/errors.csv", "srhd_sod/results/timings.csv",
                  "helmholtz_comparison/results/summary.csv", "helmholtz_comparison/results/sod_errors.csv",
                  "ensman_convergence/comparison.csv", "ensman_convergence/runs.csv",
                  "ensman_convergence/cache_validation.csv", "ensman_convergence/flux.csv",
                  "ensman_convergence/surface.csv")
        add_files(bundle, bench / "results", "records/src/benchmark/results",
                  "nodal_gravity_smoother_summary_sagan.csv", "nodal_gravity_surface_summary_sagan.csv",
                  "nodal_hermite_spectrum*.csv", "bow_shock_directional*.csv",
                  "nodal_hermite_odd*.csv", "nodal_hermite_projection*.csv",
                  "bow_shock_bounds.csv", "bow_shock_bounds_l1.csv", "bow_shock_bounds_seeds.csv",
                  "bow_shock_adaptive.csv", "bow_shock_adaptive_49.csv", "bow_shock_adaptive_seed.csv",
                  "bow_shock_adaptive_l1.csv", "bow_shock_primitive.csv", "bow_shock_primitive_l1.csv",
                  "bow_shock_primitive_seeds.csv", "bow_shock_damping_history.csv",
                  "bow_shock_damping_replay.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="complete run directory made by reproduce.sh")
    parser.add_argument("destination", type=Path, help="new ZIP file")
    parser.add_argument("--aastex-dir", type=Path, help="directory with the AASTeX 7.0.2 class and AAS v7 (2025) bibliography style")
    args = parser.parse_args()
    package(args.run, args.destination, args.aastex_dir)
