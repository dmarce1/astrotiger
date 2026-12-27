"""Bundle the raw comparison, controls, and readers for an offline audit."""
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

here = Path(__file__).resolve().parent
root = here.parents[4]
output = "sedov_density_only.zip"
with ZipFile(output, "w", compression=ZIP_DEFLATED) as arc:
    for folder, names in [
        (here, ["build.py", "run.sh", "analyze_density.py", "plot.py", "README.md"]),
        (here.parent, ["summary.csv", "steps.csv", "profiles.csv"]),
        (here.parents[1], ["comparison.py"]),
        (here.parents[2], ["analyze.py"]),
        (root, ["compare.py"]),
    ]:
        for name in names:
            path = folder / name
            arc.write(path, Path("analysis") / path.relative_to(root))
    for label in ("density_only", "bisection"):
        folder = Path("..") / label
        for case in ("carbon_saha_hll", "carbon_saha_hllc"):
            for name in ("run.log", "initial.csv", "final.csv"):
                arc.write(folder / case / name, Path(label) / case / name)
        hashes = (folder / "build.log").read_text().splitlines()
        arc.writestr(label + "/build.log", "".join(
            f"{digest}  {Path(file).name}\n" for digest, file in (line.split() for line in hashes)))
    for item in ("summary.csv", "profiles.csv", "hll_steps.csv", "hllc_steps.csv",
                 "differences.csv", "comparison.png"):
        arc.write(item, "density_only/" + item)
    arc.writestr("README.txt", """To recheck both controls and both trials, run from the extracted folder
with Python 3.10+, NumPy and Matplotlib installed.

cd density_only
python3 ../analysis/positivity/ionization/no_coulomb/bisection/density_only/analyze_density.py
python3 ../analysis/positivity/ionization/no_coulomb/bisection/density_only/plot.py

See the README.md beside these scripts for the numerical setup.
The two build manifests retain the hashes and omit machine-specific paths.
""")
with ZipFile(output) as arc:
    assert arc.testzip() is None
    print("Verified", len(arc.namelist()), "files")
