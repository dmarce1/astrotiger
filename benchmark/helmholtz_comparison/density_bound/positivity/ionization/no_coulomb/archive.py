"""Bundle the no-Coulomb raw outputs alongside the analysis and figures."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

src = Path(__file__).resolve().parent
with ZipFile("no_coulomb.zip", "w", compression=ZIP_DEFLATED) as archive:
    for item in ("build.sh", "carbon.cpp", "comparison.py", "plots.py", "archive.py"):
        archive.write(src / item, item)
    for item in ("build.log", "probe.txt", "summary.csv", "profiles.csv", "steps.csv",
                 "differences.csv", "density.png", "symmetry.png"):
        archive.write(item)
    for solver in ("hll", "hllc"):
        directory = Path("carbon_saha_" + solver)
        for item in ("run.log", "initial.csv", "final.csv"):
            archive.write(directory / item)
with ZipFile("no_coulomb.zip") as archive:
    assert archive.testzip() is None
    print("Verified", len(archive.namelist()), "files")
