"""Bundle the two safeguarded outputs and the data needed to audit them."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

src = Path(__file__).resolve().parent
with ZipFile("sedov_bisection.zip", "w", compression=ZIP_DEFLATED) as archive:
    for item in ("build.sh", "inversion.patch", "check.cpp", "analyze_guard.py", "plots.py", "archive.py"):
        archive.write(src / item, item)
    for item in ("build.log", "summary.csv", "profiles.csv", "steps.csv", "differences.csv", "comparison.png"):
        archive.write(item)
    for solver in ("hll", "hllc"):
        directory = Path("carbon_saha_" + solver)
        for item in ("run.log", "initial.csv", "final.csv"):
            archive.write(directory / item)
with ZipFile("sedov_bisection.zip") as archive:
    assert archive.testzip() is None
    print("Verified", len(archive.namelist()), "files")
