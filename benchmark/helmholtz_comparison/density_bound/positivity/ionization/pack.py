from pathlib import Path
import zipfile

with zipfile.ZipFile("carbon_sedov.zip", "w", compression=zipfile.ZIP_DEFLATED) as archive:
    for f in ["density.png", "symmetry.png", "fields.png", "summary.csv", "differences.csv", "steps.csv",
              "profiles.csv", "build.py", "build.log", "run.sh"]:
        archive.write(f)
    for name in ["analyze.py", "figures.py", "pack.py"]:
        archive.write(Path(__file__).with_name(name), name)
    for solver in ("hll", "hllc"):
        for model in ("full", "saha"):
            name = "carbon_" + model + "_" + solver
            directory = Path(name)
            if not directory.exists():
                assert model == "full"
                directory = Path("../positivity", solver)
            for f in ["run.log", "initial.csv", "final.csv"]:
                archive.write(directory / f, name + "/" + f)
with zipfile.ZipFile("carbon_sedov.zip") as archive:
    assert archive.testzip() is None
    print(len(archive.namelist()), "verified files")
