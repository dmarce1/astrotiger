"""Match degree-12 horizon outlines against the binary_inspiral angular study."""
import csv
import math


def horizon_note(path, n, samples):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or any(int(row["n"]) != n for row in rows):
        raise ValueError(f"Wrong N{n} horizon study")
    accepted = [row for row in rows if row["accepted"] == "1"]
    ref = [row for row in accepted if row["degree"] == "12" and row["mode"] == "dense"]
    ref.sort(key=lambda row: float(row["t"]))
    # The independent dense study uses the shared 0.06125 schedule near
    # onset. N112 and N128 movies also sample between these observations.
    shared = samples
    if n >= 112:
        shared = [s for s in samples if abs(s[0] / .06125 - round(s[0] / .06125)) < 1.e-9]
    if not ref or len(ref) != len(shared):
        raise ValueError("Common horizon counts disagree")
    for row, sample in zip(ref, shared, strict=True):
        if any(not math.isclose(float(row[key]), value, rel_tol=1.e-8, abs_tol=1.e-10)
               for key, value in zip(("t", "area", "scaled_expansion"), sample, strict=True)):
            raise ValueError(f"Horizon mismatch at t = {row['t']}")
    times = [float(row["t"]) for row in accepted
             if row["degree"] == "14" and row["mode"] == "continued"]
    if not times:
        raise ValueError("No degree-14 continuation")
    t, first, _ = samples[0]
    last = samples[-1][1]
    if n >= 112:
        print("Matched independent degree-12 dense samples", len(shared))
        return (f"The mint curves show apparent horizons in this slice. The degree-12 "
                f"search first resolves a common surface at t = {t:.8f} on these frames. "
                f"Its area rises from {first:.2f} to {last:.2f} by t = 23.52. "
                f"A degree-14 fit on the shared sampling first resolves it at "
                f"t = {min(times):.7g}. Detection depends on angular resolution and "
                "sampling. An unmarked frame means the search was inconclusive. "
                "The graph shows local curvature from t = 15.68.")
    return (f"The mint outlines use a degree-12 horizon search. It first finds a common "
            f"surface at t = {t:.7g}. A degree-14 search first finds it at t = {min(times):.7g}. "
            f"The degree-12 area goes from {first:.2f} to {last:.2f} by t = 23.52. "
            "These times depend on the fit and saved samples. The graph shows local "
            "curvature from t = 15.68 onward.")
