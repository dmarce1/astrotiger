"""End-to-end checks. No solver or observer code used as the projection oracle."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import physical_constants as pc

observe, pencil = sys.argv[1:]
c = pc.SPEED_OF_LIGHT
header = ("schema,frame,t_s,phase_cycles,x_cm,y_cm,z_cm,nx,ny,nz,e1x,e1y,e1z,"
          "nu_hz,dnu_hz,I_erg,Q_erg,U_erg,V_erg,normalization,escape,provenance")


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def near(x, y, scale=1.):
    check(math.isclose(float(x), float(y), rel_tol=3.e-11, abs_tol=1.e-12 * scale), (x, y))


def packet(r=(0, 2, 0), n=(1, 0, 0), axis=(0, 0, 1), t=.125, hz=9, width=0,
           stokes=(1, 1, 0, 0), frame="local_static", radio=False, escape=None, source="fixture"):
    return ["radio_v1" if radio else "gamma_v1", frame, t, t % 1, *r, *n, *axis,
            hz, width, *stokes, "patch_energy" if radio else "packet_energy",
            escape or ("control" if radio else "prescribed"), source]


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(rows, view=90, args=None, approval=None, fail=None):
    path = work / "in.csv"
    if isinstance(rows, str):
        path.write_text(rows)
    else:
        with path.open("w") as f:
            print(header, file=f)
            csv.writer(f).writerows(rows)
    out = work / ("case" + str(len(list(work.iterdir()))))
    params = args or [1, 2, 10, 1, view, 4, 8, 2, 1, 100]
    cmd = [observe, path, out, *map(str, params)]
    if approval is not None:
        cmd.append(approval)
    result = subprocess.run(cmd, capture_output=True, text=True)
    if fail:
        check(result.returncode == 1 and fail in result.stderr and not out.exists(), result.stderr)
        return
    check(result.returncode == 0, result.stderr)
    sky, curve, bands, budget = [load(out / (name + ".csv"))
                                 for name in ("sky", "light_curve", "spectrum", "budget")]
    b = budget[0]
    total = float(b["lab_erg"])
    near(b["sky_residual_erg"], 0, total)
    near(b["spectrum_residual_erg"], 0, total)
    near(math.fsum(float(s["energy_erg"]) for s in sky), b["sky_erg"], total)
    near(math.fsum(float(s["energy_erg"]) for s in curve), b["selected_erg"], total)
    flux = math.fsum(float(s["I"]) for s in sky)
    near(flux * (4 * math.pi / params[5]) * params[1] * params[2]**2 / params[6],
         b["sky_erg"], total)
    spectral = math.fsum(float(s["I"]) * (float(s["hi_hz"]) - float(s["lo_hz"])) for s in bands)
    near(spectral * (4 * math.pi / params[5]) * params[1] * params[2]**2 / params[6],
         b["band_erg"], total)
    return sky, curve, bands, b


def geometry():
    # +y azimuth subtracts a quarter turn. A positive path advances the phase.
    a = packet(r=(0, .2*c, 0), n=(0, 1, 0), t=.15)
    b = packet(r=(0, .5*c, 0), n=(0, 1, 0), t=2.45)
    for row in (a, b):
        _, curve, _, _ = run([row])
        near(curve[5]["energy_erg"], 1)  # arrival .70
    # Rotate position, ray, and clock together by 90 degrees.
    rotated = packet(r=(-.2*c, 0, 0), n=(-1, 0, 0), t=.40)
    near(run([rotated])[1][5]["energy_erg"], 1)
    for phase in (0, 1, -1, -.001, 1.001):
        curve = run([packet(t=phase)])[1]
        near(curve[7 if phase == -.001 else 0]["energy_erg"], 1)
    rows = [packet(r=(-2, y, 0)) for y in (0, 1, 1.001)] + [packet(r=(1, 0, 0))]
    _, _, _, b = run(rows)
    near(b["blocked_erg"], 2)
    near(b["selected_erg"], 2)
    for sign in (-1, 1):
        _, curve, _, _ = run([packet(n=(0, 0, sign), axis=(1, 0, 0))], view=90-90*sign)
        near(curve[1]["Q"], 8 / (200 * math.pi))
    print("arrival, wrap, rotation, occultation and poles passed")


def stokes():
    s = 1 / math.sqrt(2)
    plus = packet(axis=(0, -s, s), stokes=(1, .8, 0, -.6))
    row = run([plus])[1][1]
    near(row["pa_deg"], 45)
    near(float(row["U"]) / float(row["I"]), .8)
    near(float(row["V"]) / float(row["I"]), -.6)
    # Orthogonal electric vectors cancel before PA evaluation.
    row = run([packet(), packet(axis=(0, 1, 0))])[1][1]
    near(row["linear_fraction"], 0)
    check(row["pa_deg"] == "", row)
    unknown = packet(axis=("", "", ""), stokes=(1, "", "", ""))
    row = run([packet(), unknown])[1][1]
    near(row["energy_erg"], 2)
    check(all(row[k] == "" for k in ("Q", "U", "V", "linear_fraction", "pa_deg")), row)
    # beta=.6 x, n'=z, a'=(x+y)/sqrt(2). Lab n=(.6,0,.8), a=(.8,1,-.6)/sqrt(2).
    r = (0, -.6*c/math.tau, 0)
    boosted = packet(r=r, n=(0, 0, 1), axis=(s, s, 0), frame="corotating")
    lab = packet(r=r, n=(.6, 0, .8), axis=(.8*s, s, -.6*s), hz=11.25, stokes=(1.25, 1.25, 0, 0))
    for event in (boosted, lab):
        _, curve, bands, b = run([event], view=35)
        near(b["lab_erg"], 1.25)
        near(bands[3]["energy_erg"], 1.25)
        near(curve[1]["Q"], 0)
        near(curve[1]["U"], curve[1]["I"])
        near(curve[1]["pa_deg"], 45)
    print("signed PA, circular sign, depolarization, missing data, boost and lab parity passed")


def input_checks():
    # Top hat [0,20], plus out-of-range lines above and below.
    _, _, bands, b = run([packet(hz=10, width=20), packet(hz=100), packet(hz=.5)])
    near(b["below_erg"], 1.05)
    near(b["above_erg"], 1)
    near(bands[2]["energy_erg"], .45)
    near(bands[3]["energy_erg"], .5)
    for status in ("control", "local_transmission"):
        run([packet(radio=True, width=1, escape=status)], approval="fixture", fail="verified escape")
    # Parser fixture only, no radio prediction. Require both producer and reviewer.
    approved = packet(radio=True, width=1, escape="verified")
    for key in (None, "mismatch"):
        run([approved], approval=key, fail="verified escape")
    near(run([approved], approval="fixture")[3]["selected_erg"], 1)
    run([packet(radio=True, width=1, escape="verified", source="local_patch_test")],
        approval="local_patch_test", fail="verified escape")
    run([packet(), approved], fail="Mixed")
    run([packet(escape="control")], fail="escape")
    run([packet(axis=(1, 0, 0))], fail="basis")
    run([packet(n=(.9, 0, 0))], fail="direction")
    run([packet(stokes=(1, 1, 1, 0))], fail="polarization")
    run([packet(r=(0, 0, 0))], fail="inside")
    run([packet(r=(0, c, 0), frame="corotating")], fail="light cylinder")
    run([packet(frame="already_retarded")], fail="frame")
    run([packet(hz="nan")], fail="numeric")
    wrong = packet()
    wrong[3] = .01
    run([wrong], fail="time and phase")
    run([packet()[:-1]], fail="Short row")
    run([], fail="No outgoing")
    print("spectral coverage, escape gate and negative controls passed")


def pilot(alpha, n):
    src = subprocess.run([pencil, str(alpha), str(n), str(2*n)], capture_output=True, text=True, check=True)
    source = next(csv.DictReader(io.StringIO(src.stderr)))
    sky, curve, bands, b = run(src.stdout, args=[.01, .01, 1.e20, 1.e6, 60, n, 2*n, 8, 1.e21, 3.e21])
    near(source["residual_erg"], 0, float(source["injected_erg"]) * 10)
    near(source["escaped_erg"], b["input_erg"], 1.e-5)
    near(float(source["daughters_erg"]) / float(source["injected_erg"]), 10.5 / 49)
    near(b["selected_erg"], b["band_erg"], 1.e-5)
    check(int(b["rows"]) == 10*n*n, b)
    reference = 38.5 * pc.ELECTRON_REST_ENERGY
    # Compare piecewise-constant map to independent analytic samples within each bin.
    err = []
    a = math.radians(alpha)
    for j, cell in enumerate(sky):
        mu = (2*(j // (2*n)) + 1) / n - 1
        phase = float(cell["phase"])
        measured = float(cell["energy_erg"]) * (2*n*n) / reference
        for z in (mu-.5/n, mu+.5/n):
            for t in (phase-.125/n, phase+.125/n):
                phi = math.tau * (t + 1.2e6 / (.01*c))
                cosine = math.cos(a)*z + math.sin(a)*math.sqrt(1-z*z)*math.cos(phi)
                err.append((measured - (.6 + 1.2*cosine**2))**2)
    if alpha == 0:
        for row in curve:
            near(row["I"], curve[0]["I"], 1.e-44)
    if alpha == 90:
        for j in range(n):
            near(curve[j]["I"], curve[j+n]["I"], 1.e-44)
    rms = math.sqrt(math.fsum(err)/len(err))
    error = abs(float(b["sky_erg"]) / reference - 1)
    print(alpha, n, 2*n, rms, error, source["injected_erg"], source["daughters_erg"],
          b["sky_erg"], source["residual_erg"])
    return rms, error


with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
    work = Path(tmp)
    geometry()
    stokes()
    input_checks()
    print("alpha mu phase RMS relative_energy_error injected daughters sky residual")
    pilot(0, 8)
    pilot(90, 8)
    results = [pilot(60, n) for n in (4, 8, 16, 32)]
    for (e1, a1), (e2, a2) in zip(results, results[1:]):
        check(e2 < .75*e1, (e1, e2))
        near(a1/a2, 4, 1.e4)
