"""Compare gray and multigroup slab profiles, including an independent M1 residual."""

import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import physical_constants as pc


def profile(driver, directory, rank, *options, final_time=0.025):
    problem = f"radiation_m{rank}"
    result = subprocess.run(
        [driver, "--hpx:use-process-mask", "--hpx:threads=1", "--run.problem=" + problem,
         f"--run.finalTime={final_time}", "--radiation.clightRsla=2", *options],
        cwd=directory, env={**os.environ, "APEX_DISABLE": "1"}, check=True, text=True,
        stdout=subprocess.PIPE,
    )
    with (directory / (problem + ".csv")).open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    if len(rows) != 64 or not all(math.isfinite(v) for row in rows for v in row.values()):
        raise ValueError(result.stdout)
    return rows


def m1_residual(rows):
    # One HLL step from H = 0, P = E/3. At chi dx = 40/64 the wave
    # speeds are +/-1/sqrt(3) and the jump attenuation is unity.
    initial = [1e-4 * (1 + 0.25 * math.cos(2 * math.pi * r["x"])) for r in rows]
    cdt = 0.025 / 2
    courant = cdt * len(rows)
    residual = 0
    for i, row in enumerate(rows):
        left, center, right = initial[i-1], initial[i], initial[(i+1) % len(rows)]
        e0 = center + courant * (left - 2 * center + right) / (2 * math.sqrt(3))
        h0 = courant * (left - right) / 6
        e, h, v = row["E"], row["F"], row["gas_momentum"]
        emission = 1e-4 * ((row["gas_energy"] - v*v/2) / 0.01)**4
        w = (2*e + math.sqrt(4*e*e - 3*h*h)) / 3
        t = 1 - v*h/w
        shift = (1 + v*v) * t * (v*h - w*v*v)
        power = 10 * (e - emission - v*h - shift) + 40 * shift
        step = cdt * (1 + v*v/2)
        force = 40 * t * (h - w*v) + power*v
        residual = max(residual, abs(e-e0 + step*power), abs(h-h0 + step*force))
    return residual


def check(driver, directory, rank):
    gray = profile(driver, directory, rank)
    one = profile(driver, directory, rank, "--radiation.absorption=10")
    difference = max(abs(x[k] - y[k]) for x, y in zip(gray, one) for k in gray[0])
    # The gray M1 solver accepts a relative nonlinear residual of 1e-9.
    if rank == 1:
        old, new = m1_residual(gray), m1_residual(one)
        print(f"M1 max backward Euler residual, gray {old:.6g}, one band {new:.6g}")
        if old > 1.25e-13 or new > 2e-17:
            raise ValueError("M1 transport and exchange residual")
    if difference > (2.5e-13 if rank == 1 else 2e-14):
        raise ValueError(f"M{rank} one-band discrepancy {difference}")

    config = directory / "groups.ini"
    config.write_text("[radiation]\ngroupEdges=2,5\nabsorption=0,10,40\nscattering=0,3,0\n"
                      "redistribution=none\n")
    multi = profile(driver, directory, rank, "--grid.order=3", "--run.configFile=" + str(config))
    free = profile(driver, directory, rank, "--grid.order=3", "--run.configFile=" + str(config),
                   "--radiation.absorption=0", "--radiation.scattering=0")
    moments = ["E", "F", "Pxx"]
    if rank == 3:
        moments.append("Qxxx")
    for row, control in zip(multi, free):
        for f in moments:
            if abs(sum(row[f"{f}_g{g}"] for g in range(3)) - row[f]) > 1e-17:
                raise ValueError(f"M{rank} inconsistent {f} sum")
            if abs(row[f + "_g0"] - control[f + "_g0"]) > 1e-16:
                raise ValueError(f"M{rank} transparent group changed")
        if any(row[f"E_g{g}"] <= abs(row[f"F_g{g}"]) for g in range(3)):
            raise ValueError(f"M{rank} nonphysical flux")
    response = max(abs(x["E_g2"] - y["E_g2"]) for x, y in zip(multi, free))
    if response <= 1e-7:
        raise ValueError(f"M{rank} absorbing group did not respond")
    energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in multi) / len(multi)
    momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in multi) / len(multi)
    if abs(energy - 0.01025) > 1e-15 or abs(momentum - 0.01) > 1e-15:
        raise ValueError(f"M{rank} energy or momentum drift")
    print(f"M{rank} max one-band difference {difference:.6g}, high-band response {response:.6g}, "
          f"energy {energy:.16g}, momentum {momentum:.16g}")


def check_redistribution(driver, directory, rank):
    # With a uniform scattering coefficient and a smooth Planck spectrum
    # the first band loses longitudinal flux for a positive gas velocity.
    # Independent-band scattering preserves the initial spectral fractions.
    config = directory / "scattering.ini"
    config.write_text("[radiation]\ngroupEdges=3\nabsorption=0\nscattering=30\n"
                      "redistribution=none\n")
    args = ("--grid.order=3", "--run.configFile=" + str(config))
    legacy = profile(driver, directory, rank, *args)
    shifted = profile(driver, directory, rank, *args, "--radiation.redistribution=doppler")
    fraction = 0.39301544027341906
    def mean(rows, fn):
        return math.fsum(map(fn, rows)) / len(rows)

    def shift(row):
        return row["F_g0"] - fraction * row["F"]

    delta = mean(shifted, shift)
    if abs(mean(legacy, shift)) > 1e-16 or delta >= -1e-9:
        raise ValueError(f"M{rank} Doppler shift {delta}")
    for rows in (legacy, shifted):
        energy = mean(rows, lambda r: r["gas_energy"] + 2 * (r["E_g0"] + r["E_g1"]))
        momentum = mean(rows, lambda r: r["gas_momentum"] + 2 * (r["F_g0"] + r["F_g1"]))
        if abs(energy - 0.01025) > 1e-15 or abs(momentum - 0.01) > 1e-15:
            raise ValueError(f"M{rank} scattering energy or momentum drift")
    print(f"M{rank} lower-band flux shift {delta:.6g}")


def check_compton(driver, directory, rank, mode, temperature):
    # The initial spectrum is a spatially modulated Planck function. Compare
    # against elastic scattering at exactly the same temperature and density.
    config = directory / "compton.ini"
    config.write_text("[radiation]\ngroupEdges=1,2,4,8\nabsorption=0\nscattering=30\n"
                      f"compton={mode}\ngasTemperature={temperature}\n")
    args = ("--grid.order=3", "--run.configFile=" + str(config))
    thermal = profile(driver, directory, rank, *args)
    elastic = profile(driver, directory, rank, *args, "--radiation.compton=false")

    def totals(rows):
        result = []
        for field, material in (("E", "gas_energy"), ("F", "gas_momentum")):
            total = 0
            for r in rows:
                value = math.fsum(r[f"{field}_g{g}"] for g in range(5))
                if abs(value - r[field]) > 1e-13 * r["E"]:
                    raise ValueError(f"M{rank} inconsistent Compton {field} sum")
                total += r[material] + 2 * value
            result.append(total)
        return result

    if any(r[f"E_g{g}"] <= abs(r[f"F_g{g}"]) for r in thermal for g in range(5)):
        raise ValueError(f"M{rank} nonphysical Compton flux")
    energy, momentum = totals(thermal)
    ref_energy, ref_momentum = totals(elastic)
    if max(abs(energy / ref_energy - 1), abs(momentum / ref_momentum - 1),
           abs(energy / momentum - 1.025)) > 1e-12:
        raise ValueError(f"M{rank} thermal energy or momentum drift")
    shift = max(abs(x["E_g0"] - y["E_g0"]) / y["E"] for x, y in zip(thermal, elastic))
    if shift <= 1e-8:
        raise ValueError(f"M{rank} thermal scattering did not change the spectrum")
    print(f"M{rank} compton={mode} lower-band change / E {shift:.6g}")


def check_full(driver, directory, rank):
    # Compare the SR gas plus lab radiation with independent conserved
    # initial values. Transparent transport supplies the initial group sums.
    config = directory / "boost.ini"
    config.write_text("[radiation]\ngroupEdges=1,2,4,8\nabsorption=0\nscattering=30\n"
                      "compton=full\ngasBeta=0.8\ngasTemperature=1e9\n")
    rows = profile(driver, directory, rank, "--run.configFile=" + str(config),
                   "--grid.order=2", final_time=0.001)
    free = profile(driver, directory, rank, "--radiation.groupEdges=1,2,4,8",
                   "--radiation.gasTemperature=1e9", "--radiation.absorption=0",
                   "--radiation.scattering=0", "--grid.order=2", final_time=0.001)
    density = math.fsum(r["E"] for r in free) / 1e-4
    w, beta = 5 / 3, .8
    s = w * beta * (1 + 5 / 3 * .01)
    tau = w * (1 + 5 / 3 * .01) - 1 - 2 / 3 * .01 / w
    energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
    momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density

    def photons(data):
        return math.fsum(r[f"E_g{g}"] / x for r in data
                         for g, x in enumerate((.5, 1.5, 3, 6, 10)))

    drift = abs(photons(rows) / photons(free) - 1)
    if max(drift, abs(energy - tau - 2e-4), abs(momentum - s)) > 2e-12:
        raise ValueError(f"M{rank} boosted photon or four-momentum drift")
    if any(abs(r[f"F_g{g}"]) >= r[f"E_g{g}"] for r in rows for g in range(5)):
        raise ValueError(f"M{rank} nonphysical boosted flux")
    if math.fsum(r["F"] for r in rows) <= 0:
        raise ValueError(f"M{rank} missing radiation drag")
    print(f"M{rank} full beta={beta} photon drift {drift:.4g}, E/D {energy:.12g}, S/D {momentum:.12g}")


def check_pairs(driver, directory, rank):
    # Compare a pair-free initial slab with the same run seeded with positrons.
    # h nu/(k_B T_ref) at the representatives cancels the reference temperature
    # in m_e/(2 mu amu) = (gamma-1) * .01 * T_star / (2 T_ref).
    args = ("--radiation.groupEdges=0.5,1,2,4,8", "--radiation.gasTemperature=5e9",
            "--radiation.pairs=true", "--radiation.gasBeta=0.6",
            "--radiation.absorption=0", "--grid.order=2")
    initial = profile(driver, directory, 1, *args[:2], "--radiation.absorption=0",
                      "--radiation.scattering=0", "--grid.order=2", final_time=.0005)
    density = math.fsum(r["E"] for r in initial) / 1e-4
    weight = 2 / (.01 * (2 / 3))   # R=2

    def photon_count(data):
        photons = math.fsum(r[f"E_g{g}"] / x for r in data
                            for g, x in enumerate((.25, .75, 1.5, 3, 6, 10)))
        return weight * photons / density

    # The transparent control has no pair field. Its radiation is the
    # initial spectrum for either seed, up to conservative transport.
    reference = photon_count(initial)
    for seed in (0., .02):
        rows = profile(driver, directory, rank, *args, f"--radiation.pairFraction={seed}",
                       final_time=.0005)
        abundance = math.fsum(r["pair_fraction"] for r in rows) / len(rows)
        drift = abs(photon_count(rows) + abundance - reference - seed)
        if drift > 2e-13 or any(r["pair_fraction"] < 0 for r in rows):
            raise ValueError(f"M{rank} pair and photon count drift {drift}")
        if not (abundance < seed if seed else abundance > 0):
            raise ValueError(f"M{rank} unexpected pair evolution from {seed} to {abundance}")
        if rank == 4:
            for r in rows:
                for f in ("Qxxx", "Rxxxx"):
                    if abs(math.fsum(r[f"{f}_g{g}"] for g in range(6)) - r[f]) > 1e-13*r["E"]:
                        raise ValueError(f"M4 pair profile inconsistent {f} sum")
        print(f"M{rank} pair fraction {seed} -> {abundance:.10g}, count drift {drift:.4g}")


def check_kinetic(driver, directory):
    args = ("--radiation.groupEdges=0.5,1.5,3", "--radiation.gasTemperature=5e9",
            "--radiation.absorption=0", "--grid.order=1")
    free = profile(driver, directory, 1, *args, "--radiation.scattering=0", final_time=.0001)
    density = math.fsum(r["E"] for r in free) / 1e-4
    beta = .3
    w = 1 / math.sqrt(1 - beta**2)
    # Mass of both leptons per unit abundance, using the slab's cgs constants.
    mass = .01 * (2 / 3) * pc.ELECTRON_MASS * pc.SPEED_OF_LIGHT**2 / (pc.BOLTZMANN * 5e9)

    def photons(rows):
        return 2 * math.fsum(r[f"E_g{i}"] / x for r in rows
                             for i, x in enumerate((.25, 1., 2.25, 3.75))) / (.01 * (2/3) * density)

    reference = photons(free)
    for rank in range(1, 5):
        for seed, triple in ((0., False), (.02, False), (.02, True)):
            options = ["--radiation.pairGammas=1,1.5,2,4,8", "--radiation.gasBeta=0.3"]
            if seed:
                options += [f"--radiation.pairFraction={seed}", "--radiation.pairWeights=0,0,1,0,0"]
            if triple:
                options += ["--radiation.threePhoton=true", "--radiation.threePhotonCutoff=.01"]
            rows = profile(driver, directory, rank, *args, *options, final_time=.0001)
            for r in rows:
                if any(r[f"E_g{i}"] <= abs(r[f"F_g{i}"]) for i in range(4)):
                    raise ValueError(f"M{rank} nonphysical photon spectrum")
                bins = [r[f"pair_z{i}"] for i in range(5)]
                if min(bins) < 0 or abs(math.fsum(bins) - r["pair_fraction"]) > 1e-13:
                    raise ValueError(f"M{rank} inconsistent lepton spectrum")
                if (seed and bins[2] >= seed) or (not seed and sum(bins[1:]) <= 0):
                    raise ValueError(f"M{rank} missing kinetic annihilation or injection")
            # Each gamma=2 lepton contributes 2 to energy and 1/2 to pressure.
            h = w * (1 + 5/3 * .01 + 2.5 * mass * seed)
            tau = h - 1 - (2/3 * .01 + .5 * mass * seed) / w
            energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
            momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density
            if max(abs(energy - tau - 2e-4), abs(momentum - h*beta)) > 2e-12:
                raise ValueError(f"M{rank} kinetic four-momentum drift")
            z = math.fsum(r["pair_fraction"] for r in rows) / len(rows)
            surplus = photons(rows) - reference + z - seed
            if (surplus <= 2e-13 if triple else abs(surplus) > 2e-13):
                raise ValueError(f"M{rank} unexpected photon surplus {surplus}")
            print(f"M{rank} kinetic seed={seed} threePhoton={triple} z={z:.10g} surplus={surplus:.5g}")


def check_pair_physics(driver, directory):
    # All channels together, including a Doppler shift opposite to the
    # velocity in check_kinetic. Bound particles carry their mass deficit.
    common = ("--radiation.groupEdges=0.5,1.5", "--radiation.gasTemperature=5e9",
              "--radiation.absorption=0", "--grid.order=1")
    free = profile(driver, directory, 1, *common, "--radiation.scattering=0", final_time=.0001)
    density = math.fsum(r["E"] for r in free) / 1e-4
    beta = -.35
    w = 1 / math.sqrt(1 - beta**2)
    mass = .01 * (2 / 3) * pc.ELECTRON_MASS * pc.SPEED_OF_LIGHT**2 / (pc.BOLTZMANN * 5e9)
    # A gamma=1.25 shell contributes (gamma-1/gamma)/3 = .15 to pressure.
    pressure = (2 / 3) * .01 + mass * .15 * .02
    bound = mass * (1 - pc.FINE_STRUCTURE**2 / 8) * .005
    h = w * (1 + (5 / 3) * .01 + mass * 1.4 * .02 + bound)
    expected = h - 1 - pressure / w + .0002
    for rank in range(1, 5):
        rows = profile(driver, directory, rank, *common, "--radiation.gasBeta=-.35",
                       "--radiation.pairGammas=1,1.25,2.5", "--radiation.pairWeights=0,1,0",
                       "--radiation.pairFraction=.02", "--radiation.positronium=true",
                       "--radiation.paraFraction=.002", "--radiation.orthoFraction=.003",
                       "--radiation.inverseThreePhoton=true", "--radiation.nonthermalCompton=true",
                       final_time=.0001)
        for r in rows:
            bins = [r[f"pair_z{i}"] for i in range(3)]
            if min(bins) <= 0 or abs(math.fsum(bins) - r["pair_fraction"]) > 1e-13:
                raise ValueError(f"M{rank} invalid free lepton counts")
            if not (0 < r["ps_para"] < .002 and r["ps_ortho"] > 0):
                raise ValueError(f"M{rank} invalid positronium decay")
            if any(r[f"E_g{i}"] <= abs(r[f"F_g{i}"]) for i in range(3)):
                raise ValueError(f"M{rank} nonphysical photon spectrum")
        energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
        momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density
        drift = max(abs(energy - expected), abs(momentum - h * beta))
        if drift > 2e-12:
            raise ValueError(f"M{rank} coupled pair four-momentum drift {drift}")
        print(f"M{rank} coupled pair four-momentum drift {drift:.5g}")


def check_excited(driver, directory):
    # The two representatives are 2.59 and 7.76 eV. Only the second can
    # ionize the ground state, while either can break up an excited atom.
    options = ("--radiation.groupEdges=1.5", "--radiation.gasTemperature=40000",
               "--radiation.absorption=0", "--grid.order=1")
    free = profile(driver, directory, 1, *options, "--radiation.scattering=0", final_time=1.e-6)
    density = math.fsum(r["E"] for r in free) / 1.e-4
    mass = .01 * (2 / 3) * pc.ELECTRON_MASS * pc.SPEED_OF_LIGHT**2 / (pc.BOLTZMANN * 40000)
    alpha = pc.FINE_STRUCTURE
    atoms = mass * (1.e-7 * (1 - alpha**2 / 8) + 4.e-7 * (1 - alpha**2 / 32))
    expected = .01 + .0002 + atoms
    for rank in range(1, 5):
        rows = profile(driver, directory, rank, *options, "--radiation.gasBeta=0",
                       "--radiation.excitedPositronium=true", "--radiation.photoionization=true",
                       "--radiation.paraFraction=1e-7", "--radiation.scattering=1e-4",
                       "--radiation.excitedFractions=1e-7,1e-7,1e-7,1e-7", final_time=1.e-6)
        for r in rows:
            if not 0 < r["pair_fraction"] < 5.e-7:
                raise ValueError(f"M{rank} missing photoionization")
            for state in ("2s", "2p"):
                for spin in ("para", "ortho"):
                    if not 0 < r[f"ps_{state}_{spin}"] < 1.e-7:
                        raise ValueError(f"M{rank} invalid {state} {spin} population")
        energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
        momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density
        drift = max(abs(energy - expected), abs(momentum))
        if drift > 2.e-12:
            raise ValueError(f"M{rank} excited-state four-momentum drift {drift}")
        print(f"M{rank} excited-state four-momentum drift {drift:.5g}")

        # Use only n=3 seeds. This exercises the CLI implications, six
        # new DG populations and the relativistic capture/ionization pair.
        rows = profile(driver, directory, rank, *options, "--radiation.gasBeta=0",
                       "--radiation.higherPositronium=true", "--radiation.photoionization=true",
                       "--radiation.relativisticPositronium=true", "--radiation.scattering=1e-4",
                       "--radiation.thirdFractions=1e-7,1e-7,1e-7,1e-7,1e-7,1e-7", final_time=1.e-6)
        for r in rows:
            if not 0 < r["pair_fraction"] < 6.e-7:
                raise ValueError(f"M{rank} missing n=3 ionization")
            for state in ("3s", "3p", "3d"):
                for spin in ("para", "ortho"):
                    if not 0 < r[f"ps_{state}_{spin}"] < 1.e-7:
                        raise ValueError(f"M{rank} invalid {state} {spin} population")
        energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
        momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density
        # Independent central two-body mass roots for n=3, S, P, D.
        # Each orbital has both spin populations, mass is for two leptons.
        third = mass * 1.e-7 * math.fsum((1.9999985207492100, 1.9999985207842224,
                                         1.9999985207912243))
        drift = max(abs(energy - (.0102 + third)), abs(momentum))
        if drift > 2.e-12:
            raise ValueError(f"M{rank} n=3 four-momentum drift {drift}")
        print(f"M{rank} n=3 four-momentum drift {drift:.5g}")


def check_lepton_transport(driver, directory):
    args = ("--radiation.groupEdges=0.5,1.5,3", "--radiation.gasTemperature=5e9",
            "--radiation.absorption=0", "--radiation.gasBeta=0",
            "--radiation.pairGammas=1,2,4,8", "--radiation.pairWeights=0,1,0,0",
            "--radiation.pairFraction=.02", "--radiation.leptonTransport=true",
            "--radiation.leptonFlux=-.6", "--radiation.leptonScattering=.5")
    mass = .01 * (2 / 3) * pc.ELECTRON_MASS * pc.SPEED_OF_LIGHT**2 / (pc.BOLTZMANN * 5e9)
    free = profile(driver, directory, 1, *args, "--grid.order=1",
                   "--radiation.scattering=0", final_time=.0001)
    density = math.fsum(r["E"] for r in free) / 1.e-4
    for rank in range(1, 5):
        for order in (1, 2, 3, 4):
            scatter = 1 if order == 1 else 0
            rows = profile(driver, directory, rank, *args, f"--grid.order={order}",
                           f"--radiation.scattering={scatter}", final_time=.0001)
            for r in rows:
                for k in range(4):
                    h = math.hypot(*(r[f"pair_h{d}{k}"] for d in "xyz"))
                    if not 0 <= h <= (1 + 1.e-12) * r[f"pair_z{k}"] or (k == 0 and h):
                        raise ValueError(f"M{rank} lepton flux outside number cone")
                    for degree, key in enumerate(("pxx", "qxxx", "rxxxx"), 2):
                        name = f"pair_{key}{k}"
                        if (name in r) != (degree <= rank):
                            raise ValueError(f"M{rank} incorrect lepton moment layout")
                        if degree > rank:
                            continue
                        value = r[name]
                        if not abs(value) <= (1 + 1.e-12) * r[f"pair_z{k}"] or (k == 0 and value):
                            raise ValueError(f"M{rank} lepton moment outside support")
                        if not scatter and k == 1:
                            # Isotropic background plus an x-directed pencil, with
                            # a fixed pitch-angle opacity and no photon collisions.
                            equilibrium = 0. if degree % 2 else 1. / (degree + 1)
                            beam = -1. if degree % 2 else 1.
                            expected = .02 * (equilibrium + .6 * (beam - equilibrium) * math.exp(-.00005))
                            if abs(value - expected) > 5.e-11:
                                raise ValueError(f"M{rank} incorrect {name} relaxation")
                if not scatter and abs(r["pair_hx1"] - (-.012 * math.exp(-.00005))) > 5.e-11:
                    raise ValueError(f"M{rank} incorrect lepton scattering")
            if scatter and max(r["pair_z2"] for r in rows) <= min(r["pair_z2"] for r in rows):
                raise ValueError(f"M{rank} missing nonuniform pair production")
            energy = math.fsum(r["gas_energy"] + 2*r["E"] for r in rows) / density
            momentum = math.fsum(r["gas_momentum"] + 2*r["F"] for r in rows) / density
            drift = max(abs(energy - (.0102 + mass * .04)),
                        abs(momentum + mass * math.sqrt(3) * .012))
            if drift > 2.e-12:
                raise ValueError(f"M{rank} lepton transport four-momentum drift {drift}")
            print(f"M{rank} DG{order} lepton transport four-momentum drift {drift:.5g}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        for order in range(1, 4):
            driver = Path(sys.argv[1]).resolve()
            check(driver, Path(tmp), order)
            check_redistribution(driver, Path(tmp), order)
            check_compton(driver, Path(tmp), order, "true", "1e7")
            check_compton(driver, Path(tmp), order, "relativistic", "1e10")
            check_full(driver, Path(tmp), order)
        for rank in range(1, 5):
            check_pairs(driver, Path(tmp), rank)
        check_kinetic(driver, Path(tmp))
        check_pair_physics(driver, Path(tmp))
        check_excited(driver, Path(tmp))
        check_lepton_transport(driver, Path(tmp))
