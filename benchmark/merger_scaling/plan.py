"""Print bounded HPX restart recipes. No execution or resource reservation."""
import argparse
import csv
import json
from pathlib import Path

from measure import FILES, digest, require


def recipes(spec, config, seed, binaries, destination, audit):
    with (seed/"binary.csv").open() as stream:
        for last in csv.DictReader(stream):
            pass
    n = spec["intervals"]
    warm = spec["warmup"]
    require(type(n) is int and 3 <= n <= 32 and type(warm) is int and 1 <= warm <= 8,
            "Choose a bounded measurement window")
    cap = int(last["cycle"])+warm+n
    end = spec["stop_s"]
    require(end > float(last["time_s"]), "Endpoint must follow the seed")
    require(type(spec["threads_per_site"]) is int and spec["threads_per_site"] > 0,
            "Need explicit threads per site")
    hashes = {k: digest(seed/k) for k in FILES}
    settings = dict(version=1, config_sha256=digest(config), input_sha256=hashes,
                    controls=dict(steps=cap, stop_s=end, threads_per_site=spec["threads_per_site"]),
                    **{k: spec[k] for k in ("source_revision", "fixture_id", "origin", "warmup",
                                           "machine", "allocation")})
    for backend in ("cpu", "cuda"):
        for sites in (1, 2):
            for storage in ("full", "compact"):
                if storage == "compact" and (backend == "cuda" or sites == 2):
                    continue
                for screen in ("off", "on"):
                    build = f"{backend}_{storage}_{screen}"
                    exe = binaries/build/"dwd_merger"
                    name = f"{build}_{sites}"
                    run = destination/name
                    require(not run.exists(), f"Destination in use: {run}")
                    env = dict(OCTOII_CUDA=str(int(backend == "cuda")), OCTOII_AMR_PROFILE="1",
                               APEX_DISABLE=str(int(not audit)), APEX_SUSPEND="0", APEX_SCREEN_OUTPUT="1")
                    if audit:
                        env["OCTOII_MERGER_AUDIT"] = "1"
                    command = [str(exe), f"--hpx:threads={spec['threads_per_site']}",
                               f"--hpx:localities={sites}", "--hpx:use-process-mask",
                               "--hpx:bind=compact", "--hpx:print-bind",
                               f"--run.configFile={config}", f"--run.finalTime={end}", f"--dwd.steps={cap}",
                               "--dwd.restart=true", f"--dwd.recoverFrom={seed}", f"--dwd.directory={run}"]
                    meta = dict(settings, backend=backend, localities=sites, storage=storage,
                                screen=screen, audit=audit)
                    yield dict(name=name, environment=env, argv=command, manifest=meta)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("spec", "config", "seed", "binaries", "destination"):
        p.add_argument(key, type=Path)
    p.add_argument("--audit", action="store_true")
    a = p.parse_args()
    runs = list(recipes(json.loads(a.spec.read_text()), a.config.resolve(), a.seed.resolve(),
                        a.binaries.resolve(), a.destination.resolve(), a.audit))
    cache = {}
    for r in runs:
        path = Path(r["argv"][0])
        if path.is_file():
            if path not in cache:
                cache[path] = digest(path)
            r["manifest"]["executable_sha256"] = cache[path]
    print(json.dumps(runs, indent=2, allow_nan=False))
