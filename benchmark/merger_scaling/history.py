"""Replay Sagan timing_v2 measurements without starting a program or reading its output trees."""
import hashlib
import json
from pathlib import Path
from statistics import median
import sys

SAMPLES = "6bc285a3ef2c48057828057fc65ef900d6d330cacb0832c8676a7e0e0c73f470"
PEAKS = "4f7834eb80a3526646b94029d087c375f980b16b843438d8deb81cf17f2576c0"


def load(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Wrong historical input {path}")
    return json.loads(data)


def spread(items):
    middle = median(items)
    return dict(median=middle, mad=median(abs(x - middle) for x in items),
                minimum=min(items), maximum=max(items))


def replay(path):
    samples = load(path / "samples.json", SAMPLES)
    peaks = load(path / "peaks.json", PEAKS)
    times = {}
    digests = {}
    for row in samples:
        name = row["name"]
        if (name in times or row["warmup"] != (name[0] == "0")
                or row["elapsed"] != row["finish"] - row["start"] or row["elapsed"] <= 0
                or peaks[name]["count"] <= 0):
            raise ValueError("Invalid timing record")
        identity = row["tracer"], row["budget"]
        if digests.setdefault(name[1], identity) != identity:
            raise ValueError("Output changed within arm")
        times[name] = row["elapsed"] / 1e9
    if set(times) != set(peaks) or set(times) != {f"{i}{a}" for i in range(7) for a in "ABCDE"}:
        raise ValueError("Missing arm or round")
    rounds = range(1, 7)
    arms = {}
    for arm in "ABCDE":
        keys = [f"{i}{arm}" for i in rounds]
        arms[arm] = dict(wall_s=spread([times[k] for k in keys]),
                         **{metric + "_bytes": spread([peaks[k][metric] for k in keys])
                            for metric in ("rss", "vram")})
    paired = {a + b: spread([times[f"{i}{a}"] / times[f"{i}{b}"] for i in rounds])
              for a, b in ("AB", "BC", "DE", "BD", "CE")}
    return dict(machine="Sagan", scope="historical one cold restart, launch to exit",
                warmups_excluded=5, rounds=6, arms=arms, paired=paired)


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
