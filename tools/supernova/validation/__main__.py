"""Run from the repository root with python3 -m tools.supernova.validation."""

import argparse
import json
from pathlib import Path

from . import digest, pilot, report
from .controls import replay
from .events import study
from .late import comparison, expansion


def _unique(pairs):
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"Duplicate JSON key {name}")
        result[name] = value
    return result


def _invalid(value):
    raise ValueError(f"Nonfinite JSON number {value}")


def load(path):
    return json.loads(path.read_text(), object_pairs_hook=_unique, parse_constant=_invalid)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="kind", required=True)
    commands.add_parser("replay", help="synthetic E/F checks")
    p = commands.add_parser("pilot", help="closed native history through first impact")
    p.add_argument("root", type=Path)
    p.add_argument("--config", type=Path, required=True)
    p.add_argument("--source-revision", required=True)
    p.add_argument("--origin", choices=["seeded", "unseeded", "synthetic"], required=True)
    p.add_argument("--fixture-id", default="detached")
    p.add_argument("--backend", default="cpu")
    p.add_argument("--localities", type=int, default=1)
    p.add_argument("--drive-km-s", type=float, default=100.)
    p.add_argument("--passive", action="store_true")
    p.add_argument("--cutoff", type=float, default=1.e4)
    p.add_argument("--peer", type=Path)
    p.add_argument("--scan", action="store_true")
    for name in ("study", "aperture"):
        commands.add_parser(name).add_argument("input", type=Path)
    e = commands.add_parser("expansion", help="native history and coverage diagnostics only")
    e.add_argument("root", type=Path)
    e.add_argument("--explosion-s", required=True, type=float)
    e.add_argument("--origin", required=True, type=float, nargs=3)
    e.add_argument("--bulk", required=True, type=float, nargs=3)
    args = vars(parser.parse_args(argv))
    kind = args.pop("kind")
    if kind == "pilot":
        result = pilot(**args)
    elif kind == "replay":
        result = replay()
    elif kind == "expansion":
        from ..ejecta import History
        from ..merger_stability import read_rows

        root = args.pop("root")
        path = root / "tracers.bin"
        history = History(path)
        binary = root / "binary.csv"
        for row, time in zip(read_rows(binary), history.times, strict=True):
            if row["time_s"] != time:
                raise ValueError("Binary/tracer clock mismatch")
        result = report(kind, tracer_prefix_sha256=digest(path), binary_sha256=digest(binary),
                        frame=args, tracers=len(history.seeds), frames=len(history.times),
                        homology=expansion(history, args))
    else:
        path = args["input"]
        data = load(path)
        if kind == "study":
            result = study(data)
        else:
            result = report(kind, comparison=comparison(data))
        result["input_sha256"] = digest(path)
    print(json.dumps(result, allow_nan=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
