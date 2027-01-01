"""Assemble an offline review copy from OctoII MP4s and their PNG posters."""

import argparse
import base64
import json
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def template():
    """Keep the offline comparison script in the page, including file:// copies."""
    page = (HERE / "review.html").read_text()
    script = (HERE / "mergers" / "compare.js").read_text()
    return page.replace("/* ORBIT_COMPARISON */", script)


def review_titles(movies):
    """Set display names without changing file, comparison or review keys."""
    names = {
        "bsk24_2_head_on": "neutron star - neutron star · Head-on collision",
        "bsk24_3_orbit": "NS-NS · Orbital merger",
        "bsk24_4_remnant": "NS-NS · After contact",
        "bsk24_5_orbit_amr": "NS-NS · AMR diagnostic",
        "black_hole_head_on": "BH-BH head on collision",
        "black_hole_orbit": "BH-BH orbital plunge",
    }
    for entry in movies:
        key = entry["id"]
        if key in names:
            entry["title"] = names[key]
            if key.startswith("bsk24_") and "BSk24" not in entry["detail"]:
                entry["detail"] = "BSk24 · " + entry["detail"]
        elif key.startswith("black_hole_orbit_n") and key[18:].isdigit():
            entry["title"] = f"BH-BH orbital plunge · N{int(key[18:])} production"


def inspect(path):
    result = subprocess.check_output([
        "ffprobe", "-v", "error", "-select_streams", "v:0",
        "-show_entries", "stream=width,height,duration,nb_frames,avg_frame_rate", "-of", "json", str(path)
    ])
    stream = json.loads(result)["streams"][0]
    return dict(width=stream["width"], height=stream["height"],
                frames=int(stream["nb_frames"]), fps=stream["avg_frame_rate"],
                seconds=float(stream["duration"]))


def assemble(output, directories, revisions=None, selections=None, mesh=None, work=None):
    catalog = json.loads((HERE / "catalog.json").read_text())
    movies, files = [], []
    charts = {}
    if work:
        from radiation_comparisons import comparisons
        charts = comparisons(work, HERE.parent)
    if mesh:
        premieres = []
        for extra in sorted(mesh.glob("*.json")):
            info = json.loads(extra.read_text())
            if not info.get("premiere") and not extra.stem.endswith("_amr"):
                continue
            if (info["id"] != extra.stem or bool(info.get("adaptive")) != extra.stem.endswith("_amr")
                    or any(m["id"] == info["id"] for m in catalog["movies"])):
                raise ValueError(f"Invalid solver movie descriptor {extra}")
            (premieres if info.get("premiere") else catalog["movies"]).append(info)
        # Keep the original adjacent to its production series in grid order.
        premieres.sort(key=lambda m: (m.get("compareOrbit", m["id"]),
                                      int(m["orbitLabel"][1:]) if "orbitLabel" in m else 0))
        catalog["movies"][:0] = premieres
    for movie in catalog["movies"]:
        name = movie["id"]
        path = next((d / f"{name}.mp4" for d in directories if (d / f"{name}.mp4").is_file()), None)
        if path is None:
            continue
        poster = path.with_suffix(".png")
        if not poster.is_file():
            poster = path.with_name(name + "_initial.png")
        if not poster.is_file():
            raise FileNotFoundError(f"Missing PNG poster for {path}")
        entry = {**movie, **inspect(path)}
        if name in charts:
            entry["chart"] = charts[name]
        if mesh and not name.startswith("mms_"):
            alternate = mesh / path.name
            second = inspect(alternate)
            if (entry["frames"] != second["frames"] or entry["fps"] != second["fps"] or
                    abs(entry["seconds"] - second["seconds"]) > .00001):
                raise ValueError(f"Timing mismatch for {name}")
            entry["mesh"] = second
            entry["meshNote"] = json.loads(alternate.with_suffix(".json").read_text())["meshNote"]
            files.extend([("grid-preview-" + name, alternate.with_suffix(".png")),
                          ("grid-" + name, alternate)])
        movies.append(entry)
        files.extend([("poster-" + name, poster), ("film-" + name, path)])
    if not movies:
        raise ValueError("No catalogued MP4s in the supplied directories")
    if revisions is not None:
        notes = json.loads(revisions.read_text())
        available = {m["id"]: m for m in movies}
        if not isinstance(notes, dict):
            raise ValueError("Expected an object mapping original movie IDs to revision notes")
        for name, note in notes.items():
            if name not in available or not isinstance(note, str) or not note.strip():
                raise ValueError(f"Invalid revision or missing movie for {name}")
            available[name]["revision"] = note
    if selections is not None:
        choices = json.loads(selections.read_text())
        available = {idea["id"]: idea for idea in catalog["ideas"]}
        if not isinstance(choices, dict):
            raise ValueError("Expected a mapping from idea IDs to decisions")
        for name, pick in choices.items():
            if name not in available or pick not in ("Make it", "Maybe", "Pass"):
                raise ValueError(f"Invalid idea or decision for {name}")
            available[name]["selection"] = pick
    review_titles(movies)
    catalog["movies"] = movies
    head, tail = template().split("<!-- MEDIA -->")
    output.parent.mkdir(parents=True, exist_ok=True)
    # Keep the existing review usable until the entire replacement is ready.
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        target = Path(tmp) / "review.html"
        with target.open("wb") as page:
            page.write(head.replace("/* CATALOG */", json.dumps(catalog, allow_nan=False).replace("<", r"\u003c")).encode())
            for key, path in files:
                page.write(f'<script type="application/octet-stream" id="{key}">'.encode())
                with path.open("rb") as source:
                    while chunk := source.read(3 * 65536):
                        page.write(base64.b64encode(chunk))
                page.write(b"</script>\n")
            page.write(tail.encode())
        target.replace(output)
    print(f"{output} · {len(movies)} movies · {len(catalog['ideas'])} ideas")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="destination .html file")
    parser.add_argument("directories", nargs="+", type=Path, help="folders containing movies")
    parser.add_argument("--mesh", type=Path, help="paired mesh MP4s, posters and JSON descriptors")
    parser.add_argument("--work", type=Path, help="recorded planes for analytical comparisons")
    parser.add_argument("--revisions", type=Path, help="JSON notes for films marked Revise")
    parser.add_argument("--selections", type=Path, help="JSON decisions for ideas with no saved review")
    args = parser.parse_args()
    if args.output.suffix.lower() != ".html":
        parser.error("output must have an .html extension")
    assemble(args.output, args.directories, args.revisions, args.selections, args.mesh, args.work)
