"""Publish a new film only after replaying a complete set of simulation samples."""

import argparse
from pathlib import Path

from campaign import publish_cut
from fold import fold
from gravity_films import binary, rebound
from pairs import pairs
from shell import shell
from slices import encode_images
from wavefronts import wavefronts


FILMS = {
    "shell": ("dusty_shell_3d_m1", lambda folder: shell(folder, 64, .125)),
    "pairs": ("radiation_m4_pairs", pairs),
    "bounce": ("evrard", rebound),
    "binary": ("synchronized_binary_driven", binary),
    "fold": ("dark_matter_wave", fold),
    "mach": ("double_mach", lambda folder: wavefronts(folder, "mach")),
    "sheet": ("current_sheet_3d", lambda folder: wavefronts(folder, "sheet")),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--originals", type=Path, action="append", default=[])
    parser.add_argument("--revisions", type=Path)
    parser.add_argument("--selections", type=Path)
    parser.add_argument("cases", choices=FILMS, nargs="+")
    args = parser.parse_args()
    for name in args.cases:
        stem, images = FILMS[name]
        publish_cut(args, stem, lambda staged: encode_images(staged / stem, images(args.input)))


if __name__ == "__main__":
    main()
