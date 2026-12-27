"""Mesh geometry in the native pixels of the original volume movies.

The MP4s retain the full Matplotlib canvas. Several PNG posters are smaller.
Scale x and y by the displayed video content size divided by the native size.
"""

from __future__ import annotations

# volume_movies.py, layout() and wall_panels(). Entries give top, height,
# screen columns and screen rows for three panels side by side at 1440 x 720.
_TRIPLE = {
    "orszag_tang_3d": (180, 388.8, 40, 40),
    "mhd_blast_3d": (180, 388.8, 40, 40),
    "mhd_rotor_3d": (180, 388.8, 40, 40),
    "kelvin_helmholtz_3d": (180, 388.8, 40, 40),
    "rayleigh_taylor_3d": (180, 388.8, 32, 32),
    "noh_3d": (180, 388.8, 32, 32),
    "emitting_sphere_3d": (180, 388.8, 24, 24),
    "point_source_3d": (180, 388.8, 24, 24),
    "double_shadow_3d": (257.76, 233.28, 60, 36),
    "noh_wall_3d": (212.4, 342, 48, 0),
}


def panels(name: str) -> list[list[int | float]]:
    """Return [left, top, width, height, nx, ny] from the top left of the film.

    Cell counts follow the screen axes. A line profile has ny = 0.
    MMS films already show guides and have no simulation mesh.
    """
    if name in _TRIPLE:
        y, h, nx, ny = _TRIPLE[name]
        return [[x, y, 388.8, h, nx, ny] for x in (79.2, 542.88, 1006.56)]
    if name == "kelvin_helmholtz_pair_3d":
        # volume_movies.py, shear_layout(), 1440 x 1200.
        return [[x, y, 360, 360, 40, 40]
                for y in (207.6, 704.4) for x in (79.2, 540, 1000.8)]
    if name in ("crossing_beams_3d", "crossing_beams_fine_3d"):
        # All beam films display physical y horizontally and x vertically.
        n = 32 if name == "crossing_beams_3d" else 64
        return [[362.88, y, 622.08, 155.52, 4*n, n]
                for y in (163.44, 340.56, 517.68)]
    # volume_dg_movies.py, layout(). Preserve method then moment order.
    if name == "crossing_beams_p2":  # 1800 x 1050, FV left, DG right
        return [[x, y, 705.6, 176.4, 256, 64]
                for x in (210.6, 1022.4) for y in (253.05, 465.15, 677.25)]
    if name == "emitting_sphere_p2":  # 1800 x 1200, FV above DG
        return [[x, y, 351, 351, 24, 24]
                for y in (263.4, 654.6) for x in (396, 880.2, 1364.4)]
    return []


# (native width, height) -> (left, top, right, bottom), half-open.
# Use the interior two rows to avoid compression near the strip edges.
STRIPS = {
    (1440, 720): (62, 130, 1378, 132),
    (1440, 1200): (72, 130, 1364, 132),
    (1800, 1050): (72, 155, 1728, 157),
    (1800, 1200): (72, 178, 1728, 180),
}


def time_fraction(pixels) -> float:
    """Estimate t / t_final from an original full-size RGB(A) uint8 array.

    Both renderers set the teal rectangle width proportional to saved time.
    Its green channel is 223 over a track of 59. Thresholding is approximate
    at the pixel scale and cannot recover the exact stored snapshot time.
    """
    h, w = pixels.shape[:2]
    x0, y0, x1, y1 = STRIPS[w, h]
    return float((pixels[y0:y1, x0:x1, 1] >= 141).mean())
