"""Small fixed-axis plots for the simulation diagnostics beside each movie."""

import numpy as np

from slices import GRID, MUTED, WHITE, label


def plot(draw, box, title, times, end, series, limits, xcaption="Time", digits=3):
    """Series are (name, color, values) triples sampled on the same physical clock."""
    left, top, right, bottom = box
    low, high = limits
    if not (high > low and end > 0):
        raise ValueError("Invalid plot extent")
    def x(t):
        return left+(right-left)*t/end
    def y(v):
        return bottom-(bottom-top)*(v-low)/(high-low)
    def fmt(v):
        return f"{v:.{digits}g}"
    label(draw, left, top-40, title, 21, WHITE, bold=True)
    for value in np.linspace(low, high, 5):
        draw.line((left, y(value), right, y(value)), GRID, 1)
        label(draw, left-12, y(value), fmt(value), 16, MUTED, "rm")
    for t in np.linspace(0., end, 5):
        draw.line((x(t), top, x(t), bottom), GRID, 1)
        label(draw, x(t), bottom+18, fmt(t), 16, MUTED, "mm")
    label(draw, (left+right)/2, bottom+47, xcaption, 17, MUTED, "mm")
    if low < 0 < high:
        draw.line((left, y(0), right, y(0)), "#677489", 1)
    for i, (name, color, values) in enumerate(series):
        pts = [(x(t), y(v)) for t, v in zip(times, values, strict=True)]
        if len(pts) > 1:
            draw.line(pts, color, 3, joint="curve")
        if len(pts):
            px, py = pts[-1]
            draw.ellipse((px-4, py-4, px+4, py+4), color)
        if name:
            label(draw, left+i*(right-left)/len(series), bottom+85, name, 18, color, bold=True)


def limits(data, include_zero=True):
    lo, hi = float(np.min(data)), float(np.max(data))
    if include_zero:
        lo, hi = min(0., lo), max(0., hi)
    width = hi-lo or 1.
    return lo-.06*width if lo else 0., hi+.06*width
