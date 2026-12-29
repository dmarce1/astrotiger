"""Coordinate sampling and actual face overlays for compact-object films."""
import numpy as np
from PIL import Image, ImageDraw


def palette(colors):
    rgb = np.array([list(bytes.fromhex(c)) for c in colors])
    t = np.linspace(0, len(colors)-1, 1024)
    return np.stack([np.interp(t, np.arange(len(colors)), c) for c in rgb.T],
                    axis=-1).astype("uint8")


def pixels(field, x, size, span, table, lo, hi):
    # Interpolate the displayed scalar along each Cartesian axis in physical
    # coordinates before applying its fixed transfer function.
    q = ((np.arange(size)+.5)*2/size-1)*span
    i = np.searchsorted(x, q)
    if min(i) < 1 or max(i) >= len(x):
        raise ValueError("crop outside grid")
    w = ((q - x[i-1]) / (x[i]-x[i-1])).astype("f4")
    m = (1-w)*field[:, i-1] + w*field[:, i]
    y = m[i-1] + (m[i]-m[i-1])*w[:, None]
    z = ((y-lo) * (1023/(hi-lo))).clip(0, 1023).astype(int)
    return Image.fromarray(table[z[::-1]])


def ramp(im, table, left, top, width, height):
    bar = Image.fromarray(table[None]).resize((width, height))
    im.paste(bar, (left, top))


def mesh(size, span, meta):
    n, h, length = (meta[k] for k in ("n", "h", "edge"))
    q = np.arange(-n, n+1)
    edges = h*q + (length-h*n)*(q/n)**9
    layer = Image.new("RGBA", (size, size))
    draw = ImageDraw.Draw(layer)
    for i, x in zip(q, edges):
        if abs(x) > span:
            continue
        u = round((1+x/span)*size/2)
        color = (180, 245, 255, 110 if i % 4 == 0 else 53)
        draw.line((0, u, size, u), color)
        draw.line((u, 0, u, size), color)
    return layer
