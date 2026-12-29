"""Read the single-observer recording and project angularly smoothed shell sums."""

import ctypes as ct
from ctypes.util import find_library

import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

NSIDE, DEPTH = 64, 200
NPIX = 12 * NSIDE**2
WIDTH = 1200
FWHM = 2.8


def read_sky(path):
    raw = path.read_bytes()
    if tuple(np.frombuffer(raw, '<i4', count=3)) != (NSIDE, 0, NPIX - 1):
        raise ValueError(f"Expected a complete NESTED Nside 64 map in {path}")
    sky = np.frombuffer(raw, '<f4', offset=12)
    if sky.size != NPIX or not np.all(np.isfinite(sky)) or np.min(sky) < 0:
        raise ValueError(f"Bad pixel weights in {path}")
    return sky


def verify(directory, reference=None):
    native = read_sky(directory / 'sky/lc.healpix.0.0')
    layers = np.memmap(directory / 'layers.f64', dtype='<f8', mode='r')
    layers = layers.reshape(DEPTH, NPIX)[::-1]  # Switch to increasing radius.
    total = np.zeros(NPIX)
    for layer in layers:
        if not np.isfinite(layer).all() or layer.min() < 0:
            raise ValueError("Invalid shell weight")
        total += layer
    if not total.mean() > 0 or not np.array_equal(total.astype('<f4'), native):
        raise ValueError("Summed layers do not reproduce the native float32 sky")
    print(f"Verified all {NPIX} integrated pixels against the native map", flush=True)
    if reference:
        other = read_sky(reference)
        correlation = np.corrcoef(native, other)[0, 1]
        print(f"Reference pixel correlation {correlation:.9f}, "
              f"{np.sum(native == other)} bitwise equal", flush=True)
        if not np.array_equal(native, other):
            raise ValueError("Check the reference realization and observer")
    return layers, total.mean() / DEPTH


def mollweide(width):
    """Inverse Mollweide, +z up, +x at center and longitude increasing left."""
    x = 1 - (np.arange(width) + 0.5) * 2 / width
    for row in range(width // 2):
        y = 1 - (row + 0.5) * 4 / width
        root = np.sqrt(1 - y*y)
        mu = (2 / np.pi) * (np.arcsin(y) + y * root)
        valid = np.abs(x) <= root
        yield row, valid, mu, (np.pi / root) * x[valid]


def healpix():
    name = find_library('chealpix')
    if not name:
        raise RuntimeError("Install the HEALPix C library (libchealpix)")
    hp = ct.CDLL(name)
    hp.ang2pix_nest.argtypes = ct.c_long, ct.c_double, ct.c_double, ct.POINTER(ct.c_long)
    hp.pix2vec_nest.argtypes = ct.c_long, ct.c_long, ct.POINTER(ct.c_double)
    hp.ang2pix_nest.restype = hp.pix2vec_nest.restype = None
    return hp


def grid(hp):
    """Sample the true NESTED IDs at twice the display resolution."""
    width = WIDTH * 2
    mask = np.zeros((width // 2, width), np.uint8)
    previous = np.full(width, -1, np.int32)
    seen = np.zeros(NPIX, bool)
    pixel = ct.c_long()
    ptr = ct.byref(pixel)
    lookup = hp.ang2pix_nest
    for row, valid, mu, lon in mollweide(width):
        theta = float(np.arccos(mu))

        def index(phi):
            lookup(NSIDE, theta, phi, ptr)
            return pixel.value

        ids = np.full(width, -1, np.int32)
        ids[valid] = np.fromiter(map(index, lon.tolist()), np.int32, len(lon))
        if ids[valid].min() < 0 or ids.max() >= NPIX:
            raise ValueError("HEALPix pixel outside the sky")
        seen[ids[valid]] = True
        # Differences above bit 5 mark Nside 8 parents. Above bit 11 they
        # mark the edges of the twelve base faces.
        delta = (ids ^ previous) | (ids ^ np.roll(ids, 1))
        mask[row] = np.select([delta >= 4096, delta >= 64, delta > 0], [214, 138, 63], 0)
        previous = ids
    if not seen.all():
        raise ValueError("The grid overlay omits native pixels")
    return Image.fromarray(mask).resize((WIDTH, WIDTH // 2), Image.Resampling.LANCZOS)


def project(hp, layers, path):
    """Gaussian on the sphere, evaluated in strips. Cache prefix sums on disk."""
    centers = np.empty((NPIX, 3))
    v = (ct.c_double * 3)()
    for i in range(NPIX):
        hp.pix2vec_nest(NSIDE, i, v)
        centers[i] = v[:]
    tree = cKDTree(centers)
    sigma = np.deg2rad(FWHM) / np.sqrt(8 * np.log(2))
    limit = 2 * np.sin(2 * sigma)
    width = WIDTH // 2
    height = width // 2
    prefix = np.memmap(path, dtype=np.float32, mode='w+', shape=(DEPTH + 1, height, width))
    valid = np.zeros((height, width), bool)
    xyz = np.empty((height, width, 3))
    for row, cols, mu, lon in mollweide(width):
        valid[row] = cols
        rho = np.sqrt(1 - mu*mu)
        xyz[row, cols, :2] = rho * np.column_stack((np.cos(lon), np.sin(lon)))
        xyz[row, cols, 2] = mu

    # Store distance contiguously to reuse each angular stencil for all shells.
    source = np.ascontiguousarray(layers.T, np.float32)
    for start in range(0, height, 8):
        rows = slice(start, start + 8)
        take = valid[rows]
        dist, ids = tree.query(xyz[rows][take], k=112, workers=1)
        if dist[:, -1].min() <= limit:
            raise ValueError("Unresolved four-sigma kernel")
        sep = 2 * np.arcsin(0.5 * dist)
        weights = np.exp(-0.5 * (sep / sigma)**2)
        weights[dist > limit] = 0
        weights /= weights.sum(axis=1, keepdims=True)
        indptr = np.arange(0, weights.size + 1, ids.shape[1], dtype=np.int32)
        kernel = csr_matrix((weights.ravel().astype(np.float32), ids.ravel(), indptr),
                            shape=(len(ids), NPIX))
        kernel.eliminate_zeros()
        values = kernel @ source
        prefix[1:, rows, :][:, take] = np.cumsum(values, axis=1, dtype=np.float64).T
    edge = distance_transform_edt(~valid, return_distances=False, return_indices=True)
    for frame in prefix:
        frame[~valid] = frame[edge[0, ~valid], edge[1, ~valid]]
    print("Finished spherical 2.8 degree Gaussian and Mollweide projection", flush=True)
    return prefix
