"""Local vacuum Weyl curvature, ADM convention. See README.md."""
import numpy as np


def _weights(v, at):
    s = np.asarray(v, dtype=np.float64) - at
    h = np.max(np.abs(s))
    rhs = np.eye(6, 3) * [1., 1./h, 2./(h*h)]
    return np.linalg.solve(np.vander(s/h, 6, increasing=True).T, rhs).T


def psi4(x, y, z, array):
    """Outgoing vacuum ADM Psi4 at (0, 0, midpoint of z[2:4]), x polarization."""
    a = np.asarray(array, dtype=np.float64)
    if a.shape != (6, 6, 6, 14) or np.any(a[..., 0] <= 0):
        raise ValueError("Expected 6^3 W,K,g,A data with W > 0")
    z0 = 0.5 * (z[2] + z[3])
    if z0 == 0:
        raise ValueError("Observer must be off the origin")
    f = a[..., 2:] / np.square(a[..., :1])
    f[..., 6:] += (a[..., 1:2] / 3.) * f[..., :6]
    for axis, (v, at) in enumerate(((z, z0), (y, 0.), (x, 0.))):
        f = np.tensordot(_weights(v, at), f, axes=(1, axis))
    f = f.reshape(3, 3, 3, 2, 6)[..., [[0, 1, 2], [1, 3, 4], [2, 4, 5]]]
    g, K = f[0, 0, 0]
    e = np.eye(3, dtype=int)
    dg, dK = f[tuple(e)].swapaxes(0, 1)
    ddg = f[tuple(e[:, :, None] + e[:, None, :])][:, :, 0]
    gi = np.linalg.inv(g)
    dot = np.einsum

    def lowered(d):
        return 0.5 * (d.swapaxes(-3, -2) + d.swapaxes(-3, -1) - d)

    G = dot("ab,bij->aij", gi, lowered(dg))
    dG = dot("ab,rbij->raij", gi, lowered(ddg) - dot("rbc,cij->rbij", dg, G))
    ric = (dot("kkij->ij", dG) - dot("jkik->ij", dG)
           + dot("kkl,lij->ij", G, G) - dot("kjl,lki->ij", G, G))
    E = ric + np.trace(gi @ K) * K - K @ gi @ K
    C = dK - dot("mkj,lm->klj", G, K)
    b, c = [1, 2, 0], [2, 0, 1]
    B = g @ (C[b, c] - C[c, b]) / np.sqrt(np.linalg.det(g))
    p = np.array([1., 0., 0.]) / np.sqrt(g[0, 0])
    q = np.array([-g[0, 1] / g[0, 0], 1., 0.])
    q *= np.sign(z0) / np.sqrt(q @ g @ q)
    m = p - 1j * q
    return 0.5 * (m @ (E - 1j * B) @ m)
