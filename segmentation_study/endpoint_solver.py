"""Standalone finite-volume network solver supporting linear boundary pressure
and no-flow lateral boundaries.

Each voxel carries a scalar permeability, every center-to-face half edge has
conductance k*A/(l/2), and the two half edges at a shared face act in series.
Viscosity is set to unity so K shares the unit of k. Arrays are ordered
(z, y, x), with direction 'x' along the last axis.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

AXIS = {"z": 0, "y": 1, "x": 2}


def solve(kcell, widths, direction, bc):
    """Return (K, per-cell dissipation fraction). bc is 'affine' or 'sealed'."""
    a = AXIS[direction]
    shape = kcell.shape
    n = kcell.size
    idx = np.arange(n).reshape(shape)
    w = [np.asarray(v, float) for v in widths]
    W = np.meshgrid(*w, indexing="ij")
    vol = W[0] * W[1] * W[2]
    edges = np.concatenate([[0.0], np.cumsum(w[a])])
    centers = 0.5 * (edges[:-1] + edges[1:])
    shp = [1, 1, 1]
    shp[a] = shape[a]
    coord = np.broadcast_to(centers.reshape(shp), shape)  # cell-center coordinate along flow axis
    length = edges[-1]

    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    rhs = np.zeros(n)
    half = []
    for m in range(3):
        area = vol / W[m]
        half.append(kcell * area / (0.5 * W[m]))
    faces = []
    for m in range(3):
        lo = [slice(None)] * 3
        hi = [slice(None)] * 3
        lo[m] = slice(0, -1)
        hi[m] = slice(1, None)
        lo, hi = tuple(lo), tuple(hi)
        g1, g2 = half[m][lo], half[m][hi]
        g = 1.0 / (1.0 / g1 + 1.0 / g2)
        i, j = idx[lo].ravel(), idx[hi].ravel()
        gf = g.ravel()
        rows += [i, j]
        cols += [j, i]
        vals += [-gf, -gf]
        np.add.at(diag, i, gf)
        np.add.at(diag, j, gf)
        faces.append((i, j, gf, g1.ravel(), g2.ravel()))
    bfaces = []
    for m in range(3):
        if bc == "sealed" and m != a:
            continue
        for end in (0, -1):
            sl = [slice(None)] * 3
            sl[m] = end
            sl = tuple(sl)
            i = idx[sl].ravel()
            g = half[m][sl].ravel()
            if m == a:
                xb = np.full(i.size, 0.0 if end == 0 else length)
            else:
                xb = coord[sl].ravel()
            pb = -xb  # unit macroscopic gradient along the flow axis
            np.add.at(diag, i, g)
            np.add.at(rhs, i, g * pb)
            bfaces.append((i, g, pb))
    A = sp.csc_matrix(
        (np.concatenate(vals + [diag]),
         (np.concatenate(rows + [np.arange(n)]), np.concatenate(cols + [np.arange(n)]))),
        shape=(n, n))
    if n <= 20000:
        p = spla.splu(A).solve(rhs)
    else:  # large native windows: Jacobi-preconditioned conjugate gradients
        M = sp.diags(1.0 / diag)
        p, info = spla.cg(A.tocsr(), rhs, rtol=1e-13, atol=0.0, maxiter=200000, M=M)
        if info != 0:
            raise RuntimeError(f"CG did not converge (info={info})")
        res = np.linalg.norm(A @ p - rhs) / np.linalg.norm(rhs)
        if res > 1e-11:
            raise RuntimeError(f"CG residual too large: {res:.2e}")

    dis = np.zeros(n)
    for i, j, gf, g1, g2 in faces:
        q = gf * (p[i] - p[j])
        np.add.at(dis, i, q * q / g1)
        np.add.at(dis, j, q * q / g2)
    for i, g, pb in bfaces:
        np.add.at(dis, i, g * (p[i] - pb) ** 2)
    total = dis.sum()
    K = total / vol.sum()
    return K, (dis / total).reshape(shape)


def response(labels_fracture, k_f, k_b, s_f, s_b, widths, direction, bc, owners=None):
    """K, S, fracture dissipation fraction and optional per-owner (W, J)."""
    kcell = np.where(labels_fracture, k_f, k_b).astype(float)
    K, wgt = solve(kcell, widths, direction, bc)
    Wf = float(wgt[labels_fracture].sum())
    S = Wf * s_f + (1.0 - Wf) * s_b
    out = {"K": float(K), "S": float(S), "Wf": Wf}
    if owners is not None:
        out["owners"] = {int(o): {"W": float(wgt[owners == o].sum()),
                                  "J": float(wgt[owners == o].sum() * s_f)}
                         for o in np.unique(owners[labels_fracture])}
    return out
