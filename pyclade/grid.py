"""Periodic voxel representation of the van der Waals volume S.

The grid lives in fractional coordinates of the conventional cell and its
dimensions are chosen to be compatible with every operation of the space group
(gemmi's grid factors), so the sampled field phi is exactly invariant under G.
"""
import math
import numpy as np
from numba import njit


def grid_shape(cr, spacing=0.35, max_voxels=12_000_000):
    factors = cr.sg.operations().find_grid_factors()
    lengths = [cr.cell.a, cr.cell.b, cr.cell.c]
    while True:
        n = []
        for L, f in zip(lengths, factors):
            k = max(1, math.ceil(L / spacing / f))
            n.append(k * f)
        if n[0] * n[1] * n[2] <= max_voxels:
            return tuple(n), spacing
        spacing *= 1.08


@njit(cache=True)
def _vdw_field(frac, rad, M, n0, n1, n2, rn0, rn1, rn2, clamp, phi, owner):
    for a in range(frac.shape[0]):
        R = rad[a] + clamp
        f0 = frac[a, 0]; f1 = frac[a, 1]; f2 = frac[a, 2]
        lo0 = int(math.floor((f0 - R * rn0) * n0)); hi0 = int(math.ceil((f0 + R * rn0) * n0))
        lo1 = int(math.floor((f1 - R * rn1) * n1)); hi1 = int(math.ceil((f1 + R * rn1) * n1))
        lo2 = int(math.floor((f2 - R * rn2) * n2)); hi2 = int(math.ceil((f2 + R * rn2) * n2))
        for i in range(lo0, hi0 + 1):
            d0 = i / n0 - f0
            ii = i % n0
            for j in range(lo1, hi1 + 1):
                d1 = j / n1 - f1
                jj = j % n1
                x0 = M[0, 0] * d0 + M[0, 1] * d1
                x1 = M[1, 0] * d0 + M[1, 1] * d1
                x2 = M[2, 0] * d0 + M[2, 1] * d1
                for k in range(lo2, hi2 + 1):
                    d2 = k / n2 - f2
                    y0 = x0 + M[0, 2] * d2
                    y1 = x1 + M[1, 2] * d2
                    y2 = x2 + M[2, 2] * d2
                    v = math.sqrt(y0 * y0 + y1 * y1 + y2 * y2) - rad[a]
                    kk = k % n2
                    if v < phi[ii, jj, kk]:
                        phi[ii, jj, kk] = v
                        owner[ii, jj, kk] = a


def vdw_field(cr, shape, clamp=1.5, radius_scale=1.0):
    """phi(x) = min_i (|x - x_i| - r_i), clamped at +clamp.  S = {phi <= 0}."""
    n0, n1, n2 = shape
    phi = np.full(shape, clamp, dtype=np.float32)
    owner = np.full(shape, -1, dtype=np.int32)
    rn = np.linalg.norm(cr.Minv, axis=1)
    _vdw_field(np.ascontiguousarray(cr.frac, dtype=np.float64),
               np.ascontiguousarray(cr.vdw * radius_scale, dtype=np.float64),
               np.ascontiguousarray(cr.M, dtype=np.float64), n0, n1, n2,
               rn[0], rn[1], rn[2], clamp, phi, owner)
    return phi, owner


def related_atoms_csr(n_atoms, bonds, max_sep=3):
    """CSR list of atoms within max_sep bonds of each atom (periodic images ignored)."""
    adj = [[] for _ in range(n_atoms)]
    for (u, v, _) in bonds:
        if u != v:
            adj[u].append(v)
            adj[v].append(u)
    ptr = [0]
    idx = []
    for s in range(n_atoms):
        seen = {s}
        front = [s]
        for _ in range(max_sep):
            nxt = []
            for u in front:
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w)
                        nxt.append(w)
            front = nxt
        lst = sorted(seen)
        idx.extend(lst)
        ptr.append(len(idx))
    return np.array(ptr, np.int64), np.array(idx, np.int64)


@njit(cache=True)
def _is_related(a, b, ptr, idx):
    lo = ptr[a]; hi = ptr[a + 1]
    while lo < hi:  # binary search
        m = (lo + hi) // 2
        if idx[m] < b:
            lo = m + 1
        else:
            hi = m
    return lo < ptr[a + 1] and idx[lo] == b


@njit(cache=True)
def _contact_cut(solid, owner, phi, ptr, idx, depth):
    n0, n1, n2 = solid.shape
    out = solid.copy()
    ncut = 0
    for i in range(n0):
        for j in range(n1):
            for k in range(n2):
                if solid[i, j, k] == 0 or phi[i, j, k] < -depth:
                    continue
                a = owner[i, j, k]
                done = False
                for di in range(-1, 2):
                    if done:
                        break
                    for dj in range(-1, 2):
                        if done:
                            break
                        for dk in range(-1, 2):
                            ii = (i + di) % n0; jj = (j + dj) % n1; kk = (k + dk) % n2
                            if solid[ii, jj, kk] == 0:
                                continue
                            b = owner[ii, jj, kk]
                            if b != a and not _is_related(a, b, ptr, idx):
                                out[i, j, k] = 0
                                ncut += 1
                                done = True
                                break
    return out, ncut


def cut_nonbonded_contacts(solid, owner, phi, bonds, n_atoms, max_sep=3, depth=0.6):
    """Separate vdW volumes of atoms that merely touch (no chemical bond path of
    <= max_sep bonds) by removing a two-voxel wall at their interface, but only
    near the vdW surface (phi > -depth), i.e. at contact necks."""
    ptr, idx = related_atoms_csr(n_atoms, bonds, max_sep)
    return _contact_cut(solid, owner, phi, ptr, idx, depth)


def symmetry_check(field, cr, nsample=20000, seed=0):
    """max |f(g x) - f(x)| over grid points and all space-group operations."""
    n = np.array(field.shape)
    rng = np.random.default_rng(seed)
    pts = rng.integers(0, n, size=(min(nsample, field.size), 3))
    base = field[pts[:, 0], pts[:, 1], pts[:, 2]]
    worst = 0.0
    for R, t in cr.ops:
        # index map: x' = R x + t  ->  i' = R_ij * i_j * n_i / n_j + t_i n_i
        f = pts / n
        g = f @ R.T + t
        gi = np.rint(g * n).astype(int) % n
        exact = np.allclose(g * n, np.rint(g * n), atol=1e-6)
        if not exact:
            return float("nan")
        v = field[gi[:, 0], gi[:, 1], gi[:, 2]]
        worst = max(worst, float(np.max(np.abs(v.astype(float) - base))))
    return worst
