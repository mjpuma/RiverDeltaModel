"""Laplacian growth of distributary trees in observed delta domains.

The potential is recomputed as the network grows. Existing channels screen
the field, and local flux controls the selection of new branching sites.
The domain object supplies the raster geometry and shoreline coordinates.
"""
import numpy as np
from scipy import ndimage

from .random_walk import walk


class _Laplace:
    """Solver for Laplace's equation on the outline (4-neighbour stencil, no flux across
    the lateral margins) with values fixed on a changing set of cells."""
    def __init__(self, D):
        self.D = D
        self.cells = np.argwhere(D.domain)
        n = len(self.cells)
        idx = -np.ones(D.chan.shape, int)
        idx[self.cells[:, 0], self.cells[:, 1]] = np.arange(n)
        self.idx = idx
        a, b = [], []
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = self.cells[:, 0] + di, self.cells[:, 1] + dj
            ok = (ni >= 0) & (ni < D.nx) & (nj >= 0) & (nj < D.ny)
            ok[ok] &= D.domain[ni[ok], nj[ok]]
            a.append(np.nonzero(ok)[0])
            b.append(idx[ni[ok], nj[ok]])
        self.a, self.b = np.concatenate(a), np.concatenate(b)
        self.deg = np.bincount(self.a, minlength=n).astype(float)
        # cells in pockets of the outline that do not connect to the shoreline (4-neighbour)
        lab, _ = ndimage.label(D.domain)
        keep = np.unique(lab[D.near_shore])
        self.pocket = ~np.isin(lab[self.cells[:, 0], self.cells[:, 1]], keep[keep > 0])
        self.x = None

    def solve(self, fixed, val):
        """fixed, val: arrays over the outline's cells. Returns the solution there."""
        from scipy.sparse import csr_matrix
        from scipy.sparse.linalg import spsolve
        fixed = fixed | self.pocket
        val = np.where(self.pocket & ~fixed, 0.0, val)
        free = np.nonzero(~fixed)[0]
        pos = -np.ones(len(fixed), int)
        pos[free] = np.arange(free.size)
        m = ~fixed[self.a]                                   # rows of free cells
        a, b = self.a[m], self.b[m]
        fb = fixed[b]
        rhs = np.bincount(pos[a[fb]], weights=val[b[fb]], minlength=free.size)
        r = np.r_[pos[a[~fb]], np.arange(free.size)]
        c = np.r_[pos[b[~fb]], np.arange(free.size)]
        d = np.r_[-np.ones((~fb).sum()), self.deg[free]]
        M = csr_matrix((d, (r, c)), shape=(free.size, free.size))
        u = val.astype(float).copy()
        u[free] = spsolve(M.tocsc(), rhs)
        return u


def laplace_network(D, rng, target, eta=2.0, gamma=1.0, max_tries=None):
    """Distributary tree grown in a Laplace field that feels the network.

    As in the moving-boundary model of Ke et al. (2019), flow over the unchannelized delta
    surface is described by Laplace's equation: here u = 0 on the network, u = 1 in the
    shoreline zone and no flux across the lateral margins, so u is screened by the
    existing channels. Each new channel starts at a network cell chosen with probability
    proportional to the flux of the field out of the network there (the sum of u over its
    4 neighbours outside the network) to the power eta, excluding cells within two channel
    widths of the shoreline zone, where the flux reflects the boundary condition; Ke et al. relate the advance of
    the channel boundary to this flux with exponents of 1.5-2.5. The new channel then
    follows the field: a walk whose steps are weighted by the gain in u to the power gamma,
    avoiding the existing network. As for the random trees, it is kept only if it reaches
    the shoreline more than one apex width from the other outlets, and the field is
    recomputed after every channel, until the tree has `target` outlets. Returns paths."""
    lap = _Laplace(D)
    ci, cj = lap.cells[:, 0], lap.cells[:, 1]
    first = walk(D, D.apex, rng)
    if first is None:
        return []
    paths = [[D.apex] + first]
    cells = set(paths[0])
    outs = [D._along_of(np.array([first[-1]]))[0]]
    net = np.zeros(D.domain.shape, bool)
    for c in cells:
        net[c] = True
    # new channels do not start within two channel widths of the shoreline zone, where
    # the flux reflects the boundary condition rather than the network
    band = ndimage.binary_dilation(D.near_shore, iterations=2 * D.rB + 2)
    tries, max_tries = 0, max_tries or 50 * target
    saved = D.phi
    try:
        while len(outs) < target and tries < max_tries:
            tries += 1
            fixed = (net | D.near_shore)[ci, cj]
            u = lap.solve(fixed, np.where(net[ci, cj], 0.0, 1.0))
            U = np.full(D.domain.shape, np.nan)
            U[ci, cj] = u
            # flux out of every network cell away from the shoreline zone
            V = np.where(D.domain & ~net, np.nan_to_num(U), 0.0)
            F = np.zeros_like(V)
            F[1:] += V[:-1]; F[:-1] += V[1:]; F[:, 1:] += V[:, :-1]; F[:, :-1] += V[:, 1:]
            cand = [c for c in cells if not band[c]]
            if not cand:
                break
            flux = np.array([F[c] for c in cand])
            if flux.sum() <= 0:
                break
            w8 = flux ** eta
            s = cand[rng.choice(len(cand), p=w8 / w8.sum())]
            D.phi = U ** gamma if gamma != 1.0 else U
            w = walk(D, s, rng, exclude=cells)
            D.phi = saved
            if w is None or len(w) < 2 or not D.near_shore[w[-1]]:
                continue
            a = D._along_of(np.array([w[-1]]))[0]
            if min(abs(a - o) for o in outs) <= D.B:
                continue
            outs.append(a)
            parent = next(p for p in paths if s in p)
            k = parent.index(s)
            paths.append(parent[:k + 1] + w)
            cells.update(w)
            for c in w:
                net[c] = True
    finally:
        D.phi = saved
    return paths
