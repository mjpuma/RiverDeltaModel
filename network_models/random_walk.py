"""Random-walk null model for the signatures paper.

The null keeps everything about the model's avulsions except where the new channel goes:
it uses the model's avulsion times and the distance from the source of each avulsion, but
the new path is a directed random walk to the shoreline instead of the path of steepest
descent on the evolving bed. Each step moves to one of the 8 neighbouring cells that are
farther from the source, in the domain and not already on the path, with probability
proportional to the gain in distance from the source (a radial version of Scheidegger's
directed random network). Equal probabilities would leave the walk biased by the grid:
cells about 45 degrees from the downstream direction would be visited several times less
often than others; with this weighting the density of visits is close to uniform in
angle. The channel ends when it reaches a shoreline cell, as in the model.

Comparing the model with the null separates what comes from the timing and location of
avulsions from what comes from the topography that steers the new channels.

    python network_models/random_walk.py RUN.pkl OUT.pkl [seed] [uniform]
"""
from collections import defaultdict
import pickle
import sys
from types import SimpleNamespace

import numpy as np

NBR = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def _walk(start, r_of, active, shore, rng, avoid=None, exclude=()):
    """Directed random walk from `start` (0-based cell) to the shoreline. Returns the cells
    after `start`. `avoid` is a first step to avoid when another choice exists."""
    X, Y = active.shape
    path, cur, used = [], start, set(exclude) | {start}
    while not shore[cur]:
        i, j = cur
        opts = [(i + di, j + dj) for di, dj in NBR
                if 0 <= i + di < X and 0 <= j + dj < Y and active[i + di, j + dj]
                and r_of[i + di, j + dj] > r_of[i, j] and (i + di, j + dj) not in used]
        if not opts:                      # cannot happen inside a disk, but be safe
            raise RuntimeError(f"random walk stuck at {cur}")
        if avoid is not None and not path and len(opts) > 1 and avoid in opts:
            opts.remove(avoid)
        w = np.array([r_of[c] - r_of[i, j] for c in opts])
        cur = opts[rng.choice(len(opts), p=w / w.sum())]
        used.add(cur)
        path.append(cur)
    return path


def random_walk_null(p, r, seed=0, uniform_sites=False):
    """Null run with the avulsion times and radii of run r. Returns an object with the
    fields analysis/delta_statistics.py uses (paths are stored like the model's path log).
    uniform_sites=True also replaces the avulsion sites: each avulsion leaves the current
    path at a cell chosen with equal probability along it (shoreline cell excluded)."""
    rng = np.random.default_rng(seed)
    X, Y = r.eta.shape
    i0 = r.source[0]
    ii, jj = np.meshgrid(np.arange(X), np.arange(Y), indexing="ij")
    r_of = np.hypot(ii - i0, jj)                               # distance from the source, cells
    active, shore = r.land | r.shoreline, r.shoreline
    src = (i0, 0)
    path = [src] + _walk(src, r_of, active, shore, rng)
    log = [(-1, i + 1, j + 1) for i, j in path]
    keep_idx, av = [], []
    for e in range(r.num_avulsions):
        t, xa, ya = r.avulsions[e, :3]
        ia, ja = int(round(xa / p.a)) - 1, int(round(ya / p.a)) - 1
        ra = r_of[ia, ja]
        rs = np.array([r_of[c] for c in path])
        if uniform_sites:
            k = int(rng.integers(len(path) - 1))
        else:
            k = int(min(np.searchsorted(rs, ra), len(path) - 2))   # never avulse from the shoreline
        new = _walk(path[k], r_of, active, shore, rng, avoid=path[k + 1], exclude=path[:k])
        path = path[:k + 1] + new
        keep_idx.append(k + 1)
        av.append((t, p.a * (path[k][0] + 1), p.a * (path[k][1] + 1)))
        log += [(e, i + 1, j + 1) for i, j in new]
    return SimpleNamespace(
        t=r.t, eta=np.zeros_like(r.eta), land=r.land, shoreline=r.shoreline, source=r.source,
        num_avulsions=r.num_avulsions, avulsions=np.array(av), avulsion_index=np.array(keep_idx),
        path_log=np.array(log, dtype=np.int64), snapshots=None, Havg=None)


# Shared graph helpers and observed-domain stochastic routing.
def succ_from_paths(paths):
    succ = defaultdict(set)
    for p in paths:
        for u, v in zip(p[:-1], p[1:]):
            succ[u].add(v)
    return succ


def n_branches(succ):
    return sum(1 for v in succ.values() if len(v) >= 2)


def walk(D, start, rng, exclude=(), join=None):
    """Directed random walk from `start` to the shoreline zone. With `join` (a set of
    network cells), the walk also ends when it steps onto one of them (a confluence)."""
    path, cur, used = [], start, set(exclude) | {start}
    X, Y = D.domain.shape
    while not D.near_shore[cur]:
        if join is not None and path and cur in join:
            break
        i, j = cur
        opts = [(i + a, j + b) for a, b in NBR
                if 0 <= i + a < X and 0 <= j + b < Y and D.domain[i + a, j + b] and (i + a, j + b) not in used]
        gain = np.array([D.phi[c] - D.phi[cur] for c in opts]) if opts else np.zeros(0)
        up = gain > 0
        if up.any():
            w = gain[up]
            cand = [c for c, u in zip(opts, up) if u]
            cur = cand[rng.choice(len(cand), p=w / w.sum())]
        elif opts:                                 # local maximum of phi: take the best step
            cur = opts[int(np.argmax(gain))]
        else:
            return None
        used.add(cur)
        path.append(cur)
        if len(path) > 20 * (X + Y):
            return None
    return path


def tree_network(D, rng, target, max_tries=None, sites="uniform", join=False, target_branches=None):
    """Random distributary network (a snapshot), grown from the apex.

    Default (the "tree" null): a walk from the apex, then walks from network cells chosen
    with equal probability, each avoiding the existing network and kept only if it reaches
    the shoreline more than one apex width from other outlets, until the network has
    `target` outlets.
    sites="downstream": branch cells are chosen with probability proportional to phi^2,
        so that bifurcations concentrate downstream.
    join=True with target_branches: new walks may end where they meet the existing
        network (confluences, so the network has loops like real ones), and growth stops
        when the network has as many bifurcation cells as the real network."""
    first = walk(D, D.apex, rng)
    if first is None:
        return []
    paths = [[D.apex] + first]
    cells = set(paths[0])
    outs = [D._along_of(np.array([first[-1]]))[0]]
    succ = succ_from_paths(paths)
    tries = 0
    max_tries = max_tries or 300 * max(target, target_branches or 0)

    def done():
        if target_branches is not None:
            return n_branches(succ) >= target_branches
        return len(outs) >= target

    while not done() and tries < max_tries:
        tries += 1
        cand = [c for c in cells if not D.near_shore[c]]
        if sites == "downstream":
            w8 = np.array([D.phi[c] for c in cand]) ** 2 + 1e-6
            s = cand[rng.choice(len(cand), p=w8 / w8.sum())]
        else:
            s = cand[rng.integers(len(cand))]
        parent = next(p for p in paths if s in p)
        k = parent.index(s)
        if join:
            w = walk(D, s, rng, exclude=parent[:k + 1], join=cells - set(parent[:k + 1]))
        else:
            w = walk(D, s, rng, exclude=cells)
        if w is None or len(w) < 2:
            continue
        if D.near_shore[w[-1]]:
            a = D._along_of(np.array([w[-1]]))[0]
            if not join and min(abs(a - o) for o in outs) <= D.B:
                continue
            outs.append(a)
        new = parent[:k + 1] + w
        paths.append(new)
        cells.update(w)
        for u, v in zip(new[k:-1], new[k + 1:]):
            succ[u].add(v)
    return paths


if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    uniform = len(sys.argv) > 4 and sys.argv[4] == "uniform"
    p, r = pickle.load(open(src, "rb"))
    with open(dst, "wb") as f:
        pickle.dump((p, random_walk_null(p, r, seed, uniform)), f)
