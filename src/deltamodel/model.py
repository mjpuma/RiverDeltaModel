"""
Cellular model of river delta evolution with backwater hydraulics, avulsion and stratigraphy.

    from deltamodel import Params, run
    res = run(Params(tmax=110.0), seed=1)

Units: metres and seconds, with time in "effective years" (years of flood flow; the
intermittency I_tavg converts to calendar years).
"""
from dataclasses import dataclass, field
import numpy as np

from .physics import run_physics
from .geometry import GridDomain


@dataclass
class Params:
    """Model parameters. Defaults are those of the May 2007 code. Lengths in m, time in
    effective years unless noted."""
    domain: str = "rectangle"      # "rectangle", "semicircle", or "custom"
    xmax: int = 71                 # rectangle: cells across the delta
    ymax: int = 50                 # cells from source to shoreline (rectangle: the grid has
                                   # ymax + 1 rows; semicircle: the radius L in cells)
    imidx: int = 36                # rectangle: source column
    a: float = 100.0               # cell size, m
    Qw: float = 20.0               # water discharge, m3/s
    Qs: float = 0.0025             # sediment feed, m3/s
    tmax: float = 710.0            # run length
    teq: float = 110.0             # spin-up before statistics are collected
    dtmax: float = 0.0001          # time step
    dtmin: float = 1e-8
    dtredu: float = 0.5            # factor for time-step cuts when the bed would scour
    dtprint: float = 1.0           # interval of grid snapshots
    dtprint2: float = 0.001        # interval for averaging flow depth
    dtprint3: float = 0.1          # interval for the sediment flux series
    I_tavg: float = 0.05           # flood intermittency
    beta: float = 1.0              # avulsion threshold: superelevation relative to flow depth
    floodplain_fraction: float = 0.5   # floodplain deposition as a fraction of subsidence
    g: float = 9.81
    D: float = 0.0003              # grain size, m
    R: float = 1.65                # submerged specific gravity
    lam: float = 0.4               # porosity of deposits
    taustar_c: float = 0.0         # critical Shields stress
    n: float = 2.5                 # exponent of the transport relation
    alpha_r: float = 15.0          # Manning-Strickler coefficient
    nk: float = 2.0                # roughness height in grain diameters
    alpha_so: float = 11.25        # transport relation coefficients (Parker et al. 1998)
    alpha_sa: float = 1.5
    S_incise: float = 1e-6         # slope given to reaches that would otherwise be flat or reversed
    base_init: float = 50.0        # initial elevation at the shoreline, m
    H_down: float = 5.0            # flow depth at the shoreline, m
    sea_rise: float = 0.0          # sea-level rise, m per effective year scaled by I_tavg
    subside: float = 0.001         # subsidence, m/yr
    a_u: float = 1.0               # upwinding weight in the Exner equation
    small: float = 1e-7            # threshold for "flat" slopes (the Fortran's 10e-8)


def _consts(p: Params):
    f = float
    c = dict(
        a=float(p.a), Qw=float(p.Qw), Qs=f(p.Qs), tmax=float(p.tmax), teq=float(p.teq),
        dtmax=f(p.dtmax), dtmin=f(p.dtmin), dtredu=float(p.dtredu), dtprint=float(p.dtprint),
        dtprint2=f(p.dtprint2), dtprint3=f(p.dtprint3), I_tavg=f(p.I_tavg), beta=float(p.beta),
        g=f(p.g), D=f(p.D), R=f(p.R), lam=f(p.lam), taustar_c=float(p.taustar_c), n=float(p.n),
        alpha_r=float(p.alpha_r), nk=float(p.nk), alpha_so=f(p.alpha_so), alpha_sa=f(p.alpha_sa),
        S_incise=f(p.S_incise), base_init=float(p.base_init), H_down=float(p.H_down),
        sea_rise=float(p.sea_rise), subside=f(p.subside), a_u=float(p.a_u), small=f(p.small),
        k274=f(0.274), k565=f(0.565), half=f(0.5),
    )
    c["ks"] = c["nk"] * c["D"]
    c["pexp"] = 1.0 / 6.0
    # channel width from Church and Rood (1983)
    c["B"] = c["D"] * c["k274"] * (c["Qw"] / ((c["R"] * c["g"] * c["D"]) ** c["half"] * (c["D"] ** 2.0))) ** c["k565"]
    c["qw0"] = c["Qw"] / c["B"]
    c["qs0"] = c["Qs"] / c["B"]
    pe = c["pexp"]
    c["S_equil"] = ((c["R"] * ((c["Qs"] / (c["alpha_sa"] * c["alpha_so"]) / c["D"] / c["B"] / np.sqrt(c["R"] * c["g"] * c["D"])) ** (1 / c["n"])
                               + c["taustar_c"])) ** ((3 + 2 * pe) / (2 + 2 * pe))) \
        * (c["alpha_r"] ** (1 / (1 + pe))) * ((c["Qw"] / c["D"] / c["B"] / np.sqrt(c["g"] * c["D"])) ** (-1 / (1 + pe)))
    c["fine_dep"] = p.floodplain_fraction * c["subside"] / c["I_tavg"]
    c["sec_yr"] = 365.0 * 24.0 * 60.0 * 60.0
    return c


def geometry(p: Params, grid=None):
    """Grid of the run: (xmax, ymax, imidx, active, terminal), with active and terminal
    padded (index 0 and the last indices unused, as in the kernel).

    rectangle : the 2007 domain, xmax x (ymax + 1) cells; side walls are no-flow and the
                channel ends in the last row (the shoreline).
    semicircle: land within radius L = ymax cells of the source, which sits on the
                straight (landward) edge; the channel ends on the shoreline ring of cells
                at distance L to L + 1.5 cells, which it reaches by any route."""
    if p.domain == "custom":
        if not isinstance(grid, GridDomain):
            raise ValueError("custom domain requires a GridDomain")
        xmax, ny = grid.active.shape
        active, terminal, _ = grid.padded()
        return xmax, ny - 1, grid.source[0] + 1, active, terminal
    if grid is not None:
        raise ValueError("GridDomain requires Params(domain=\"custom\")")
    if p.domain == "rectangle":
        xmax, ymax, imidx = p.xmax, p.ymax, p.imidx
        active = np.zeros((xmax + 2, ymax + 3), dtype=np.int32)
        terminal = np.zeros_like(active)
        active[1:xmax + 1, 1:ymax + 2] = 1
        terminal[1:xmax + 1, ymax + 1] = 1
    elif p.domain == "semicircle":
        R = p.ymax
        xmax, ymax, imidx = 2 * R + 5, R + 2, R + 3
        ii, jj = np.meshgrid(np.arange(xmax + 2), np.arange(ymax + 3), indexing="ij")
        r = np.hypot(ii - imidx, jj - 1)
        inside = (ii >= 1) & (ii <= xmax) & (jj >= 1) & (jj <= ymax + 1)
        active = (inside & (r < R + 1.5)).astype(np.int32)
        terminal = (active.astype(bool) & (r >= R)).astype(np.int32)
    else:
        raise ValueError(f"unknown domain {p.domain!r}")
    return xmax, ymax, imidx, active, terminal


def initial_bed(p: Params = None, seed=None, rng=None, roughness=1.0, grid=None):
    """Initial bed: a plane at the equilibrium slope with random roughness of +-0.5 cell
    drop, as in the Fortran (i_etaflag = 0); in the semicircle the plane slopes radially
    from the source. Returns an (xmax, ymax + 1) array of the run's grid.

    roughness scales the random part. On domains much longer than the default 50 cells,
    the full roughness can leave reversed slopes in the first channel once it is cut to
    its normal depth, and the run stops at the first step; a smaller value avoids this."""
    p = p or Params()
    c = _consts(p)
    rng = rng or np.random.default_rng(seed)
    S = c["S_equil"]
    a = c["a"]
    xmax, ymax, imidx, _, _ = geometry(p, grid)
    if grid is not None:
        eta = np.zeros(grid.active.shape)
        land = grid.active & ~grid.shoreline
        eta[grid.active] = c["base_init"] + S * a * grid.distance[grid.active]
        eta[land] += roughness * S * a * (rng.random(np.count_nonzero(land)) - 0.5)
        return eta
    Lb = a * p.ymax
    eta = np.empty((xmax, ymax + 1))
    for i in range(xmax):
        for j in range(ymax + 1):
            temp = rng.random()
            if p.domain == "rectangle":
                eta[i, j] = c["base_init"] + S * Lb - S * a * ((j + 1) - 1.0) + roughness * (S * a * (temp - 0.5))
            else:
                r = np.hypot((i + 1) - imidx, j)
                eta[i, j] = c["base_init"] + S * a * (p.ymax - r) + roughness * (S * a * (temp - 0.5))
    return eta


@dataclass
class Result:
    """Results of a run. Grids are (xmax, ymax + 1), rows across the delta, columns from
    the source (column 0) to the shoreline."""
    params: Params
    t: float
    eta: np.ndarray                # final bed elevation, m
    levee: np.ndarray              # final levee (bank) elevation, m
    channel: np.ndarray            # final active channel cells (1)
    avulsions: np.ndarray          # (n, 3): time, x (m) and y (m) of each avulsion
    Havg: np.ndarray               # mean channel flow depth after spin-up, m
    visit_mean: np.ndarray         # mean duration of channel occupation (residence time) per cell
    visit_num: np.ndarray          # number of completed occupations per cell
    return_mean: np.ndarray        # mean time between successive channel arrivals per cell
    return_num: np.ndarray
    visit_series: np.ndarray       # (xmax, ymax + 1, nvis) individual occupation durations
    return_series: np.ndarray
    visits_dropped: int            # occupations beyond nvis that were counted but not stored
    depth_channel: np.ndarray      # thickness of channel deposits laid down after spin-up, m
    depth_overbank: np.ndarray     # thickness of overbank deposits laid down after spin-up, m
    n_channel_layers: np.ndarray   # number of separate channel bodies in each column
    strat_thickness: np.ndarray    # (xmax, ymax + 1, nlayers) layer thickness (layer 0 is the base elevation)
    strat_type: np.ndarray         # 0 initial, 1 overbank, 2 channel, -1 none
    strat_time: np.ndarray         # time each layer started
    top_layer: np.ndarray          # index of the top layer in each column
    qs_series: np.ndarray          # (n, 8) sediment flux in the channel at rows 2,5,10,20,25,30,40,50
    avulsion_index: np.ndarray = None   # position along the old channel (1 = source) of each avulsion
    path_log: np.ndarray = None    # (event, i, j), 1-based: cells of each new channel path (event -1: initial)
    land: np.ndarray = None        # cells of the delta plain (excludes the shoreline cells)
    shoreline: np.ndarray = None   # cells where the channel ends
    source: tuple = None           # (i, j) of the source cell, 0-based
    snapshots: dict = field(default_factory=dict)   # 'eta','levee','qs','H','channel' (n, xmax, ymax+1), 't'

    @property
    def num_avulsions(self):
        return self.avulsions.shape[0]


def run(p: Params = None, eta0=None, seed=None, save_snapshots=False, nvis=100,
        stratigraphy=True, grid=None, *, progress=None, progress_interval=30.,
        checkpoint=None, checkpoint_interval=300., resume=False, chunk_steps=1000):
    """Run the model.

    p        : Params (defaults: the May 2007 settings)
    grid     : GridDomain, required when p.domain == 'custom' (experimental)
    eta0     : initial bed, (xmax, ymax + 1); default initial_bed(p, seed)
    save_snapshots : keep the grid every dtprint (eta, levee, sediment flux, depth, channel)
    nvis     : number of individual visit durations stored per cell (the Fortran keeps 100)
    stratigraphy : False skips the stratigraphy bookkeeping (it does not affect the flow or
               the bed), which saves memory on large domains
    progress : optional callback receiving a progress dictionary (wall-clock ETA is approximate)
    checkpoint : optional path to a full numerical restart archive; resume=True loads it
    progress_interval, checkpoint_interval : wall-clock seconds between reports/saves
    chunk_steps : initial number of accepted-step attempts per compiled block
    """
    p = p or Params()
    xmax, ymax, imidx, active, terminal = geometry(p, grid)
    custom = grid is not None
    source_j = grid.source[1] + 1 if custom else 1
    rank = grid.padded()[2] if custom else np.zeros((1, 1))
    if custom and (not np.isfinite(p.a) or p.a <= 0):
        raise ValueError("cell size must be finite and positive")
    c = _consts(p)
    if eta0 is None:
        eta0 = initial_bed(p, seed, grid=grid, roughness=0.25 if custom else 1.0)
    eta0 = np.ascontiguousarray(eta0, dtype=float)
    if eta0.shape != (xmax, ymax + 1):
        raise ValueError(f"eta0 must be {(xmax, ymax + 1)} for this domain")
    if custom:
        if not np.isfinite(eta0[grid.active]).all():
            raise ValueError("active elevations must be finite")
        eta0 = np.where(grid.active, eta0, 0.0)
    out = run_physics(
        eta0, active, terminal, xmax, ymax, imidx, c["a"], c["qw0"], c["qs0"], c["B"],
        c["tmax"], c["teq"], c["dtmax"], c["dtmin"], c["dtredu"], c["dtprint"], c["dtmax"],
        c["dtprint2"], c["dtprint2"], c["dtprint3"], c["dtprint3"], c["I_tavg"], c["sec_yr"],
        c["beta"], c["g"], c["D"], c["R"], c["lam"], c["taustar_c"], c["n"], c["alpha_r"],
        c["ks"], c["alpha_so"], c["alpha_sa"], c["S_incise"], c["H_down"], c["sea_rise"],
        c["subside"], c["fine_dep"], c["a_u"], c["small"], bool(save_snapshots),
        (4 if custom else 256), int(nvis), bool(stratigraphy),
        custom, source_j, rank, progress=progress, progress_interval=progress_interval,
        checkpoint=checkpoint, checkpoint_interval=checkpoint_interval, resume=resume,
        chunk_steps=chunk_steps)
    (status, t, num_avul, num_act, eta, levee, latbond, top_lay, avul, strat, styp, stim, Havg,
     visit, vnum, visit2, vnum2, Tv, Tv2, vover, dch, dov, nchl, qout, snap, snap_t, nsnap, avul_ind, hist) = out
    if status != 0:
        raise RuntimeError(f"time step fell below dtmin at t = {t:.6f}")
    X, Y = xmax, ymax + 1
    g2 = lambda A: A[1:X + 1, 1:Y + 1].copy()
    res = Result(
        params=p, t=t, eta=g2(eta), levee=g2(levee), channel=g2(latbond),
        avulsions=avul, Havg=g2(Havg), visit_mean=g2(visit), visit_num=g2(vnum),
        return_mean=g2(visit2), return_num=g2(vnum2),
        visit_series=Tv[1:X + 1, 1:Y + 1, 1:].copy(), return_series=Tv2[1:X + 1, 1:Y + 1, 1:].copy(),
        visits_dropped=int(vover), depth_channel=g2(dch), depth_overbank=g2(dov),
        n_channel_layers=g2(nchl), strat_thickness=strat[1:X + 1, 1:Y + 1, 1:].copy(),
        strat_type=styp[1:X + 1, 1:Y + 1, 1:].copy(), strat_time=stim[1:X + 1, 1:Y + 1, 1:].copy(),
        top_layer=g2(top_lay) - 1, qs_series=qout[1:].copy(),
        avulsion_index=avul_ind, path_log=hist,
        land=(active[1:X + 1, 1:Y + 1] == 1) & (terminal[1:X + 1, 1:Y + 1] == 0),
        shoreline=terminal[1:X + 1, 1:Y + 1] == 1, source=(imidx - 1, source_j - 1),
    )
    if custom:
        # Fixed downstream row flux probes have no geographical meaning here.
        res.qs_series = np.empty((0, 8))
        res.top_layer[~grid.active] = -1
    if save_snapshots:
        names = ["eta", "levee", "qs", "H", "channel"]
        res.snapshots = {nm: snap[:, q, 1:X + 1, 1:Y + 1].copy() for q, nm in enumerate(names)}
        res.snapshots["t"] = snap_t
    return res
