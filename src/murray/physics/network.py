"""Fast physics layer: laminar network flow and conduction coupled to convection on a 2D plate.

Line-by-line port of the v0 JavaScript engine (web/engine.js). Same algorithms, same tolerances,
same iteration order, so the Python and browser engines produce the same designs.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from numba import njit

from murray.spec.schema import PlateSpec

# physical constants of the reduced model (aluminium plate, water coolant)
K_PLATE = 167.0      # W/mK, aluminium 6061
T_PLATE = 0.003      # m
DEPTH = 0.002        # channel depth, m
MU, RHO, CP, KF, NU = 0.89e-3, 997.0, 4180.0, 0.6, 4.36
H_AMB = 10.0         # W/m2K natural convection on both faces


def js_round(x: float) -> int:
    """Math.round of JavaScript (halves go up), Python's round is banker's rounding."""
    return int(math.floor(x + 0.5))


@dataclass
class Case:
    spec: PlateSpec
    nx: int
    ny: int
    N: int
    dx: float
    W: float
    H: float
    Q: np.ndarray
    E: int
    eA: np.ndarray
    eB: np.ndarray
    deg: np.ndarray
    adj: np.ndarray
    is_in: np.ndarray
    is_out: np.ndarray
    in_y: int
    out_y: int
    budget: float
    wmax: float
    wmin: float
    flow: float
    p_total: float


@dataclass
class State:
    w: np.ndarray
    p: np.ndarray
    Ts: np.ndarray
    Tf: np.ndarray
    q: np.ndarray
    G: np.ndarray
    wc: np.ndarray
    dp: float = 0.0
    ok: bool = False


@dataclass
class Metrics:
    ok: bool
    J: float
    Tmax: float = math.nan
    spread: float = math.nan
    Tsrc: float = math.nan
    dpkPa: float = math.nan
    pumpmW: float = math.nan
    area_mm2: float = math.nan
    Tout: float = math.nan
    captured: float = math.nan
    extra: dict = field(default_factory=dict)


def build_case(spec: PlateSpec, nx: int = 48) -> Case:
    W, H = spec.W, spec.H
    dx = W / nx
    ny = max(16, min(64, js_round(H / dx)))
    N = nx * ny
    Q = np.zeros(N)
    for s in spec.sources:
        x0, x1 = (s.x - s.w / 2) * nx, (s.x + s.w / 2) * nx
        y0, y1 = (s.y - s.h / 2) * ny, (s.y + s.h / 2) * ny
        cov, area = [], 0.0
        for y in range(max(0, math.floor(y0)), min(ny, math.ceil(y1))):
            for x in range(max(0, math.floor(x0)), min(nx, math.ceil(x1))):
                ox = min(x + 1, x1) - max(x, x0)
                oy = min(y + 1, y1) - max(y, y0)
                if ox > 0 and oy > 0:
                    cov.append((y * nx + x, ox * oy))
                    area += ox * oy
        for i, a in cov:
            Q[i] += s.P * a / area
    E = (nx - 1) * ny + nx * (ny - 1)
    eA = np.empty(E, np.int64)
    eB = np.empty(E, np.int64)
    k = 0
    for y in range(ny):
        for x in range(nx - 1):
            eA[k], eB[k] = y * nx + x, y * nx + x + 1
            k += 1
    for y in range(ny - 1):
        for x in range(nx):
            eA[k], eB[k] = y * nx + x, (y + 1) * nx + x
            k += 1
    deg = np.zeros(N + 1, np.int64)
    np.add.at(deg, eA + 1, 1)
    np.add.at(deg, eB + 1, 1)
    deg = np.cumsum(deg)
    adj = np.empty(2 * E, np.int64)
    fill = deg[:N].copy()
    for e in range(E):
        adj[fill[eA[e]]] = e
        fill[eA[e]] += 1
        adj[fill[eB[e]]] = e
        fill[eB[e]] += 1

    def port_rows(frac: float) -> list[int]:
        c = js_round(frac * (ny - 1))
        out: list[int] = []
        for d in (-1, 0, 1):
            y = min(ny - 1, max(0, c + d))
            if y not in out:
                out.append(y)
        return out

    is_in = np.zeros(N, np.bool_)
    is_out = np.zeros(N, np.bool_)
    for y in port_rows(spec.inlet):
        is_in[y * nx] = True
    for y in port_rows(spec.outlet):
        is_out[y * nx + nx - 1] = True
    return Case(spec=spec, nx=nx, ny=ny, N=N, dx=dx, W=W, H=ny * dx, Q=Q, E=E, eA=eA, eB=eB, deg=deg, adj=adj,
                is_in=is_in, is_out=is_out, in_y=js_round(spec.inlet * (ny - 1)), out_y=js_round(spec.outlet * (ny - 1)),
                budget=spec.phi * W * H, wmax=0.8 * dx, wmin=0.3e-3, flow=spec.flow_lpm / 60000,
                p_total=sum(s.P for s in spec.sources))


def make_state(C: Case) -> State:
    z = lambda n: np.zeros(n)  # noqa: E731
    return State(w=z(C.E), p=z(C.N), Ts=z(C.N), Tf=z(C.N), q=z(C.E), G=z(C.N), wc=z(C.N))


def edge_conductance(w: np.ndarray, L: float) -> np.ndarray:
    """Hydraulic conductance of a rectangular slot w by DEPTH over length L, zero where w is zero."""
    a = np.minimum(w, DEPTH)
    b = np.maximum(w, DEPTH)
    g = a ** 3 * b / (12 * MU * L) * (1 - 0.63 * a / b)
    return np.where(w > 0, g, 0.0)


# ---------------------------------------------------------------- numba kernels
@njit(cache=True)
def _apply_lap(v, D, eA, eB, diag0, out):
    for i in range(v.shape[0]):
        out[i] = diag0[i] * v[i]
    for e in range(eA.shape[0]):
        a = eA[e]
        b = eB[e]
        f = D[e] * (v[a] - v[b])
        out[a] += f
        out[b] -= f


@njit(cache=True)
def _cg(D, eA, eB, diag0, b, x, diag, tol, max_it, fixed):
    """Jacobi preconditioned CG, identical to the JS cg(). diag0 is the diagonal shift term."""
    n = b.shape[0]
    r = np.zeros(n)
    z = np.zeros(n)
    p = np.zeros(n)
    Ap = np.zeros(n)
    _apply_lap(x, D, eA, eB, diag0, Ap)
    bn = 0.0
    for i in range(n):
        r[i] = 0.0 if fixed[i] else b[i] - Ap[i]
        bn += b[i] * b[i]
    bn = math.sqrt(bn)
    if bn == 0.0:
        bn = 1.0
    for i in range(n):
        z[i] = r[i] / diag[i]
        p[i] = z[i]
    rz = 0.0
    for i in range(n):
        rz += r[i] * z[i]
    it = 0
    while it < max_it:
        _apply_lap(p, D, eA, eB, diag0, Ap)
        for i in range(n):
            if fixed[i]:
                Ap[i] = 0.0
        pAp = 0.0
        for i in range(n):
            pAp += p[i] * Ap[i]
        if pAp <= 0:
            break
        a = rz / pAp
        rn = 0.0
        for i in range(n):
            x[i] += a * p[i]
            r[i] -= a * Ap[i]
            rn += r[i] * r[i]
        if math.sqrt(rn) / bn < tol:
            break
        for i in range(n):
            z[i] = r[i] / diag[i]
        rz2 = 0.0
        for i in range(n):
            rz2 += r[i] * z[i]
        beta = rz2 / rz
        rz = rz2
        for i in range(n):
            p[i] = z[i] + beta * p[i]
        it += 1
    return it


@njit(cache=True)
def _coolant_sweep(order, is_in, deg, adj, eA, eB, q, Tf, Ts, G, Cin, rcp):
    for i in order:
        if is_in[i]:
            Tf[i] = 0.0
            continue
        acc = 0.0
        for k in range(deg[i], deg[i + 1]):
            e = adj[k]
            qe = q[e]
            if eB[e] == i and qe > 0:
                acc += rcp * qe * Tf[eA[e]]
            elif eA[e] == i and qe < 0:
                acc += -rcp * qe * Tf[eB[e]]
        den = Cin[i] + G[i]
        Tf[i] = (acc + G[i] * Ts[i]) / den if den > 0 else 0.0


def _order_desc(p: np.ndarray) -> np.ndarray:
    """Cells by descending pressure, ties in index order, as the stable JS sort."""
    return np.argsort(-p, kind="stable")


# ---------------------------------------------------------------- solvers
def solve_flow(C: Case, S: State, tol: float | None = None) -> None:
    D = edge_conductance(S.w, C.dx)
    Dref = float(D.max()) if D.size else 0.0
    if Dref == 0:
        S.ok = False
        return
    eps = Dref * 1e-9
    diag = np.zeros(C.N)
    np.add.at(diag, C.eA, D)
    np.add.at(diag, C.eB, D)
    diag += eps
    fixed = C.is_in | C.is_out
    p = S.p
    p[C.is_in] = 1.0
    p[C.is_out & ~C.is_in] = 0.0
    diag0 = np.full(C.N, eps)
    Ap = np.zeros(C.N)
    _apply_lap(p, D, C.eA, C.eB, diag0, Ap)
    b = np.where(fixed, 0.0, -Ap)
    dpv = np.zeros(C.N)
    _cg(D, C.eA, C.eB, diag0, b, dpv, diag, tol or 1e-10, 4 * C.N, fixed)
    p[~fixed] += dpv[~fixed]
    q = D * (p[C.eA] - p[C.eB])
    ina, inb = C.is_in[C.eA], C.is_in[C.eB]
    Qin = q[ina & ~inb].sum() - q[inb & ~ina].sum()
    if not Qin > 0:
        S.ok = False
        S.q[:] = q
        return
    s = C.flow / Qin
    S.q[:] = q * s
    S.dp = s
    S.ok = True


def solve_heat(C: Case, S: State, outer_max: int, tol: float, cg_tol: float | None = None) -> int:
    kc = K_PLATE * T_PLATE
    g_amb = 2 * H_AMB * C.dx * C.dx
    d = DEPTH
    # per-cell channel width: max over incident edges
    we = S.w[C.adj]
    wm = np.maximum.reduceat(we, C.deg[:-1]) if C.N else we
    S.wc[:] = wm
    with np.errstate(divide="ignore", invalid="ignore"):
        Dh = 2 * wm * d / (wm + d)
        h = NU * KF / Dh
        S.G[:] = np.where(wm > 0, h * (wm + 2 * d) * C.dx, 0.0)
    rcp = RHO * CP
    Cin = np.zeros(C.N)
    pos, neg = S.q > 0, S.q < 0
    np.add.at(Cin, C.eB[pos], rcp * S.q[pos])
    np.add.at(Cin, C.eA[neg], -rcp * S.q[neg])
    order = _order_desc(S.p)
    diag = np.zeros(C.N)
    np.add.at(diag, C.eA, kc)
    np.add.at(diag, C.eB, kc)
    diag += S.G + g_amb
    Dk = np.full(C.E, kc)
    diag0 = S.G + g_amb
    no_fixed = np.zeros(C.N, np.bool_)
    it = 0
    while it < outer_max:
        _coolant_sweep(order, C.is_in, C.deg, C.adj, C.eA, C.eB, S.q, S.Tf, S.Ts, S.G, Cin, rcp)
        rhs = C.Q + S.G * S.Tf
        old = S.Ts.copy()
        _cg(Dk, C.eA, C.eB, diag0, rhs, S.Ts, diag, cg_tol or 1e-9, 3 * C.N, no_fixed)
        if np.max(np.abs(S.Ts - old)) < tol:
            break
        it += 1
    return it


def metrics(C: Case, S: State, lam: float) -> Metrics:
    if not S.ok:
        return Metrics(ok=False, J=1e9)
    Ts = S.Ts
    Tmax, Tmin = float(Ts.max()), float(Ts.min())
    hot = C.Q > 0
    sumQ = float(C.Q[hot].sum())
    Tsrc = float((C.Q[hot] * Ts[hot]).sum() / sumQ) if sumQ else 0.0
    area = float(S.w.sum() * C.dx)
    dpkPa = S.dp / 1000
    pump = S.dp * C.flow
    a, b, q = C.eA, C.eB, S.q
    m1 = C.is_out[b] & ~C.is_out[a] & (q > 0)
    m2 = C.is_out[a] & ~C.is_out[b] & (q < 0)
    Hout = float((q[m1] * S.Tf[a[m1]]).sum() + (-q[m2] * S.Tf[b[m2]]).sum())
    Qo = float(q[m1].sum() - q[m2].sum())
    Tout = Hout / Qo if Qo > 0 else 0.0
    heat = RHO * CP * C.flow * Tout
    return Metrics(ok=True, J=Tmax + lam * dpkPa, Tmax=Tmax, spread=Tmax - Tmin, Tsrc=Tsrc, dpkPa=dpkPa,
                   pumpmW=pump * 1000, area_mm2=area * 1e6, Tout=Tout, captured=heat / C.p_total)


def evaluate(C: Case, S: State, lam: float) -> Metrics:
    solve_flow(C, S)
    if not S.ok:
        return Metrics(ok=False, J=1e9)
    S.Ts[:] = 0
    S.Tf[:] = 0
    solve_heat(C, S, 60, 1e-4)
    return metrics(C, S, lam)


def project(C: Case, w: np.ndarray) -> None:
    """Scale widths so the channel planform area equals the budget, clipping at the printable maximum."""
    target = C.budget / C.dx
    for _ in range(6):
        s = float(w.sum())
        if s <= 0:
            return
        f = target / s
        w *= f
        clipped = bool((w > C.wmax).any())
        np.minimum(w, C.wmax, out=w)
        if not clipped and abs(f - 1) < 1e-6:
            return
