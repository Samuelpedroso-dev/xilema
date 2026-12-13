"""Vascular morphogenesis on the plate graph.

Three biological mechanisms, each documented in BIBLIA.md chapter 9.
* Physarum adaptation (Tero et al. 2010). Conductance follows carried flow raised to gamma.
* Conducted metabolic response (Pries, Secomb, Gaehtgens 1998). Tissue deficit travels up and down vessels.
* Arterial and venous trees serving distributed demand, with Murray volume budget and apoptosis.

Port of web/engine.js with identical order of operations.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numba import njit

from murray.physics.network import (
    Case,
    Metrics,
    State,
    _apply_lap,
    _cg,
    _order_desc,
    edge_conductance,
    evaluate,
    make_state,
    project,
    solve_flow,
    solve_heat,
)
from murray.util.rng import XorShift, gauss

GENES = ["gamma", "beta", "delta", "treeW", "heatW", "tempW", "pexp", "eta"]


@dataclass
class Params:
    gamma: float
    beta: float
    delta: float
    treeW: float
    heatW: float
    tempW: float
    pexp: float
    eta: float


def decode(g) -> Params:
    return Params(gamma=0.05 + 1.25 * g[0], beta=12 * g[1], delta=0.5 + 0.49 * g[2], treeW=2 * g[3] * g[3],
                  heatW=3 * g[4], tempW=3 * g[5], pexp=1 + 4 * g[6], eta=0.05 + 0.55 * g[7])


@njit(cache=True)
def _conducted(order, deg, adj, eA, eB, q, M, delta):
    N = M.shape[0]
    E = q.shape[0]
    Sd = np.zeros(N)
    Su = np.zeros(N)
    qin = np.zeros(N)
    qout = np.zeros(N)
    for e in range(E):
        qe = q[e]
        if qe > 0:
            qout[eA[e]] += qe
            qin[eB[e]] += qe
        elif qe < 0:
            qout[eB[e]] -= qe
            qin[eA[e]] -= qe
    for i in order:
        acc = 0.0
        for k in range(deg[i], deg[i + 1]):
            e = adj[k]
            qe = q[e]
            if eB[e] == i and qe > 0:
                acc += qe * Sd[eA[e]]
            elif eA[e] == i and qe < 0:
                acc -= qe * Sd[eB[e]]
        Sd[i] = M[i] + (delta * acc / qin[i] if qin[i] > 0 else 0.0)
    for n in range(N - 1, -1, -1):
        i = order[n]
        acc = 0.0
        for k in range(deg[i], deg[i + 1]):
            e = adj[k]
            qe = q[e]
            if eA[e] == i and qe > 0:
                acc += qe * Su[eB[e]]
            elif eB[e] == i and qe < 0:
                acc -= qe * Su[eA[e]]
        Su[i] = M[i] + (delta * acc / qout[i] if qout[i] > 0 else 0.0)
    sig = np.zeros(E)
    m = 0.0
    for e in range(E):
        if q[e] >= 0:
            up, dn = eA[e], eB[e]
        else:
            up, dn = eB[e], eA[e]
        sig[e] = Su[dn] + Sd[up]
        m += sig[e]
    m = m / E
    if m == 0.0:
        m = 1.0
    for e in range(E):
        sig[e] /= m
    return sig


def conducted(C: Case, S: State, M: np.ndarray, delta: float) -> np.ndarray:
    return _conducted(_order_desc(S.p), C.deg, C.adj, C.eA, C.eB, S.q, M, delta)


def solve_potential(C: Case, D: np.ndarray, src: np.ndarray, fixed: np.ndarray, fixed_val: np.ndarray, x: np.ndarray) -> None:
    diag = np.zeros(C.N)
    np.add.at(diag, C.eA, D)
    np.add.at(diag, C.eB, D)
    eps = float(D.max()) * 1e-10
    diag += eps
    x[fixed] = fixed_val[fixed]
    diag0 = np.full(C.N, eps)
    Ap = np.zeros(C.N)
    _apply_lap(x, D, C.eA, C.eB, diag0, Ap)
    b = np.where(fixed, 0.0, src - Ap)
    dxv = np.zeros(C.N)
    _cg(D, C.eA, C.eB, diag0, b, dxv, diag, 1e-4, 2 * C.N, fixed)
    x[~fixed] += dxv[~fixed]


class Grower:
    """Grows the channel network step by step. Each step is one round of vessel adaptation."""

    def __init__(self, C: Case, genome, lam: float, seed: int = 7, total: int = 30):
        self.C, self.par, self.lam, self.total = C, decode(genome), lam, total
        self.S = make_state(C)
        self.iter = 0
        rng = XorShift(seed or 7)
        self.S.w = np.array([0.8 + 0.4 * rng() for _ in range(C.E)])
        project(C, self.S.w)
        self.floor = 0.1 * C.wmin
        self.pa = np.zeros(C.N)
        self.pv = np.zeros(C.N)
        self.zeros = np.zeros(C.N)
        qs = float(C.Q.sum())
        self.heat = C.Q / (qs or 1)

    def step(self) -> bool:
        C, S, P = self.C, self.S, self.par
        N, E = C.N, C.E
        D = edge_conductance(np.maximum(S.w, self.floor), C.dx)
        wsave = S.w
        S.w = np.maximum(S.w, self.floor)
        solve_flow(C, S, 1e-6)
        if S.ok:
            solve_heat(C, S, 4, 2e-2, 1e-5)
        S.w = wsave
        Tmin, Tmax = float(S.Ts.min()), float(S.Ts.max())
        span = max(1e-9, Tmax - Tmin)
        hyp = ((S.Ts - Tmin) / span) ** P.pexp
        demand = 0.15 / N + P.heatW * self.heat + P.tempW * hyp / N * 4
        demand = demand / demand.sum()
        solve_potential(C, D, -demand, C.is_in, self.zeros, self.pa)
        solve_potential(C, D, demand, C.is_out, self.zeros, self.pv)
        V = hyp
        ft = np.abs(D * (self.pa[C.eA] - self.pa[C.eB])) + np.abs(D * (self.pv[C.eA] - self.pv[C.eB]))
        qr = float(np.abs(S.q).sum()) / E or 1.0
        tr = float(ft.sum()) / E or 1.0
        sig = conducted(C, S, V, P.delta) if S.ok else np.zeros(E)
        F = (np.abs(S.q) / qr * (1 + P.beta * sig) + P.treeW * ft / tr) ** P.gamma
        Fm = float(F.sum()) / E
        target = C.budget / C.dx / E
        S.w = (1 - P.eta) * S.w + P.eta * target * F / Fm
        ramp = min(1.0, self.iter / (0.75 * self.total))
        thr = self.floor + (C.wmin - self.floor) * ramp * ramp
        for _ in range(3):
            project(C, S.w)
            S.w[S.w < thr] = 0.0
        self.iter += 1
        return True

    def finalize(self) -> Metrics:
        C, S = self.C, self.S
        for _ in range(3):
            S.w[S.w < C.wmin] = 0.0
            project(C, S.w)
            solve_flow(C, S)
            if not S.ok:
                break
            qm = float(np.abs(S.q).max())
            dead = (S.w > 0) & (np.abs(S.q) < 2e-3 * qm)
            S.w[dead] = 0.0
            project(C, S.w)
            if not dead.any():
                break
        S.w[S.w < C.wmin] = 0.0
        return evaluate(C, S, self.lam)


@dataclass
class GrowResult:
    m: Metrics
    S: State
    g: list[float] | None = None
    evals: int = 1


def grow(C: Case, genome, lam: float, iters: int = 30, seed: int = 7) -> GrowResult:
    g = Grower(C, genome, lam, seed, iters)
    for _ in range(iters):
        if not g.step():
            break
    return GrowResult(m=g.finalize(), S=g.S, g=list(genome))


def optimize(C: Case, lam: float, pop: int = 8, gens: int = 6, iters: int = 40, start=None, sigma: float = 0.25,
             seed: int = 11, log: list | None = None) -> GrowResult:
    """Small evolution strategy over the genome, as in v0 (CMA-lite with pull toward the best)."""
    rng = XorShift(seed or 11)
    D = len(GENES)
    mean = list(start) if start is not None else [0.5] * D
    best = grow(C, mean, lam, iters)
    best.g = list(mean)
    if log is not None:
        log.append((list(mean), best.m.J, best.m.Tmax, best.m.dpkPa))
    evals = 1
    sig = sigma
    for _ in range(gens):
        cand = []
        for _ in range(pop):
            g = [min(1.0, max(0.0, v + sig * gauss(rng))) for v in mean]
            r = grow(C, g, lam, iters)
            evals += 1
            if log is not None:
                log.append((g, r.m.J, r.m.Tmax, r.m.dpkPa))
            cand.append(r)
            if r.m.J < best.m.J:
                best = r
        cand.sort(key=lambda r: r.m.J)
        mu = max(2, pop >> 1)
        mean = [sum(cand[k].g[d] for k in range(mu)) / mu for d in range(D)]
        mean = [0.7 * mean[d] + 0.3 * best.g[d] for d in range(D)]
        sig *= 0.8
    best.evals = evals
    return best


def genome_ok(m: Metrics) -> bool:
    return m.ok and not math.isnan(m.Tmax)
