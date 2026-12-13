"""Conventional cold plate layouts used as baselines: serpentine and parallel channels with manifolds.

Each is optimised over its channel count, so the comparison is always against the best conventional design.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from murray.physics.network import Case, Metrics, State, evaluate, js_round, make_state


def edge_index(C: Case, a: int, b: int) -> int:
    if a > b:
        a, b = b, a
    ya, xa = divmod(a, C.nx)
    if b == a + 1:
        return ya * (C.nx - 1) + xa
    return (C.nx - 1) * C.ny + ya * C.nx + xa


def _sign(v: int) -> int:
    return (v > 0) - (v < 0)


def raster_path(C: Case, pts: list[tuple[int, int]], w: float, out: np.ndarray) -> None:
    for k in range(len(pts) - 1):
        x0, y0 = pts[k]
        x1, y1 = pts[k + 1]
        while x0 != x1 or y0 != y1:
            nx0 = x0 + _sign(x1 - x0) * (x0 != x1)
            ny0 = y0 + (_sign(y1 - y0) if x0 == x1 else 0)
            e = edge_index(C, y0 * C.nx + x0, ny0 * C.nx + nx0)
            out[e] = max(out[e], w)
            x0, y0 = nx0, ny0


def _rows(C: Case, n: int) -> list[int]:
    m = 1
    return [js_round(m + (C.ny - 1 - 2 * m) * (0.5 if n == 1 else k / (n - 1))) for k in range(n)]


def serpentine(C: Case, passes: int) -> np.ndarray:
    nx = C.nx
    ys = _rows(C, passes)
    pts = [(0, C.in_y), (0, ys[0]), (1, ys[0])]
    for k in range(passes):
        xr = nx - 2 if k % 2 == 0 else 1
        pts.append((xr, ys[k]))
        if k + 1 < passes:
            pts.append((xr, ys[k + 1]))
    pts += [(nx - 1, ys[passes - 1]), (nx - 1, C.out_y)]
    w = np.zeros(C.E)
    raster_path(C, pts, 1, w)
    L = w.sum()
    width = min(C.wmax, C.budget / (L * C.dx))
    return w * width


def parallel(C: Case, n: int) -> np.ndarray:
    nx = C.nx
    ys = _rows(C, n)
    chan, man = np.zeros(C.E), np.zeros(C.E)
    for y in ys:
        raster_path(C, [(1, y), (nx - 2, y)], 1, chan)
    for path in ([(0, C.in_y), (1, C.in_y)], [(1, ys[0]), (1, ys[n - 1])], [(nx - 2, ys[0]), (nx - 2, ys[n - 1])],
                 [(nx - 2, C.out_y), (nx - 1, C.out_y)], [(1, C.in_y), (1, ys[0])], [(nx - 2, C.out_y), (nx - 2, ys[0])],
                 [(1, C.in_y), (1, ys[n - 1])], [(nx - 2, C.out_y), (nx - 2, ys[n - 1])]):
        raster_path(C, path, 1, man)
    is_m = man > 0
    is_c = (chan > 0) & ~is_m
    Lm, Lc = int(is_m.sum()), int(is_c.sum())
    wc = C.budget / ((Lc + 2 * Lm) * C.dx)
    wm = min(C.wmax, 2 * wc)
    wc = min(C.wmax, (C.budget / C.dx - wm * Lm) / Lc)
    return np.where(is_m, wm, np.where(is_c, wc, 0.0))


@dataclass
class Baseline:
    kind: str
    n: int
    m: Metrics
    S: State


def best_baseline(C: Case, kind: str, lam: float) -> Baseline | None:
    best: Baseline | None = None
    counts = [3, 5, 7, 9, 11, 13, 15] if kind == "serp" else [4, 6, 8, 10, 12, 14, 16, 20]
    for n in counts:
        if n > C.ny - 2:
            continue
        S = make_state(C)
        S.w = serpentine(C, n) if kind == "serp" else parallel(C, n)
        m = evaluate(C, S, lam)
        if m.ok and (best is None or m.J < best.m.J):
            best = Baseline(kind, n, m, S)
    return best
