"""Learned cost model and designer from v0.

The model ranks growth genomes for a given plate. The designer scores thousands of candidates with it and keeps
the best. Weights are the v0 numpy MLP stored in experiments/v0/dados/weights.json.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from murray.spec.schema import PlateSpec
from murray.util.rng import XorShift, gauss

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]


def features(spec: PlateSpec) -> list[float]:
    """8 by 6 normalised heat map plus ports, flow, objective weight, aspect, channel fraction, flux, source count."""
    gx, gy = 8, 6
    f = [0.0] * (gx * gy)
    Pt = 0.0
    for s in spec.sources:
        Pt += s.P
        for y in range(gy):
            for x in range(gx):
                cx, cy = (x + 0.5) / gx, (y + 0.5) / gy
                ox = max(0.0, min(s.x + s.w / 2, cx + 0.5 / gx) - max(s.x - s.w / 2, cx - 0.5 / gx))
                oy = max(0.0, min(s.y + s.h / 2, cy + 0.5 / gy) - max(s.y - s.h / 2, cy - 0.5 / gy))
                f[y * gx + x] += s.P * ox * oy / (s.w * s.h)
    f = [v / (Pt or 1) for v in f]
    qflux = Pt / (spec.W * spec.H) / 1e4
    f += [spec.inlet, spec.outlet, math.log(spec.flow_lpm), math.log(spec.lam + 0.05), spec.H / spec.W, spec.phi * 5,
          math.log(qflux + 1e-3), len(spec.sources) / 4]
    return f


@dataclass
class CostModel:
    mu: np.ndarray
    sd: np.ndarray
    layers: list[tuple[np.ndarray, np.ndarray]]
    ymu: float
    ysd: float

    @classmethod
    def load(cls, path: str | Path) -> CostModel:
        d = json.loads(Path(path).read_text())
        layers = [(np.array(L["W"], dtype=np.float64), np.array(L["b"], dtype=np.float64)) for L in d["layers"]]
        return cls(np.array(d["mu"]), np.array(d["sd"]), layers, float(d["ymu"]), float(d["ysd"]))

    def __call__(self, X: np.ndarray) -> np.ndarray:
        """Batched prediction. X has one row per (features + genome)."""
        h = (np.atleast_2d(X) - self.mu) / self.sd
        for i, (W, b) in enumerate(self.layers):
            h = h @ W + b
            if i < len(self.layers) - 1:
                h = np.tanh(h)
        return h[:, 0] * self.ysd + self.ymu


def halton(i: int, b: int) -> float:
    f, r = 1.0, 0.0
    while i > 0:
        f /= b
        r += f * (i % b)
        i //= b
    return r


def design(model: CostModel, spec: PlateSpec, n: int = 2048, top: int = 1) -> list[list[float]]:
    """Scores n quasi random genomes plus 256 local refinements. Returns the best `top` genomes."""
    f = np.array(features(spec))
    cands = [[halton(i, p) for p in PRIMES] for i in range(1, n + 1)]
    y = model(np.hstack([np.tile(f, (len(cands), 1)), np.array(cands)]))
    order = list(np.argsort(y, kind="stable"))
    best = cands[order[0]]
    best_y = float(y[order[0]])
    rng = XorShift(99)
    extra = []
    for _ in range(256):
        g = [min(1.0, max(0.0, v + 0.08 * gauss(rng))) for v in best]
        yy = float(model(np.hstack([f, g]))[0])
        extra.append((yy, g))
        if yy < best_y:
            best_y, best = yy, g
    pool = sorted([(float(y[i]), cands[i]) for i in order[:top * 4]] + extra, key=lambda t: t[0])
    out = [best]
    for _, g in pool:
        if len(out) >= top:
            break
        if all(max(abs(a - b) for a, b in zip(g, o)) > 0.05 for o in out):
            out.append(g)
    return out
