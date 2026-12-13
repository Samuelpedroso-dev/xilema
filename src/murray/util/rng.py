"""Deterministic xorshift generator, bit compatible with makeRng in web/engine.js."""
from __future__ import annotations

import math

M32 = 0xFFFFFFFF


class XorShift:
    def __init__(self, seed: int):
        self.s = (seed & M32) or 1

    def __call__(self) -> float:
        s = self.s
        s ^= (s << 13) & M32
        s ^= s >> 17
        s ^= (s << 5) & M32
        self.s = s & M32
        return self.s / 4294967296


def gauss(rng: XorShift) -> float:
    u = 0.0
    while u == 0.0:
        u = rng()
    v = rng()
    return math.sqrt(-2 * math.log(u)) * math.cos(2 * math.pi * v)
