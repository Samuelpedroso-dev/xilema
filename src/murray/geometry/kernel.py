"""Murray's own geometry interface. Every module talks to this, never to a kernel library directly.

The default backend is PicoGK through PicoPie (sparse OpenVDB level sets). Another backend, for example the official
PicoGK in C#, can be plugged in by implementing the same protocol. See BIBLIA.md chapter 11.5.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Protocol

Vec3 = tuple[float, float, float]


@dataclass(frozen=True)
class Beam:
    """A capsule with a different radius at each end. Murray's law tapers are made of these."""
    a: Vec3
    b: Vec3
    ra: float
    rb: float


class Solid(Protocol):
    def union(self, other: Solid) -> Solid: ...
    def subtract(self, other: Solid) -> Solid: ...
    def offset(self, mm: float) -> Solid: ...
    def smooth(self, mm: float) -> Solid: ...
    def volume_mm3(self) -> float: ...
    def save_stl(self, path: str) -> MeshInfo: ...


@dataclass
class MeshInfo:
    path: str
    triangles: int
    vertices: int
    watertight: bool
    winding_consistent: bool
    volume_mm3: float


class Kernel(Protocol):
    voxel_mm: float
    def beams(self, beams: Sequence[Beam]) -> Solid: ...
    def box(self, lo: Vec3, hi: Vec3, round_mm: float = 0.0) -> Solid: ...
