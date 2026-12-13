"""Regeneratively cooled rocket chamber built directly in 3D.

The physics runs on the unrolled wall (x along the axis from the nozzle exit, y around the
circumference, z through the wall). Here every point of that plate is wrapped back onto the
real contour, so channels and Murray manifolds hug the chamber helically instead of being bent
after the fact. The part stands on its injector flange, which is also the print base.
"""
from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import trimesh

from murray.geometry.coldplate import (
    BuiltPart,
    PlateGeometryOptions,
    _assemble,
    murray_trees,
    network_beams,
    subdivide,
)
from murray.geometry.kernel import Beam
from murray.geometry.picogk_backend import PicoKernel
from murray.physics.network import Case
from murray.spec.schema import NozzleGeometry, PlateSpec


def rocket_spec(kN: float = 5.0, lam: float = 0.3) -> PlateSpec:
    """Same sizing law as the web demo. Contour scales with the square root of thrust."""
    s = math.sqrt(kN / 5)
    g = NozzleGeometry(Rt=11 * s, Rc=22 * s, Re=26 * s, Ln=42 * s, Lcv=28 * s)
    L = g.Ln + g.Lcv + 40 * s
    H = 2 * math.pi * (g.Rt + 2.5)
    xt = g.Ln / L
    k = kN / 5
    return PlateSpec(
        W=L / 1000, H=H / 1000, rocket=g, kN=kN, inlet=0.5, outlet=0.5, flowLpm=min(3.0, 2 * k), phi=0.2, **{"lambda": lam},
        sources=[
            {"x": xt * 0.45, "y": 0.5, "w": xt * 0.8, "h": 1, "P": 100 * k},
            {"x": xt, "y": 0.5, "w": 0.13, "h": 1, "P": 600 * k},
            {"x": (1 + xt + 0.12) / 2, "y": 0.5, "w": 1 - xt - 0.14, "h": 1, "P": 300 * k},
        ],
    )


def profile(g: NozzleGeometry) -> Callable[[float], float]:
    """Hot gas radius along the axis, x in mm from the nozzle exit to the injector."""
    def r(x: float) -> float:
        if x <= g.Ln:
            t = x / g.Ln
            return g.Rt + (g.Re - g.Rt) * (1 - t) ** 1.6
        if x <= g.Ln + g.Lcv:
            t = (x - g.Ln) / g.Lcv
            return g.Rt + (g.Rc - g.Rt) * (0.5 - 0.5 * math.cos(math.pi * t))
        return g.Rc
    return r


class Wrap:
    """Maps plate millimetres (x axial, y around, z through the wall) to the printed part frame."""

    def __init__(self, g: NozzleGeometry, L: float, H: float):
        self.r, self.L, self.H = profile(g), L, H

    def __call__(self, x: float, y: float, z: float) -> tuple[float, float, float]:
        xc = min(self.L, max(0.0, x))
        R = self.r(xc) + z
        th = y / self.H * 2 * math.pi
        return (R * math.cos(th), R * math.sin(th), self.L - x)  # injector end at z = 0

    def radial(self, x: float, y: float, z: float, out: float) -> tuple[float, float, float]:
        return self(x, y, z + out)


def _shell(K: PicoKernel, r: Callable[[float], float], L: float, T: float, n: int = 220, sections: int = 256):
    """Revolved wall, inner surface on the gas contour, outer surface offset by T."""
    xs = np.linspace(0, L, n)
    inner = [(r(x), L - x) for x in xs]
    outer = [(r(x) + T, L - x) for x in xs[::-1]]
    ring = np.array(inner + outer + [inner[0]])
    m = trimesh.creation.revolve(ring, sections=sections)
    if m.volume < 0:
        m.invert()
    return K.mesh(m.vertices, m.faces)


def _annulus(K: PicoKernel, r_in: float, r_out: float, z0: float, z1: float, sections: int = 256, fillet: float = 0.0):
    pts = np.array([(r_in, z0), (r_out, z0), (r_out, z1), (r_in, z1), (r_in, z0)])
    m = trimesh.creation.revolve(pts, sections=sections)
    if m.volume < 0:
        m.invert()
    s = K.mesh(m.vertices, m.faces)
    if fillet > 0:
        s.offset(-fillet).offset(fillet)
    return s


def build_chamber(C: Case, spec: PlateSpec, w: np.ndarray, q: np.ndarray, K: PicoKernel,
                  o: PlateGeometryOptions | None = None, bolts: int = 8, veins: bool = True, vein_min: float = 0.6) -> BuiltPart:
    """veins wraps a thin skin around every channel so the network shows on the outside, like a vascular organ."""
    o = o or PlateGeometryOptions()
    g = spec.rocket
    assert g is not None, "rocket_spec gives the contour"
    dxm = C.dx * 1000
    L, H = C.nx * dxm, C.ny * dxm
    T = o.depth + 2 * o.wall
    zc = T / 2
    wrap = Wrap(g, L, H)
    y_in, y_out = (C.in_y + 0.5) * dxm, (C.out_y + 0.5) * dxm
    bore_r = min(2.2, max(1.2, 0.75 * dxm))
    boss_r = bore_r + o.wall + 0.6

    channel = network_beams(C, w, o, zc, wrap)
    walls: list[Beam] = []
    bores: list[Beam] = []
    if veins:
        # only the main vessels get a skin of their own, capillaries stay under the smooth wall
        walls += [Beam(b.a, b.b, b.ra + o.wall, b.rb + o.wall) for b in channel if max(b.ra, b.rb) >= vein_min]

    def port(x: float, y: float, z: float, r_wall: float) -> None:
        """Radial pipe leaving the wall, tapering from the trunk into a round boss."""
        a = wrap(x, y, z)
        b = wrap.radial(x, y, z, o.port_len * 0.65)
        c = wrap.radial(x, y, z, o.port_len)
        walls.append(Beam(a, b, max(r_wall, bore_r + 0.8), boss_r))
        walls.append(Beam(b, c, boss_r, boss_r))
        bores.append(Beam(wrap(x, y, min(z, zc)), wrap.radial(x, y, z, o.port_len + 2), bore_r, bore_r))

    if o.mode == "coletor":
        segs, ri, ro = murray_trees(C, w, q, o, zc, L, y_in, y_out, feed="radial")
        for a, b, ra, rb in segs:
            pts, rs = subdivide([a, b], [ra, rb], o.seg_max)
            for k in range(len(pts) - 1):
                A, B = wrap(*pts[k]), wrap(*pts[k + 1])
                bores.append(Beam(A, B, rs[k], rs[k + 1]))
                walls.append(Beam(A, B, rs[k] + o.wall, rs[k + 1] + o.wall))
        for root in (ri, ro):
            if root:
                port(root["x"], root["y"], root["z"], root["r"] + o.wall)
    else:
        port(0.5 * dxm, y_in, zc, boss_r)
        port(L - 0.5 * dxm, y_out, zc, boss_r)

    r = wrap.r
    # the skin covers thin capillaries with 0.8 mm, so only the main vessels stand out as ridges
    skin = zc + 0.5 + 0.8 if veins else T
    body = _shell(K, r, L, skin)
    # injector flange, the print base, with a soft outer edge
    Rf = g.Rc + T + 14
    body.union(_annulus(K, g.Rc, Rf, 0.0, 6.0, fillet=1.0))
    # stiffening lip at the nozzle exit
    lip = skin
    body.union(_annulus(K, r(0) + lip - 0.5, r(0) + T + 2.2, L - 3.0, L, fillet=0.8))
    part = _assemble(K, body, walls, channel, bores, o, L, H, T, fillet_always=True)
    holes = K.beams([Beam((math.cos(a) * (g.Rc + T + 8), math.sin(a) * (g.Rc + T + 8), -1.0),
                          (math.cos(a) * (g.Rc + T + 8), math.sin(a) * (g.Rc + T + 8), 7.0), 2.2, 2.2)
                     for a in (2 * math.pi * k / bolts for k in range(bolts))])
    part.solid.subtract(holes)
    return part
