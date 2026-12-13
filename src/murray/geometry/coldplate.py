"""Turns a grown channel network into a printable cold plate solid with PicoGK.

Pipeline (BIBLIA.md chapter 11.4)
1. network graph to chains between junctions, smoothed by Chaikin corner cutting
2. every chain segment becomes tapered beams that sweep a rounded slot of width w and the channel depth
3. ports and, in manifold mode, Murray's law trees rising above the plate
4. body union bosses and tree walls, minus every channel
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from murray.geometry.kernel import Beam, MeshInfo
from murray.geometry.picogk_backend import PicoKernel, PicoSolid
from murray.physics.network import Case


@dataclass
class PlateGeometryOptions:
    mode: str = "placa"          # "placa" internal channels, "coletor" adds Murray manifold trees
    wall: float = 1.2            # mm
    depth: float = 2.0           # mm, channel height, same as the physics model
    port_len: float = 10.0       # mm
    corner: float = 1.5          # mm
    smooth_passes: int = 3       # Chaikin passes on channel chains
    lift: float = 12.0           # mm, manifold height above the plate
    leaves: int = 7              # manifold leaves per side
    leaf_r: float = 0.9          # mm, radius of the smallest manifold branch
    bezier_steps: int = 24
    fillet: float = 0.0          # mm, rounds the joints of manifold tube walls before channels are cut


# ---------------------------------------------------------------- network to smooth chains
def chains(C: Case, w: np.ndarray) -> list[tuple[list[tuple[float, float]], list[float]]]:
    """Splits the channel graph into chains between junctions or ports. Returns points in mm and per segment widths."""
    dxm = C.dx * 1000
    nb: dict[int, list[tuple[int, float]]] = {}
    for e in np.nonzero(w > 0)[0]:
        a, b, ww = int(C.eA[e]), int(C.eB[e]), float(w[e]) * 1000
        nb.setdefault(a, []).append((b, ww))
        nb.setdefault(b, []).append((a, ww))
    P = lambda i: (((i % C.nx) + 0.5) * dxm, ((i // C.nx) + 0.5) * dxm)  # noqa: E731
    used: set[tuple[int, int]] = set()
    key = lambda a, b: (a, b) if a < b else (b, a)  # noqa: E731
    is_node = lambda i: len(nb[i]) != 2 or bool(C.is_in[i]) or bool(C.is_out[i])  # noqa: E731
    out = []

    def walk(s: int, first: tuple[int, float]) -> None:
        pts, ws = [P(s)], []
        cur, ww = first
        used.add(key(s, cur))
        while True:
            pts.append(P(cur))
            ws.append(ww)
            if is_node(cur):
                break
            nxt = next(((n, x) for n, x in nb[cur] if key(cur, n) not in used), None)
            if nxt is None:
                break
            used.add(key(cur, nxt[0]))
            cur, ww = nxt
        out.append((pts, ws))

    for i, lst in nb.items():
        if is_node(i):
            for n in lst:
                if key(i, n[0]) not in used:
                    walk(i, n)
    for i, lst in nb.items():          # closed loops with no junction
        for n in lst:
            if key(i, n[0]) not in used:
                walk(i, n)
    return out


def chaikin(pts, ws, passes):
    """Corner cutting that keeps both end points fixed, so chains still meet at their junctions."""
    pw = [ws[0] if k == 0 else ws[-1] if k == len(pts) - 1 else 0.5 * (ws[k - 1] + ws[k]) for k in range(len(pts))]
    pts = [tuple(p) for p in pts]
    for _ in range(passes):
        if len(pts) < 3:
            break
        npts, nw = [pts[0]], [pw[0]]
        for k in range(len(pts) - 1):
            a, b, wa, wb = pts[k], pts[k + 1], pw[k], pw[k + 1]
            if k > 0:
                npts.append(tuple(0.75 * u + 0.25 * v for u, v in zip(a, b)))
                nw.append(0.75 * wa + 0.25 * wb)
            if k + 2 < len(pts):
                npts.append(tuple(0.25 * u + 0.75 * v for u, v in zip(a, b)))
                nw.append(0.25 * wa + 0.75 * wb)
        npts.append(pts[-1])
        nw.append(pw[-1])
        pts, pw = npts, nw
    return pts, pw


def slot_beams(a2, b2, wa, wb, zc, depth) -> list[Beam]:
    """Rounded slot of width w and height depth, swept from a2 to b2, built from stacked tapered capsules."""
    ra, rb = min(wa, depth) / 2, min(wb, depth) / 2
    r = min(ra, rb)
    span = max(0.0, depth / 2 - r)
    levels = 1 if span < 1e-6 else int(math.ceil(2 * span / (0.8 * r))) + 1
    out = []
    for k in range(levels):
        z = zc if levels == 1 else zc - span + 2 * span * k / (levels - 1)
        out.append(Beam((a2[0], a2[1], z), (b2[0], b2[1], z), ra, rb))
    return out


# ---------------------------------------------------------------- Murray manifold trees
def murray_trees(C: Case, w: np.ndarray, q: np.ndarray, o: PlateGeometryOptions, zc: float, W: float, y_in: float, y_out: float):
    """Space filling bifurcating manifold per port. Parent radius cubed equals the sum of children radii cubed."""
    dxm = C.dx * 1000
    node_q = np.zeros(C.N)
    on = w > 0
    np.maximum.at(node_q, C.eA[on], np.abs(q[on]))
    np.maximum.at(node_q, C.eB[on], np.abs(q[on]))
    segs: list[tuple[tuple, tuple, float, float]] = []

    def bezier(a, b, ra, rb, ctrl):
        S = o.bezier_steps
        prev = a
        for s in range(1, S + 1):
            t, u = s / S, 1 - s / S
            p = tuple(u * u * a[i] + 2 * u * t * ctrl[i] + t * t * b[i] for i in range(3))
            segs.append((prev, p, ra + (rb - ra) * (s - 1) / S, ra + (rb - ra) * s / S))
            prev = p

    def side(lo, hi, port_x, port_y):
        idx = [i for i in range(C.N) if node_q[i] > 0 and lo * W <= ((i % C.nx) + 0.5) * dxm <= hi * W]
        if not idx:
            return None
        pts = [(((i % C.nx) + 0.5) * dxm, ((i // C.nx) + 0.5) * dxm, node_q[i]) for i in idx]
        cen = [max(pts, key=lambda p: p[2])]
        while len(cen) < min(o.leaves, len(pts)):
            cen.append(max(pts, key=lambda p: min(math.hypot(p[0] - c[0], p[1] - c[1]) for c in cen)))
        cen = [(c[0], c[1]) for c in cen]
        for _ in range(12):
            acc = [[0.0, 0.0, 0.0] for _ in cen]
            for p in pts:
                k = min(range(len(cen)), key=lambda j: math.hypot(p[0] - cen[j][0], p[1] - cen[j][1]))
                wq = math.sqrt(p[2])
                acc[k][0] += p[0] * wq
                acc[k][1] += p[1] * wq
                acc[k][2] += wq
            cen = [(a[0] / a[2], a[1] / a[2]) if a[2] else c for a, c in zip(acc, cen)]
        nodes = []
        for c in cen:
            b = min(pts, key=lambda p: math.hypot(p[0] - c[0], p[1] - c[1]))
            nodes.append({"x": b[0], "y": b[1], "r": o.leaf_r, "n": 1, "kids": []})
        leaves = len(nodes)
        while len(nodes) > 1:
            bi, bj, bd = 0, 1, 1e9
            for i in range(len(nodes)):
                for j in range(i + 1, len(nodes)):
                    d = math.hypot(nodes[i]["x"] - nodes[j]["x"], nodes[i]["y"] - nodes[j]["y"])
                    if d < bd:
                        bi, bj, bd = i, j, d
            A, B = nodes[bi], nodes[bj]
            n = A["n"] + B["n"]
            f = 0.35 * n / leaves
            cx, cy = (A["x"] * A["n"] + B["x"] * B["n"]) / n, (A["y"] * A["n"] + B["y"] * B["n"]) / n
            par = {"x": cx + (port_x - cx) * f, "y": cy + (port_y - cy) * f, "r": (A["r"] ** 3 + B["r"] ** 3) ** (1 / 3), "n": n, "kids": [A, B]}
            nodes = [nd for k, nd in enumerate(nodes) if k not in (bi, bj)] + [par]
        root = nodes[0]
        z_of = lambda nd: zc + o.lift * (nd["n"] / leaves) ** 0.55  # noqa: E731

        def walk(nd):
            pz = z_of(nd)
            for k in nd["kids"]:
                kz = z_of(k) if k["kids"] else zc
                bezier((nd["x"], nd["y"], pz), (k["x"], k["y"], kz), nd["r"], k["r"], (k["x"] * 0.6 + nd["x"] * 0.4, k["y"] * 0.6 + nd["y"] * 0.4, pz))
                walk(k)

        walk(root)
        rz = z_of(root)
        px = 0.5 if port_x < W / 2 else W - 0.5
        bezier((px, port_y, rz), (root["x"], root["y"], rz), root["r"], root["r"], ((px + root["x"]) / 2, port_y, rz))
        return rz

    zi = side(0, 0.5, 0, y_in)
    zo = side(0.5, 1, W, y_out)
    return segs, (zi if zi is not None else zc), (zo if zo is not None else zc)


# ---------------------------------------------------------------- assembly
@dataclass
class BuiltPart:
    solid: PicoSolid
    W: float
    H: float
    T: float
    beams: int


def build_cold_plate(C: Case, w: np.ndarray, q: np.ndarray, K: PicoKernel, o: PlateGeometryOptions | None = None) -> BuiltPart:
    o = o or PlateGeometryOptions()
    dxm = C.dx * 1000
    W, H = C.nx * dxm, C.ny * dxm
    T = o.depth + 2 * o.wall
    zc = T / 2
    y_in, y_out = (C.in_y + 0.5) * dxm, (C.out_y + 0.5) * dxm
    bore_r = min(2.2, max(1.2, 1.5 * dxm / 2))
    boss_r = bore_r + o.wall + 0.6

    channel_beams: list[Beam] = []
    for pts, ws in chains(C, w):
        sp, sw = chaikin(pts, ws, o.smooth_passes)
        for k in range(len(sp) - 1):
            channel_beams += slot_beams(sp[k], sp[k + 1], sw[k], sw[k + 1], zc, o.depth)

    wall_beams: list[Beam] = []
    z_in = z_out = zc
    if o.mode == "coletor":
        segs, z_in, z_out = murray_trees(C, w, q, o, zc, W, y_in, y_out)
        for a, b, ra, rb in segs:
            channel_beams.append(Beam(a, b, ra, rb))
            wall_beams.append(Beam(a, b, ra + o.wall, rb + o.wall))

    # ports: a boss with a straight bore that runs past its end so the port is open
    wall_beams += [Beam((-o.port_len, y_in, z_in), (1.0, y_in, z_in), boss_r, boss_r),
                   Beam((W - 1.0, y_out, z_out), (W + o.port_len, y_out, z_out), boss_r, boss_r)]
    channel_beams += [Beam((-o.port_len - 2, y_in, z_in), (0.5 * dxm, y_in, z_in), bore_r, bore_r),
                      Beam((W - 0.5 * dxm, y_out, z_out), (W + o.port_len + 2, y_out, z_out), bore_r, bore_r)]

    body = K.box((0, 0, 0), (W, H, T), min(o.corner, T / 2 - 0.05))
    walls = K.beams(wall_beams)
    body.union(walls)
    if o.fillet > 0 and o.mode == "coletor":
        body.smooth(o.fillet)   # safe here, channels are cut afterwards so thin passages cannot close
    body.subtract(K.beams(channel_beams))
    return BuiltPart(solid=body, W=W, H=H, T=T, beams=len(channel_beams) + len(wall_beams))


def export(part: BuiltPart, path: str) -> MeshInfo:
    return part.solid.save_stl(path)
