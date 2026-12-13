"""PicoGK backend through PicoPie. Sparse level sets, so cost grows with surface area, not with box volume."""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import picopie
import trimesh
from picopie import Lattice, Mesh, Voxels

from murray.geometry.kernel import Beam, MeshInfo, Vec3


class PicoSolid:
    def __init__(self, vox: Voxels):
        self.vox = vox

    def union(self, other: PicoSolid) -> PicoSolid:
        self.vox.bool_add_(other.vox)
        return self

    def subtract(self, other: PicoSolid) -> PicoSolid:
        self.vox.bool_subtract_(other.vox)
        return self

    def offset(self, mm: float) -> PicoSolid:
        self.vox.offset_(mm)
        return self

    def close(self, mm: float) -> PicoSolid:
        """Morphological closing. Fills concave creases up to mm, like a fillet where tubes meet, convex edges untouched."""
        self.vox.offset_(mm)
        self.vox.offset_(-mm)
        return self

    def smooth(self, mm: float) -> PicoSolid:
        """Rounds both convex and concave edges below mm, PicoGK triple offset."""
        self.vox.triple_offset_(mm)
        return self

    def volume_mm3(self) -> float:
        return float(self.vox.volume_mm3())

    def save_stl(self, path: str, preview: str | None = None, preview_faces: int = 160_000) -> MeshInfo:
        """Writes the printable STL. preview also writes a decimated GLB for the web gallery."""
        mesh = self.vox.to_mesh()
        V = np.asarray(mesh.vertices, dtype=np.float64).reshape(-1, 3)
        F = np.asarray(mesh.triangles, dtype=np.int64).reshape(-1, 3)
        del mesh
        # marching cubes leaves duplicate vertices and zero area triangles, which make edges look shared by four faces.
        # Lean numpy cleanup, so parts with ten million triangles fit in a few GB.
        V, inv = np.unique(np.round(V, 5), axis=0, return_inverse=True)
        F = inv.reshape(-1)[F]
        F = F[(F[:, 0] != F[:, 1]) & (F[:, 1] != F[:, 2]) & (F[:, 0] != F[:, 2])]
        area2 = np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1)
        F = F[area2 > 1e-12]
        F = F[np.unique(np.sort(F, axis=1), axis=0, return_index=True)[1]]
        tm = trimesh.Trimesh(V, F, process=False)
        tm.remove_unreferenced_vertices()
        tm.export(path)
        info = MeshInfo(path=path, triangles=int(len(tm.faces)), vertices=int(len(tm.vertices)),
                        watertight=bool(tm.is_watertight), winding_consistent=bool(tm.is_winding_consistent),
                        volume_mm3=float(abs(tm.volume)))
        if preview:
            npz = preview + ".npz"
            np.savez(npz, v=tm.vertices.astype(np.float32), f=tm.faces.astype(np.int32))
            del tm, V, F
            import gc
            import subprocess
            import sys
            gc.collect()
            # separate process, so the decimation never shares memory with the voxel field
            subprocess.run([sys.executable, "-m", "murray.geometry.preview", npz, preview, str(preview_faces)], check=True)
        return info



class PicoKernel:
    def __init__(self, voxel_mm: float = 0.15):
        if picopie.is_initialized():
            picopie.shutdown()
        picopie.init(voxel_size_mm=voxel_mm)
        self.voxel_mm = voxel_mm

    def beams(self, beams: Sequence[Beam]) -> PicoSolid:
        lat = Lattice()
        for bm in beams:
            lat.add_beam(bm.a, bm.b, bm.ra, bm.rb, True)
        return PicoSolid(Voxels.from_lattice(lat))

    def mesh(self, vertices, faces) -> PicoSolid:
        m = Mesh.from_arrays(np.asarray(vertices, dtype=np.float32), np.asarray(faces, dtype=np.int32))
        return PicoSolid(Voxels.from_mesh(m))

    def box(self, lo: Vec3, hi: Vec3, round_mm: float = 0.0) -> PicoSolid:
        tm = trimesh.creation.box(bounds=np.array([lo, hi]))
        m = Mesh.from_arrays(np.asarray(tm.vertices, dtype=np.float32), np.asarray(tm.faces, dtype=np.int32))
        vox = Voxels.from_mesh(m)
        if round_mm > 0:
            vox.offset_(-round_mm)
            vox.offset_(round_mm)
        return PicoSolid(vox)
