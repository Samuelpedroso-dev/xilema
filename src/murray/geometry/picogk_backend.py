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

    def smooth(self, mm: float) -> PicoSolid:
        """Rounds both convex and concave edges below mm, PicoGK triple offset."""
        self.vox.triple_offset_(mm)
        return self

    def volume_mm3(self) -> float:
        return float(self.vox.volume_mm3())

    def save_stl(self, path: str) -> MeshInfo:
        mesh = self.vox.to_mesh()
        mesh.save_stl(path)
        # marching cubes leaves a few zero area triangles, which make edges look shared by four faces
        tm = trimesh.load_mesh(path, process=True)
        tm.update_faces(tm.nondegenerate_faces())
        tm.update_faces(tm.unique_faces())
        tm.remove_unreferenced_vertices()
        tm.merge_vertices()
        tm.fix_normals()
        tm.export(path)
        return MeshInfo(path=path, triangles=int(len(tm.faces)), vertices=int(len(tm.vertices)),
                        watertight=bool(tm.is_watertight), winding_consistent=bool(tm.is_winding_consistent),
                        volume_mm3=float(abs(tm.volume)))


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

    def box(self, lo: Vec3, hi: Vec3, round_mm: float = 0.0) -> PicoSolid:
        tm = trimesh.creation.box(bounds=np.array([lo, hi]))
        m = Mesh.from_arrays(np.asarray(tm.vertices, dtype=np.float32), np.asarray(tm.faces, dtype=np.int32))
        vox = Voxels.from_mesh(m)
        if round_mm > 0:
            vox.offset_(-round_mm)
            vox.offset_(round_mm)
        return PicoSolid(vox)
