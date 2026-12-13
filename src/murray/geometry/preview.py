"""Decimates a printable mesh into a light GLB for the web viewer. Run as a module, see PicoSolid.save_stl."""
from __future__ import annotations

import os
import sys

import fast_simplification as fsimp
import numpy as np
import trimesh


def main(npz: str, out: str, faces: int) -> None:
    d = np.load(npz)
    v, f = d["v"], d["f"]
    v2, f2 = fsimp.simplify(v, f, target_reduction=max(0.0, 1 - faces / len(f)))
    trimesh.Trimesh(v2, f2, process=False).export(out)
    os.remove(npz)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
