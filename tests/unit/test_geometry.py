"""Geometry exit criterion of phase 0: a closed, consistently wound STL from a grown network."""
import numpy as np
import pytest

from murray.geometry.coldplate import PlateGeometryOptions, build_cold_plate, chaikin, export
from murray.physics.network import build_case
from murray.spec.schema import DEFAULT_PLATE

picopie = pytest.importorskip("picopie")


def test_chaikin_keeps_endpoints():
    pts, w = chaikin([(0, 0), (1, 0), (1, 1), (2, 1)], [1, 2, 3], 3)
    assert pts[0] == (0, 0) and pts[-1] == (2, 1) and len(pts) > 4 and min(w) >= 1 and max(w) <= 3


def test_small_plate_is_watertight(tmp_path):
    from murray.geometry.picogk_backend import PicoKernel
    from murray.morpho.vascular import grow
    C = build_case(DEFAULT_PLATE)
    r = grow(C, [0.0, 0.40, 0.70, 0.31, 0.76, 0.30, 0.67, 0.47], 0.3, 12)
    part = build_cold_plate(C, r.S.w, r.S.q, PicoKernel(0.3), PlateGeometryOptions(mode="placa"))
    info = export(part, str(tmp_path / "p.stl"))
    assert info.watertight and info.winding_consistent
    assert np.isfinite(info.volume_mm3) and info.volume_mm3 > 0
