"""murray command line. Grows a cold plate or a rocket chamber and writes a printable STL, a web preview and a JSON report."""
from __future__ import annotations

import argparse
import json
import time
from importlib.resources import files
from pathlib import Path

from murray.ai.cost_model import CostModel, design
from murray.baselines.conventional import best_baseline
from murray.morpho.vascular import optimize
from murray.physics.network import build_case
from murray.spec.schema import DEFAULT_PLATE, PlateSpec


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="murray", description="Bio inspired heat exchange part generator")
    sub = ap.add_subparsers(dest="cmd", required=True)
    pl = sub.add_parser("plate", help="grow a cold plate and export it")
    pl.add_argument("--spec", type=Path, help="JSON spec in the v0 format, default is the reference plate")
    pl.add_argument("--mode", choices=["placa", "coletor"], default="placa")
    pl.add_argument("--voxel", type=float, default=0.15, help="voxel size in mm")
    pl.add_argument("--out", type=Path, default=Path("murray_plate.stl"))
    pl.add_argument("--no-geometry", action="store_true", help="physics and design only")
    pl.add_argument("--preview", type=Path, help="also write a decimated GLB for the web viewer")
    ch = sub.add_parser("chamber", help="grow a regeneratively cooled rocket chamber and export it")
    ch.add_argument("--kn", type=float, default=5.0, help="thrust in kN, sets the contour and the heat load")
    ch.add_argument("--mode", choices=["placa", "coletor"], default="coletor")
    ch.add_argument("--voxel", type=float, default=0.15)
    ch.add_argument("--out", type=Path, default=Path("murray_chamber.stl"))
    ch.add_argument("--no-geometry", action="store_true")
    ch.add_argument("--preview", type=Path)
    a = ap.parse_args(argv)

    if a.cmd == "chamber":
        from murray.geometry.chamber import rocket_spec
        spec = rocket_spec(a.kn)
    else:
        spec = PlateSpec.model_validate_json(a.spec.read_text()) if a.spec else DEFAULT_PLATE
    t0 = time.time()
    C = build_case(spec)
    model = CostModel.load(str(files("murray.data") / "cost_model_v0.json"))
    g = design(model, spec)[0]
    r = optimize(C, spec.lam, pop=8, gens=1, iters=30, start=g, sigma=0.1, seed=5)
    par, serp = best_baseline(C, "par", spec.lam), best_baseline(C, "serp", spec.lam)
    best_conv = min((b for b in (par, serp) if b), key=lambda b: b.m.J)
    report = {
        "murray": {"Tmax_C": r.m.Tmax, "dp_kPa": r.m.dpkPa, "J": r.m.J, "genome": r.g},
        "best_conventional": {"kind": best_conv.kind, "n": best_conv.n, "Tmax_C": best_conv.m.Tmax, "dp_kPa": best_conv.m.dpkPa, "J": best_conv.m.J},
        "peak_reduction_pct": 100 * (1 - r.m.Tmax / best_conv.m.Tmax),
        "physics_s": round(time.time() - t0, 2),
    }
    if not a.no_geometry:
        from murray.geometry.coldplate import PlateGeometryOptions, build_cold_plate, export
        from murray.geometry.picogk_backend import PicoKernel
        t1 = time.time()
        K, opts = PicoKernel(a.voxel), PlateGeometryOptions(mode=a.mode)
        if a.cmd == "chamber":
            from murray.geometry.chamber import build_chamber
            part = build_chamber(C, spec, r.S.w, r.S.q, K, opts)
        else:
            part = build_cold_plate(C, r.S.w, r.S.q, K, opts)
        info = export(part, str(a.out), preview=str(a.preview) if a.preview else None)
        report["geometry"] = {**info.__dict__, "voxel_mm": a.voxel, "mode": a.mode, "seconds": round(time.time() - t1, 1)}
    Path(a.out).with_suffix(".json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
