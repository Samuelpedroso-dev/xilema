"""Collects the CLI reports of the gallery parts into gallery/gallery.json, read by the site."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PARTS = [
    ("camara_5kn", "Câmara de foguete 5 kN", "murray chamber --kn 5 --voxel 0.15"),
    ("camara_12kn", "Câmara de foguete 12 kN", "murray chamber --kn 12 --voxel 0.2"),
    ("placa_coletor", "Placa fria com coletores de Murray", "murray plate --mode coletor --voxel 0.15"),
]
out = []
for key, title, cmd in PARTS:
    rep = ROOT / "out" / f"{key}.json"
    glb = ROOT / "gallery" / f"{key}.glb"
    if not rep.exists() or not glb.exists():
        continue
    r = json.loads(rep.read_text())
    g, me, bc = r["geometry"], r["murray"], r["best_conventional"]
    kind = {"par": "canais paralelos", "serp": "serpentina"}[bc["kind"]]
    out.append({
        "file": f"gallery/{key}.glb", "title": title, "cmd": cmd,
        "sub": f"Pico de {me['Tmax_C']:.0f} °C contra {bc['Tmax_C']:.0f} °C do melhor projeto em {kind}",
        "gain": f"{r['peak_reduction_pct']:.0f}% mais fria",
        "tmax": me["Tmax_C"], "dp": me["dp_kPa"], "conv": {"kind": kind, "n": bc["n"], "tmax": bc["Tmax_C"], "dp": bc["dp_kPa"]},
        "voxel": g["voxel_mm"], "triangles": g["triangles"], "volume": g["volume_mm3"], "watertight": g["watertight"],
    })
(ROOT / "gallery").mkdir(exist_ok=True)
(ROOT / "gallery" / "gallery.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
print(len(out), "parts")
