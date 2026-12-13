#!/bin/sh
# Builds the high resolution gallery shown on the site. STL files stay local, GLB previews are committed.
set -e
cd "$(dirname "$0")/.."
export PYTHONPATH=src
python3 -m murray.cli chamber --kn 5 --voxel 0.15 --out out/camara_5kn.stl --preview gallery/camara_5kn.glb
python3 -m murray.cli plate --mode coletor --voxel 0.15 --out out/placa_coletor.stl --preview gallery/placa_coletor.glb
python3 -m murray.cli chamber --kn 12 --voxel 0.25 --out out/camara_12kn.stl --preview gallery/camara_12kn.glb
