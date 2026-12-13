"""The Python engine must reproduce the v0 JavaScript engine. Reference numbers come from experiments/v0/parity_ref.js."""
import json
from pathlib import Path

import pytest

from murray.ai.cost_model import CostModel, design
from murray.baselines.conventional import best_baseline
from murray.morpho.vascular import grow, optimize
from murray.physics.network import build_case, evaluate, make_state
from murray.spec.schema import DEFAULT_PLATE
from murray.util.rng import XorShift

ROOT = Path(__file__).resolve().parents[2]
REF = json.loads((ROOT / "tests/golden/parity_v0.json").read_text())
C = build_case(DEFAULT_PLATE)


def close(a, b, rel=1e-9):
    return a == pytest.approx(b, rel=rel)


def test_rng_bit_compatible():
    r = XorShift(123)
    assert [r(), r(), r()] == REF["rng"]


def test_uniform_plate_physics():
    S = make_state(C)
    S.w[:] = C.wmax * 0.5
    m = evaluate(C, S, 0.3)
    assert close(m.Tmax, REF["uniform"]["Tmax"]) and close(m.dpkPa, REF["uniform"]["dpkPa"])


@pytest.mark.parametrize("kind", ["serp", "par"])
def test_baselines(kind):
    b = best_baseline(C, kind, 0.3)
    assert b.n == REF[kind]["n"] and close(b.m.Tmax, REF[kind]["m"]["Tmax"])


def test_growth_matches_within_one_percent():
    r = grow(C, [0.0, 0.40, 0.70, 0.31, 0.76, 0.30, 0.67, 0.47], 0.3, 30)
    assert abs(r.m.Tmax / REF["grow"]["Tmax"] - 1) < 0.01


def test_designer_and_refinement():
    model = CostModel.load(ROOT / "src/murray/data/cost_model_v0.json")
    g = design(model, DEFAULT_PLATE)[0]
    assert max(abs(a - b) for a, b in zip(g, REF["design"])) < 1e-9
    r = optimize(C, 0.3, pop=8, gens=1, iters=30, start=g, sigma=0.1, seed=5)
    assert abs(r.m.Tmax / REF["refined"]["Tmax"] - 1) < 0.01
