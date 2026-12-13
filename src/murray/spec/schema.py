"""Typed part specifications. Every part starts as one of these objects, never as free text."""
from __future__ import annotations

from pydantic import BaseModel, Field, model_validator


class HeatSource(BaseModel):
    """Rectangular heat source in plate fractions (0 left or top, 1 right or bottom)."""
    x: float = Field(ge=0, le=1)
    y: float = Field(ge=0, le=1)
    w: float = Field(gt=0, le=1)
    h: float = Field(gt=0, le=1)
    P: float = Field(gt=0, description="power in watts")


class NozzleGeometry(BaseModel):
    """Chamber contour in millimetres, from nozzle exit to injector."""
    Rt: float
    Rc: float
    Re: float
    Ln: float
    Lcv: float


class PlateSpec(BaseModel):
    """A flat liquid cold plate, or the unrolled wall of a regeneratively cooled chamber.

    Coolant enters on the left edge and leaves on the right edge, as in the v0 engine.
    """
    W: float = Field(gt=0.02, le=0.4, description="width in metres")
    H: float = Field(gt=0.01, le=0.4, description="height in metres")
    sources: list[HeatSource] = Field(min_length=1)
    inlet: float = Field(0.5, ge=0, le=1)
    outlet: float = Field(0.5, ge=0, le=1)
    flow_lpm: float = Field(0.5, gt=0, le=10, alias="flowLpm")
    lam: float = Field(0.3, ge=0, le=10, alias="lambda", description="weight of pressure drop in kPa against peak temperature")
    phi: float = Field(0.18, gt=0.02, le=0.5, description="fraction of plate area taken by channels")
    rocket: NozzleGeometry | None = None
    kN: float | None = None

    model_config = {"populate_by_name": True}

    @model_validator(mode="after")
    def _check(self) -> PlateSpec:
        if self.H > 1.5 * self.W:
            raise ValueError("plate height above 1.5 times its width is outside the model range")
        return self

    @classmethod
    def from_js(cls, d: dict) -> PlateSpec:
        """Accepts the v0 JavaScript spec dictionaries as they are."""
        return cls.model_validate(d)


DEFAULT_PLATE = PlateSpec.model_validate({
    "W": 0.1, "H": 0.06,
    "sources": [{"x": .25, "y": .3, "w": .2, "h": .25, "P": 60}, {"x": .7, "y": .7, "w": .15, "h": .2, "P": 40}],
    "inlet": .5, "outlet": .5, "flowLpm": .5, "lambda": .3, "phi": .18,
})
