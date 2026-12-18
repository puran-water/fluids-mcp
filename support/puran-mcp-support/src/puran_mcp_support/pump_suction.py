"""Suction-side NPSHa from recorded minimum liquid level and losses.

Bernoulli from the source liquid surface to the pump datum:
(Patm + Psurface,g - Pv)/(rho*g) + zmin - zpump - hsuction.
No discharge head, sea-level pressure, zero-loss or submersible-datum fallback.
All elevations use the declared common datum. No NPSH acceptance margin is
inferred from pump type; the vendor curve and applicable margin remain holds.
"""
from __future__ import annotations
from math import isfinite
from typing import Annotated
from pydantic import BaseModel, ConfigDict, Field, field_validator
STANDARD_GRAVITY_M_S2 = 9.80665

class SuctionBasis(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False, revalidate_instances='always')
    material: str | None = None
    datum_reference: str | None = None
    source_refs: dict[str, str] = Field(default_factory=dict)
    duty_flow_m3_h: Annotated[float, Field(gt=0)] | None = None
    atmospheric_pressure_pa: Annotated[float, Field(gt=0)] | None = None
    surface_pressure_pa_g: float | None = None
    min_liquid_level_m: float | None = None
    pump_centreline_m: float | None = None
    suction_loss_m: Annotated[float, Field(ge=0)] | None = None
    density_kg_m3: Annotated[float, Field(gt=0)] | None = None
    vapour_pressure_pa: Annotated[float, Field(ge=0)] | None = None
    npshr_m: Annotated[float, Field(ge=0)] | None = None
    curve_reference: str | None = None
    required_margin_m: Annotated[float, Field(ge=0)] | None = None
    margin_basis: str | None = None

    @field_validator('curve_reference', 'margin_basis')
    @classmethod
    def evidence_reference(cls, value: str | None) -> str | None:
        return value.strip() or None if value is not None else None

def available_npsh(basis: SuctionBasis | dict) -> dict:
    """Calculate only with a fully sourced suction side; missing facts are holds."""
    b = SuctionBasis.model_validate(basis)
    required = ('duty_flow_m3_h', 'atmospheric_pressure_pa', 'surface_pressure_pa_g', 'min_liquid_level_m', 'pump_centreline_m', 'suction_loss_m', 'density_kg_m3', 'vapour_pressure_pa')
    holds = ['NPSHA_' + key.upper() + '_REQUIRED' for key in required if getattr(b, key) is None]
    holds += ['NPSHA_SOURCE_REQUIRED:' + key for key in required if not b.source_refs.get(key, '').strip()]
    for key in ('datum_reference', 'material'):
        if not (getattr(b, key) or '').strip():
            holds.append('NPSHA_' + key.upper() + '_REQUIRED')
    npsha = None
    if not holds:
        if b.atmospheric_pressure_pa + b.surface_pressure_pa_g <= 0:
            raise ValueError('NPSHA_SURFACE_ABSOLUTE_PRESSURE_MUST_BE_POSITIVE')
        if not all((isfinite(value) for value in (b.atmospheric_pressure_pa + b.surface_pressure_pa_g - b.vapour_pressure_pa, b.density_kg_m3 * STANDARD_GRAVITY_M_S2))):
            raise ValueError('NPSHA_NONFINITE_RESULT')
        npsha = (b.atmospheric_pressure_pa + b.surface_pressure_pa_g - b.vapour_pressure_pa) / (b.density_kg_m3 * STANDARD_GRAVITY_M_S2) + b.min_liquid_level_m - b.pump_centreline_m - b.suction_loss_m
        if not isfinite(npsha):
            raise ValueError('NPSHA_NONFINITE_RESULT')
    npshr = b.npshr_m if b.curve_reference else None
    if npshr is None:
        holds.append('NPSHR_VENDOR_CURVE_AT_DUTY_REQUIRED')
    if b.required_margin_m is None or not (b.margin_basis or '').strip():
        holds.append('NPSH_MARGIN_BASIS_REQUIRED')
    verdict = 'hold'
    margin = npsha - npshr if npsha is not None and npshr is not None else None
    if margin is not None and (not isfinite(margin)):
        raise ValueError('NPSH_MARGIN_NONFINITE_RESULT')
    if not holds:
        verdict = 'adequate' if margin >= b.required_margin_m else 'insufficient_margin'
    inputs = b.model_dump(mode='json')
    inputs['npshr_m'] = npshr
    return dict(status='hold' if holds else 'calculated', npsha_m=npsha, npshr_m=npshr, margin_m=margin, verdict=verdict, holds=holds, inputs=inputs, method='Bernoulli at minimum source liquid level; g = 9.80665 m/s2', safety_factor=1.0, safety_factor_basis='No added multiplier; NPSH margin requires explicit basis')
