"""Pure liquid water's density: the one home (IAPWS-95, Wagner & Pruss 2002, J. Phys. Chem. Ref. Data 31: 387, through
CoolProp's reference implementation).

A liquid that is not pure water (an electrolyte solution, a concentrated liquor, a slurry) takes its own density
model, never pure water's.
"""
from __future__ import annotations
import math
import numbers
__all__ = ['PURE_WATER_DENSITY_RULE', 'SATURATION_SHARE', 'ICE_POINT_K', 'TRIPLE_POINT_K', 'PureWaterDensityError', 'water_density_kg_m3', 'saturated_water_density_kg_m3']
PURE_WATER_DENSITY_RULE = "[CODE] liquid_density.water.PURE_WATER_DENSITY_RULE (house rule 2026-12-16): pure liquid water's density is IAPWS-95 (Wagner & Pruss 2002, through CoolProp) at the stated temperature and absolute pressure, the saturated liquid's where the pressure is at or below the vapour pressure (or within SATURATION_SHARE above it); a site that needs pure water's density calls water_density_kg_m3 or saturated_water_density_kg_m3 and keeps no fit or 997 / 998 / 1,000 constant of its own; a liquid that is not pure water (a brine, a sludge, a stream's liquid) takes its own home, never pure water's; an absent CoolProp, a non-finite or non-positive input, a temperature below the ice point (a supercooled liquid CoolProp would extrapolate to) or a state outside IAPWS-95's liquid range refuses by name."
SATURATION_SHARE = 1e-06
_STANDARD_PRESSURE_KPA = 101.325
ICE_POINT_K = 273.15
TRIPLE_POINT_K = 273.16

class PureWaterDensityError(ValueError):
    """Pure water's density cannot be read as stated: names the input or the missing dependency."""

def _temperature(value: object) -> float:
    t = _number('temperature_k', value)
    if t < ICE_POINT_K:
        raise PureWaterDensityError(f'temperature_k {value!r} K is below the ice point {ICE_POINT_K} K: no liquid water')
    return t

def _number(name: str, value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise PureWaterDensityError(f'{name} is a number, not {value!r}')
    number = float(value)
    if not (math.isfinite(number) and number > 0):
        raise PureWaterDensityError(f'{name} is a finite positive number, not {value!r}')
    return number

def _props_si():
    try:
        from CoolProp.CoolProp import PropsSI
    except ImportError as exc:
        raise PureWaterDensityError("pure water's density is IAPWS-95 from CoolProp (the process-sizing extra), which is not importable") from exc
    return PropsSI

def _saturated(props, temperature_k: float) -> float:
    try:
        return float(props('D', 'T', max(temperature_k, TRIPLE_POINT_K), 'Q', 0, 'Water'))
    except ValueError as exc:
        raise PureWaterDensityError(f'no IAPWS-95 saturated liquid at {temperature_k!r} K (the triple point 273.16 K to the critical point 647.096 K): {exc}') from exc

def saturated_water_density_kg_m3(temperature_k: float) -> float:
    """Saturated liquid water's density, kg/m3 (IAPWS-95, CoolProp), at ``temperature_k`` (273.16-647.096 K)."""
    t = _temperature(temperature_k)
    return _saturated(_props_si(), t)

def water_density_kg_m3(temperature_k: float, pressure_kpa: float=_STANDARD_PRESSURE_KPA) -> float:
    """Liquid water's density, kg/m3 (IAPWS-95, CoolProp) at ``temperature_k`` and the absolute ``pressure_kpa``
    (101.325 kPa unless stated), the saturated liquid's where the pressure is at or below the vapour pressure (or
    within ``SATURATION_SHARE`` above it)."""
    t, p = (_temperature(temperature_k), _number('pressure_kpa', pressure_kpa))
    props = _props_si()
    try:
        saturation_pa = float(props('P', 'T', t, 'Q', 0, 'Water'))
    except ValueError as exc:
        raise PureWaterDensityError(f'no IAPWS-95 liquid at {temperature_k!r} K (the triple point 273.16 K to the critical point 647.096 K): {exc}') from exc
    if p * 1000.0 <= saturation_pa * (1.0 + SATURATION_SHARE):
        return _saturated(props, t)
    try:
        return float(props('D', 'T', t, 'P', p * 1000.0, 'Water'))
    except ValueError as exc:
        raise PureWaterDensityError(f'no IAPWS-95 liquid at {temperature_k!r} K and {pressure_kpa!r} kPa: {exc}') from exc
