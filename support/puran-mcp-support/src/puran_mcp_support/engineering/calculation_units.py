"""Explicit unit conversions used by numeric sizing expressions and their record."""
from __future__ import annotations
import math
GRAMS_PER_KILOGRAM = 1000.0
MILLIGRAMS_PER_KILOGRAM = 1000000.0
HOURS_PER_DAY = 24.0
LITRES_PER_CUBIC_METRE = 1000.0
SECONDS_PER_MINUTE = 60.0
SECONDS_PER_HOUR = 3600.0
M3_PER_H_PER_L_PER_S = SECONDS_PER_HOUR / LITRES_PER_CUBIC_METRE
MINUTES_PER_HOUR = 60.0
SECONDS_PER_DAY = 86400.0
WATTS_PER_KILOWATT = 1000.0
JOULES_PER_KILOWATT_HOUR = SECONDS_PER_HOUR * WATTS_PER_KILOWATT
STANDARD_GRAVITY = 9.80665
PASCALS_PER_BAR = 100000.0
PASCALS_PER_KILOPASCAL = 1000.0
ONE_DAY = 1.0
VOLUME_AT_NORMAL_REFERENCE = 1.0
MILLIMETRES_PER_METRE = 1000.0
CENTIMETRES_PER_METRE = 100.0
CM_S_TO_M_H = 36.0
PERCENT_PER_FRACTION = 100.0
DAYS_PER_WEEK = 7.0
KILOGRAMS_PER_TONNE = 1000.0
MG_L_PER_KG_M3 = 1000.0
MICROMETRES_PER_METRE = 1000000.0
CONVERSIONS = {'M3_PER_H_PER_L_PER_S': dict(value=M3_PER_H_PER_L_PER_S, symbol='c_flow', unit='(m3/h)/(L/s)'), 'MILLIGRAMS_PER_KILOGRAM': dict(value=MILLIGRAMS_PER_KILOGRAM, symbol='c_mg', unit='mg/kg'), 'PASCALS_PER_BAR': dict(value=PASCALS_PER_BAR, symbol='c_bar', unit='Pa/bar'), 'PASCALS_PER_KILOPASCAL': dict(value=PASCALS_PER_KILOPASCAL, symbol='c_kPa', unit='Pa/kPa'), 'DAYS_PER_WEEK': dict(value=DAYS_PER_WEEK, symbol='c_week', unit='d/week'), 'KILOGRAMS_PER_TONNE': dict(value=KILOGRAMS_PER_TONNE, symbol='c_tonne', unit='kg/tonne'), 'MG_L_PER_KG_M3': dict(value=MG_L_PER_KG_M3, symbol='c_concentration', unit='(mg/L)/(kg/m3)'), 'MICROMETRES_PER_METRE': dict(value=MICROMETRES_PER_METRE, symbol='c_micron', unit='um/m'), 'PERCENT_PER_FRACTION': dict(value=PERCENT_PER_FRACTION, symbol='c_percent', unit='percent'), 'MILLIMETRES_PER_METRE': dict(value=MILLIMETRES_PER_METRE, symbol='c_mm', unit='mm/m'), 'CENTIMETRES_PER_METRE': dict(value=CENTIMETRES_PER_METRE, symbol='c_cm', unit='cm/m'), 'CM_S_TO_M_H': dict(value=CM_S_TO_M_H, symbol='c_rise', unit='(m/h)/(cm/s)'), 'SECONDS_PER_MINUTE': dict(value=SECONDS_PER_MINUTE, symbol='c_rotation', unit='s/min'), 'SECONDS_PER_HOUR': dict(value=SECONDS_PER_HOUR, symbol='c_hourSeconds', unit='s/h'), 'MINUTES_PER_HOUR': dict(value=MINUTES_PER_HOUR, symbol='c_minutes', unit='min/h'), 'SECONDS_PER_DAY': dict(value=SECONDS_PER_DAY, symbol='c_seconds', unit='s/d'), 'JOULES_PER_KILOWATT_HOUR': dict(value=JOULES_PER_KILOWATT_HOUR, symbol='c_E', unit='J/(kW*h)'), 'WATTS_PER_KILOWATT': dict(value=WATTS_PER_KILOWATT, symbol='c_power', unit='W/kW'), 'GRAMS_PER_KILOGRAM': dict(value=GRAMS_PER_KILOGRAM, symbol='c_mass', unit='g/kg'), 'HOURS_PER_DAY': dict(value=HOURS_PER_DAY, symbol='c_time', unit='h/d'), 'LITRES_PER_CUBIC_METRE': dict(value=LITRES_PER_CUBIC_METRE, symbol='c_volume', unit='L/m3')}
DECLARATIONS = {name: {**{k: v for k, v in quantity.items() if k != 'value'}, 'provenance': 'CODE', 'source': 'Unit conversion'} for name, quantity in CONVERSIONS.items()}
DECLARATIONS['ONE_DAY'] = dict(symbol='t_day', unit='d', provenance='CODE', source='One-day volume basis')
DECLARATIONS['STANDARD_GRAVITY'] = dict(symbol='g', unit='m/s**2', provenance='CODE', source='Standard gravity')

def check_conversion(name, operand, registry):
    if name not in CONVERSIONS:
        return
    expected = {**CONVERSIONS[name], 'provenance': 'CODE', 'source': 'Unit conversion'}
    if operand.model_dump() != expected:
        raise ValueError('CALC_CONVERSION_BINDING: ' + name)
    if not math.isclose(registry.Quantity(operand.value, operand.unit).to('').magnitude, 1.0, rel_tol=1e-12, abs_tol=0):
        raise ValueError('CALC_CONVERSION_IDENTITY: ' + name)
