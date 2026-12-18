from __future__ import annotations
import math
from ..calculation_context import unrecorded_step

class TemperatureCross(ValueError):
    """A terminal temperature difference is not positive: no counterflow exchanger delivers these temperatures."""

def lmtd_counterflow(t_hot_in_C: float, t_hot_out_C: float, t_cold_in_C: float, t_cold_out_C: float, *, record_step=unrecorded_step) -> float:
    """Counterflow log-mean temperature difference [K].

    ``d1 = T_hot,in - T_cold,out`` (hot end), ``d2 = T_hot,out - T_cold,in`` (cold end);
    ``LMTD = (d1 - d2) / ln(d1 / d2)``, ``d1`` when the two ends are equal. Raises :class:`TemperatureCross` when either
    end is not positive."""
    d1 = record_step('hx_terminal_hot', lambda: t_hot_in_C - t_cold_out_C, unit='K', symbol='D_h', title='Hot-end temperature difference', intent='Read the two temperatures at the hot end.', appendix=True)
    d2 = record_step('hx_terminal_cold', lambda: t_hot_out_C - t_cold_in_C, unit='K', symbol='D_c', title='Cold-end temperature difference', intent='Read the two temperatures at the cold end.', appendix=True)
    if d1 <= 0 or d2 <= 0:
        raise TemperatureCross(f'temperatures cross: hot {t_hot_in_C}->{t_hot_out_C} against cold {t_cold_in_C}->{t_cold_out_C} gives terminal differences {d1:.1f} and {d2:.1f} K')
    if abs(d1 - d2) < 1e-09:
        return record_step('countercurrent_lmtd_k', lambda: d1, unit='K', symbol='D_l', branch='equal_ends', title='Equal-end mean temperature difference', intent='Use the common end difference in the equal-temperature limit.')
    return record_step('countercurrent_lmtd_k', lambda: (d1 - d2) / math.log(d1 / d2), unit='K', symbol='D_l', branch='logarithmic', title='Countercurrent log-mean temperature difference', intent='Combine both end approaches at the operating temperatures.')
