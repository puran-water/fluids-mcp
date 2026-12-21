"""The charge a water's weak acids and bases carry at its pH: the one speciation every charge closure counts on.

`weak_acid_charge` speciates inorganic carbon (CO2 / HCO3- / CO3 2-), ammonia (NH4+ / NH3), orthophosphate
(H3PO4 / H2PO4- / HPO4 2- / PO4 3-) and the four ADM1 volatile fatty acids (acetate, propionate, butyrate, valerate) at
a stated pH and temperature on ADM1's acid constants (Batstone et al. 2002, IWA STR 13, table 3.4), the temperature
carried by van 't Hoff where ADM1 states an enthalpy. Strong ions (Na, K, Ca, Mg, Cl, SO4, NO3 ...) are the caller's:
they carry their full charge at any pH and need no speciation.

``HOUSE-DIGESTER-FEED-CHARGE-CLOSURE-20261220`` closes a stream's charge on this speciation, as WAVE balances an RO
feed; the plant-state converters close on it, so no helper counts phosphate as HPO4 2-, inorganic carbon as all HCO3-
or ammonia as all NH4+ whatever the pH.
"""

from __future__ import annotations

import math
from typing import Mapping

__all__ = ["ADM1_ACID_CONSTANTS", "VFA_COD_G_PER_MOL", "ADM1_VFA_STATES", "DEFAULT_PH_BASIS", "weak_acid_charge"]

#: ADM1 acid constants: pKa at 298.15 K and the van 't Hoff enthalpy (J/mol) where ADM1 states one (Batstone 2002)
ADM1_ACID_CONSTANTS = {"co2": (6.35, 7646.0), "hco3": (10.33, 14850.0), "nh4": (9.25, 51965.0),
                       "h3po4": (2.15, 0.0), "h2po4": (7.21, 0.0), "hpo4": (12.32, 0.0),
                       "acetate": (4.76, 0.0), "propionate": (4.88, 0.0), "butyrate": (4.82, 0.0),
                       "valerate": (4.86, 0.0)}
#: g COD per mol of each VFA (ADM1's own: acetate 64, propionate 112, butyrate 160, valerate 208)
VFA_COD_G_PER_MOL = {"acetate": 64.0, "propionate": 112.0, "butyrate": 160.0, "valerate": 208.0}
#: the ADM1 / mADM1 state each VFA is carried in
ADM1_VFA_STATES = {"S_ac": "acetate", "S_pro": "propionate", "S_bu": "butyrate", "S_va": "valerate"}
#: the pH a closure states as its basis where the state carries none (FEED_CHARGE_RULE)
DEFAULT_PH_BASIS = 7.0
_R = 8.314
_T_REF_K = 298.15


def _ka(name: str, temperature_k: float) -> float:
    pka, enthalpy = ADM1_ACID_CONSTANTS[name]
    return 10.0 ** -pka * math.exp(enthalpy / _R * (1.0 / _T_REF_K - 1.0 / temperature_k))


def weak_acid_charge(*, ph: float, temperature_c: float = 25.0, inorganic_carbon_mol_l: float = 0.0,
                     ammonia_mol_l: float = 0.0, phosphate_mol_l: float = 0.0,
                     vfa_mol_l: Mapping[str, float] | None = None) -> dict[str, float]:
    """The charge equivalents (mol of charge per L) each weak-acid/base group carries at ``ph`` and ``temperature_c``.

    Takes molar TOTALS in mol/L (= kmol/m3): total inorganic carbon as C, total ammonia as N, total orthophosphate as
    P, and ``vfa_mol_l`` keyed by ``VFA_COD_G_PER_MOL`` names (acetate, propionate, butyrate, valerate). Negative
    totals count as zero. Returns the MAGNITUDE of each group's charge: ``carbonate`` ([HCO3-] + 2[CO3 2-]),
    ``phosphate`` ([H2PO4-] + 2[HPO4 2-] + 3[PO4 3-]), ``vfa`` (the dissociated anions) and ``ammonium`` ([NH4+]),
    plus ``net`` = ammonium - carbonate - phosphate - vfa (signed, positive = cation excess)."""
    t = float(temperature_c) + 273.15
    h = 10.0 ** -float(ph)

    def total(value: float) -> float:
        return max(float(value or 0.0), 0.0)

    k1, k2 = _ka("co2", t), _ka("hco3", t)
    carbonate = total(inorganic_carbon_mol_l) * (k1 * h + 2 * k1 * k2) / (h * h + k1 * h + k1 * k2)
    p1, p2, p3 = _ka("h3po4", t), _ka("h2po4", t), _ka("hpo4", t)
    d = h ** 3 + p1 * h * h + p1 * p2 * h + p1 * p2 * p3
    phosphate = total(phosphate_mol_l) * (p1 * h * h + 2 * p1 * p2 * h + 3 * p1 * p2 * p3) / d
    vfa_mol_l = vfa_mol_l or {}
    unknown = set(vfa_mol_l) - set(VFA_COD_G_PER_MOL)
    if unknown:
        raise ValueError(f"unknown VFA {sorted(unknown)}: weak_acid_charge speciates {sorted(VFA_COD_G_PER_MOL)}")
    vfa = sum(total(vfa_mol_l.get(name, 0.0)) * _ka(name, t) / (_ka(name, t) + h) for name in VFA_COD_G_PER_MOL)
    ammonium = total(ammonia_mol_l) * h / (h + _ka("nh4", t))
    return {"carbonate": carbonate, "phosphate": phosphate, "vfa": vfa, "ammonium": ammonium,
            "net": ammonium - carbonate - phosphate - vfa}
