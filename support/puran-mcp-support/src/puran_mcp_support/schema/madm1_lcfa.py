"""LCFA sorption, inhibition and calcium soaps: an OPT-IN composite extension of the mADM1 S/Fe kernel.

Rulings this module applies (house rulings, 2026-11-20):

* HOUSE-MADM1-LCFA-INHIBITION-EXTENSION-20261120: an opt-in extension of the shared kernel and the QSDsan twin; the base
  kernels do not move; it reproduces published data before any use.
* HOUSE-MADM1-LCFA-COMPOSITE-ALL-LEVERS-20261120: a composite of several published models so every lever is carried;
  free constants fitted jointly to published data; an unidentifiable term stays a labelled bracket.
* HOUSE-MADM1-LCFA-CALCIUM-PHREEQC-FITTED-20261120: calcium enters through soap chemistry from sourced constants
  (the same constants as the house PHREEQC definition), only residual constants fitted.
* HOUSE-MADM1-LCFA-TWO-POOLS-C18-C16-20261120: unsaturated C18:1 (oleate-type) and saturated C16 (palmitate-type)
  pools, each liquid / biomass-adsorbed / bentonite-adsorbed / calcium soap, with C18 and C16 degraders.
* HOUSE-MADM1-LCFA-ACCLIMATION-NAMED-BASES-20261120: the inhibition constants are NAMED bases (:data:`LCFA_BASES`),
  unacclimated the default; no dynamic health state.
* HOUSE-MADM1-LCFA-LIPID-AMMONIA-BRACKET-20261120: the lipid-ammonia relaxation is a non-governing bracket (not in v1's
  process set; an engine reports it beside, never in, a base case).
* HOUSE-MADM1-LCFA-ACETOCLAST-FORMS-M1-M2-HELDOUT-DECIDES-20261120: two acetoclast forms, M1 (non-competitive factor,
  :data:`MADM1_LCFA_EXTENSION`) and M2 (Zonta's reversible health state, :data:`MADM1_LCFA_M2_EXTENSION`), both fitted;
  the held-out qualification picks the governing one.
* HOUSE-MADM1-LCFA-C16-PRECIPITATE-POOL-20261120: a non-inhibitory solid C16 phase above its sourced solubility.
* HOUSE-MADM1-LCFA-SORBENT-INERT-SHARE-FITTED-20261120: the biomass sorbent is the guilds and decayed biomass in full
  plus a fitted share of the inert solids X_I.

Model backbone: Zonta, Alves, Flotats & Palatsi 2013, Water Res 47:1369, doi:10.1016/j.watres.2012.12.007 (LCFA-M1),
with its parameter tables from the author's thesis (Juznic-Zonta 2012, UPC, Ch. 3, Tables 3.1-3.5). Inhibition is
non-competitive on the LCFA ADSORBED ON BIOMASS (Zonta Eqs 2-3: "only S_fa,bio causes LCFA-inhibition"), on beta-
oxidation, hydrolysis and acetoclasts; on hydrogenotrophs only as a fitted bracket (Zonta: none; Palatsi et al. 2010
inhibit them). The inhibitor may be read per unit biomass (``m_lcfa_basis`` 1, Palatsi 2010 / Cavaleiro / Silva) or per
m3 (0, Zonta): the joint fit decides.

Departures from the printed model, stated: (1) one beta-oxidiser population per pool degrades from both sorbents
(Zonta's P3/P4 and P7/P8 share X_c18 / X_c16); (2) the oleate degraded on bentonite leaves its C16 remainder on
BENTONITE (Zonta Table 1 prints S_c18,s for P3, read as a slip); (3) Zonta's P5 desorption term reads k_des,ben
S_c18,ben (a slip): here every sorption row desorbs its own pool; (4) Zonta's thesis Table 3.2 and Palatsi 2012's
Langmuir K print the bentonite/biomass labels against their own text and curves: the sorption constants here are
set from a refit on the digitised D1 isotherms (capacities fitted, desorption derived from the
measured affinity, adsorption rates Zonta's with the labels the data show; HOUSE-MADM1-LCFA-ZONTA-CHECK-PASS-ON-DATA-FIT-20261120); (5) the
biomass sorbent is the kernel's guilds, the decayed biomass an engine holds outside the kernel's states
(``X_dec_sorbent``: Zonta's X_dec; 0 in the full mADM1, whose decay products join the particulate substrates, which do
not sorb) and a FITTED share ``f_sorb_XI`` of the inert solids X_I (Zonta: degraders + inerts + decayed biomass, with no
initial inerts in his tables; the whole granule's inert solids sorbing saturate the inhibitor at every high dose and
no form fits his sludge-B assays); (6) M2's health state
(thesis Eq. 3.3.37, dH/dt = r_max (1 - H) - S_fa,bio H; acetoclast uptake x H^gamma, Eq. 3.3.38) is carried as a
MATERIAL split of the acetoclasts into healthy X_ac and damaged X_acd (damage k_dmg S_inh X_ac, recovery r_max X_acd,
H = X_ac / (X_ac + X_acd)), so COD is conserved and a CSTR washes both out together; growth makes healthy cells and both
decay at b_ac, which Zonta's batch equation leaves out; (7) liquid C16 beyond its solubility precipitates as a solid
(X_ps16) that is neither inhibitory nor taken up, and redissolves first-order as the liquid falls below it: the
"adsorption, precipitation and entrapment" of long-exposed sludges (Cavaleiro 2008, Silva 2014; sodium palmitate's
Krafft point lies above digester temperature), the component set being the same under M1 (X_acd stays zero there).

Calcium soaps (Roy, Albagnac & Samain 1985, AEM 49:702, doi:10.1128/aem.49.3.702-705.1985): the soap forms from LIQUID
LCFA only (Ma et al. 2015, doi:10.1186/s13068-015-0322-z: Ca cannot release LCFA already on cells), is non-inhibitory,
and returns to the liquid as it dissolves (Roy: growth proceeded with the LCFA almost all precipitated); a direct-uptake
share of soap is a fitted bracket. The saturation ratio is read on the engine's own free Ca2+ activity and Davies
monovalent coefficient (derived symbols).

Twin indices: 86-100 (M1) / 86-103 (M2), i.e. after the micro-aeration extension's 85 when stacked on organic sulfur and micro-aeration; an
engine compiling this extension without them places the same rows directly after its last row, in this order (the
binding maps by process id). Base process 5 (uptake_LCFA from the liquid) is REPLACED (:data:`REPLACED_PROCESS_INDICES`)
by uptake from the adsorbed pools.
"""
from __future__ import annotations
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from typing import Mapping, Optional
from .expression import Expression, add, monod, multiply, named_factor, noncompetitive_inhibition, power, smooth_positive
from .madm1_biokinetics import DERIVED_PARAMETERS, BiokineticProcessDefinition, ComponentContent, KineticParameterDefinition, _h2, _hill_ph, _nutrients, _s, _st
from .madm1_sfe_kinetics import MADM1_SFE_DERIVED_SYMBOLS, MADM1_SFE_KERNEL
__all__ = ['LCFA_BASES', 'LCFA_COMPONENTS', 'LCFA_CONTENTS', 'LCFA_DERIVED_SYMBOLS', 'LCFA_ENGINE_COMPONENTS', 'LCFA_FACTORS', 'LCFA_PARAMETERS', 'LCFA_PROCESSES', 'LcfaExtension', 'LcfaParameter', 'LCFA_FORMS', 'MADM1_LCFA_EXTENSION', 'MADM1_LCFA_M2_EXTENSION', 'REPLACED_PROCESS_INDICES', 'lcfa_parameter_values', 'validate_lcfa_extension']
RULINGS = ('HOUSE-MADM1-LCFA-INHIBITION-EXTENSION-20261120', 'HOUSE-MADM1-LCFA-COMPOSITE-ALL-LEVERS-20261120', 'HOUSE-MADM1-LCFA-CALCIUM-PHREEQC-FITTED-20261120', 'HOUSE-MADM1-LCFA-TWO-POOLS-C18-C16-20261120', 'HOUSE-MADM1-LCFA-ACCLIMATION-NAMED-BASES-20261120', 'HOUSE-MADM1-LCFA-LIPID-AMMONIA-BRACKET-20261120', 'HOUSE-MADM1-LCFA-ZONTA-CHECK-PASS-ON-DATA-FIT-20261120', 'HOUSE-MADM1-LCFA-ACETOCLAST-FORMS-M1-M2-HELDOUT-DECIDES-20261120', 'HOUSE-MADM1-LCFA-C16-PRECIPITATE-POOL-20261120', 'HOUSE-MADM1-LCFA-SORBENT-INERT-SHARE-FITTED-20261120')
ZONTA_2013 = 'Zonta, Alves, Flotats & Palatsi 2013, Water Res 47:1369-1380, doi:10.1016/j.watres.2012.12.007'
ZONTA_THESIS = 'Juznic-Zonta 2012, Modeling Biotechnological Processes under Uncertainty, PhD thesis, UPC, Ch. 3'
ROY_1985 = 'Roy, Albagnac & Samain 1985, Appl Environ Microbiol 49:702-705, doi:10.1128/aem.49.3.702-705.1985'
MA_2015 = 'Ma et al. 2015, Biotechnol Biofuels 8:141, doi:10.1186/s13068-015-0322-z'
DU_RIETZ_VIA_MARINAKIS = 'Du Rietz 1957/1975 (mineral-processing proceedings) as read in Marinakis 1980, PhD thesis, Imperial College, pp.36, 128-129 [S]; band 1e-15 to 1e-16 in Foucaud 2019, PhD thesis, Universite de Lorraine, p.47 (Fuerstenau & Miller 1967 doi:10.1021/la00012a003 cited there)'
VAVRUSOVA_2013 = 'Vavrusova, Liang & Skibsted 2013, Food Chem 138:2415-2420, doi:10.1016/j.foodchem.2012.12.033 [U]'
HUBBE_2020 = 'Hubbe et al. 2020, BioResources 15:4591, doi:10.15376/biores.15.2.Hubbe (White 1950; Jukes & Schmidt 1935) [S]'
PALATSI_2012 = 'Palatsi et al. 2012, Water Res 46:5268-5278, doi:10.1016/j.watres.2012.07.008'
VORUM_1992 = 'Vorum, Brodersen, Kragh-Hansen & Pedersen 1992, Biochim Biophys Acta 1126:135-142, doi:10.1016/0005-2760(92)90283-2 [U]'
MUKERJEE_1971 = 'Mukerjee & Mysels 1971, Critical micelle concentrations of aqueous surfactant systems, NSRDS-NBS 36, doi:10.6028/nbs.nsrds.36'
MW_CA = 40.078
COD_PER_MOL_18 = 25.5 * 0.032
COD_PER_MOL_16 = 23.0 * 0.032
_M3_PER_L_INV = 1000.0
S_FA16, S_AB18, S_AB16, S_BN18, S_BN16 = ('S_fa16', 'S_ab18', 'S_ab16', 'S_bn18', 'S_bn16')
X_CS18, X_CS16, X_FA16, X_BEN = ('X_cs18', 'X_cs16', 'X_fa16', 'X_ben')
X_PS16, X_ACD = ('X_ps16', 'X_acd')

def _like(cid: str, template: str) -> ComponentContent:
    t = next((c for c in MADM1_SFE_KERNEL.components if c.component_id == template))
    return ComponentContent(cid, t.i_C, t.i_N, t.i_P, t.i_K, t.i_Mg, t.measured_as)
LCFA_CONTENTS: tuple[ComponentContent, ...] = (*(_like(c, 'S_fa') for c in (S_FA16, S_AB18, S_AB16, S_BN18, S_BN16, X_CS18, X_CS16, X_PS16)), _like(X_FA16, 'X_fa'), _like(X_ACD, 'X_ac'), ComponentContent(X_BEN, 0.0, 0.0, 0.0, 0.0, 0.0, 'TS'))
LCFA_COMPONENTS = tuple((c.component_id for c in LCFA_CONTENTS))
LCFA_ENGINE_COMPONENTS = {'S_Ca': "the engine's dissolved calcium (kg Ca/m3)"}
_SORBENT_BIOMASS = ('X_su', 'X_aa', 'X_fa', X_FA16, 'X_c4', 'X_pro', 'X_ac', X_ACD, 'X_h2', 'X_PAO', 'X_hSRB', 'X_aSRB', 'X_pSRB', 'X_c4SRB')

@dataclass(frozen=True)
class LcfaParameter(KineticParameterDefinition):
    """A parameter with its tag and band. Tags: [V] read in full text, [U] abstract, [S] secondary (named),
    [DERIVED] stated arithmetic on tagged values, [FITTED] the house joint fit (its stage named), [RULED],
    [ASSUMED] (always banded)."""
    tag: str = '[V]'
    low: Optional[float] = None
    high: Optional[float] = None
_TAGS = ('[V]', '[U]', '[S]', '[DERIVED]', '[FITTED]', '[RULED]', '[ASSUMED]')
BANDED_TAGS = ('[ASSUMED]', '[FITTED]')

def _m(name, value, unit, role, source, tag='[V]', low=None, high=None) -> LcfaParameter:
    return LcfaParameter(name, value, unit, role, source, tag, low, high)
_PKSP18 = 15.4
_PKSP_C18_0 = _PKSP18 + 2.0 * math.log10(2.3e-06 / 1.8e-08)
_PKSP16 = 0.5 * (_PKSP18 + _PKSP_C18_0)
LCFA_PARAMETERS: tuple[LcfaParameter, ...] = (_m('k_ads_bio', 0.35, 'm3/(kg COD d)', 'rate', ZONTA_THESIS + " Table 3.2 (printed under the bentonite label and 'd-1'; Eq. 3.3.34 needs m3/(kg COD d)): the labels are swapped, as the D1 isotherm refit shows (biomass binds tighter, bentonite holds more); not identifiable on its own (thesis p.75), the band is Zonta's prior", '[ASSUMED]', 0.01, 2.0), _m('k_des_bio', 0.35 / 3.5, '1/d', 'rate', "[DERIVED] k_ads_bio / K_L: the D1 refit's Langmuir affinity for sludge-A, K 1.01e-2 +- 0.18e-2 L/mg oleate = 3.50 m3/kg COD (x 1/2.89e-3), so the kinetic model's equilibrium is the measured isotherm (" + PALATSI_2012 + ' Fig. 1, digitised; refit)', '[DERIVED]'), _m('q_sat_bio', 1.105, 'kg COD/kg TS', 'capacity', "the D1 refit's Langmuir capacity for sludge-A, 382 +- 15 mg oleate/g TS x 2.89 g COD/g (" + PALATSI_2012 + ' Fig. 1, digitised; weighted Langmuir fit); band +-2 sd', '[FITTED]', 1.016, 1.194), _m('k_ads_ben', 0.4, 'm3/(kg COD d)', 'rate', ZONTA_THESIS + " Table 3.2 (printed under the biomass label; labels swapped as above); the band is Zonta's prior", '[ASSUMED]', 0.01, 2.0), _m('k_des_ben', 0.4 / 0.58, '1/d', 'rate', "[DERIVED] k_ads_ben / K_L: the D1 refit's bentonite affinity 1.68e-3 +- 0.16e-3 L/mg = 0.580 m3/kg COD; Zonta's own kinetic pair (0.4 / 0.64 = 0.63) agrees within 9 % (" + PALATSI_2012 + ' Fig. 1)', '[DERIVED]'), _m('q_sat_ben', 2.557, 'kg COD/kg TS', 'capacity', "the D1 refit's bentonite capacity, 885 +- 28 mg oleate/g TS x 2.89 g COD/g (" + PALATSI_2012 + ' Fig. 1, digitised); band +-2 sd', '[FITTED]', 2.393, 2.721), _m('f_sorb_XI', 1.0, '1', 'capacity', "share of the inert solids X_I that sorbs LCFA as biomass does (HOUSE-MADM1-LCFA-SORBENT-INERT-SHARE-FITTED-20261120): 1 until the joint fit binds it; Zonta's model carries no initial inerts (thesis Tables 3.3-3.7), so his sorbent is the guilds and decayed biomass alone; band 0-1", '[ASSUMED]', 0.0, 1.0), _m('TS_per_COD_X', 1.0 / (1.42 * 0.8), 'kg TS/kg COD', 'conversion', "biomass TS per kg COD: 1/(1.42 kg COD/kg VS x VS/TS); 1.42 the biomass ThOD (Henze et al. ASM convention); VS/TS 0.8 [ASSUMED] in a band 0.65-0.9 until the D1 sludge's own VS/TS (Palatsi 2012 Table 1) binds it", '[ASSUMED]', 1.0 / (1.42 * 0.9), 1.0 / (1.42 * 0.65)), _m('beta_ac', 0.0784, 'kg COD/kg COD', 'fraction', ZONTA_THESIS + ' Table 3.1; ' + ZONTA_2013), _m('beta_h2', 0.0196, 'kg COD/kg COD', 'fraction', ZONTA_THESIS + ' Table 3.1; ' + ZONTA_2013), _m('K_lcfa_fa', 0.324, 'kg COD/m3', 'inhibition', ZONTA_THESIS + ' Table 3.5 (M1, sludge-A, D3,A; journal Table 4: 0.324 +- 0.245): beta-oxidation and hydrolysis (the unacclimated basis, LCFA_BASES)'), _m('K_lcfa_ac', 0.045, 'kg COD/m3', 'inhibition', ZONTA_THESIS + ' Table 3.5 (journal Table 4: 0.045 +- 0.010): acetoclasts (the unacclimated basis)'), _m('K_lcfa_h2', 1000.0, 'kg COD/m3', 'inhibition', 'hydrogenotrophs: ' + ZONTA_2013 + " p.1373 inhibits none ('Contrary to other proposed models (Palatsi et al., 2010)'), so the default 1e3 is uninhibited; [ASSUMED] band down to K_lcfa_ac (as sensitive as the acetoclasts, the Palatsi 2010 reading [S via Zonta]); the joint fit decides", '[ASSUMED]', 0.045, 1000.0), _m('m_lcfa_basis', 0.0, '1', 'inhibition', "0 reads the inhibitor per m3 (Zonta 2013 Eqs 2-3); 1 per unit biomass, referred to X_ref_lcfa (Palatsi et al. 2010 [S via Zonta p.1370]; Ma 2015's inoculum-ratio series; Cavaleiro 2008 / Silva 2014 kg/kg); [ASSUMED] band 0-1, the joint fit (Ma's I/S series) decides", '[ASSUMED]', 0.0, 1.0), _m('X_ref_lcfa', 5.0 * 1.42, 'kg COD/m3', 'inhibition', 'the sorbent biomass the unacclimated K were fitted at: ' + PALATSI_2012 + " 5 g VSS/L x 1.42 kg COD/kg VS [DERIVED]; refined from the thesis's D3,A initial state in the implementation check", '[DERIVED]'), _m('pKsp_cs18', _PKSP18, '1', 'solubility', 'Ca(oleate)2 solubility product Ksp = a_Ca a_Ole^2 = 3.98e-16 at room temperature: ' + DU_RIETZ_VIA_MARINAKIS + '; no enthalpy sourced (38 C on the room-temperature value, stated)', '[S]'), _m('pKsp_cs16', _PKSP16, '1', 'solubility', 'Ca palmitate (2:1) [DERIVED] from ' + ROY_1985 + " Fig. 3 p.704 (soluble C14 ~ oleate 2.3 uM, C18:0 18 nM, same FA/Ca): C16 midway between pKsp 15.40 and 19.61; band those edges. Ca(OH)Pal 1:1 pKsp' 15.85 (" + VAVRUSOVA_2013 + ") is the 1:1 alternative carried by nu_cs16's band", '[ASSUMED]', _PKSP18, _PKSP_C18_0), _m('nu_cs18', 0.5, 'mol Ca/mol LCFA', 'stoichiometry', "Ca per oleate in the soap: 0.5 (2:1, the Ksp's own definition); band to 0.80, the precipitate Roy measured (88 mg oleate + 10 mg Ca per 100 mg, " + ROY_1985 + ' p.704)', '[ASSUMED]', 0.5, 0.8), _m('nu_cs16', 0.5, 'mol Ca/mol LCFA', 'stoichiometry', 'Ca per palmitate: 0.5 (2:1); band to 1.0, Ca(OH)Pal (' + VAVRUSOVA_2013 + "); Roy's stearate precipitate 0.46 (93 mg stearate + 6 mg Ca per 100 mg, p.704)", '[ASSUMED]', 0.46, 1.0), _m('pKa_lcfa', 4.9, '1', 'acid_base', 'monomer pKa of C16-C18 fatty acids, 4.9-5.06 (' + HUBBE_2020 + '): at digester pH the liquid LCFA is the anion; the aggregate pKa is a phase property and is not used as a monomer constant (thermodynamic screen)', '[S]'), _m('k_cs', 0.32, '1/d', 'rate', 'soap precipitation / dissolution rate constant: 0.32 +- 0.09 /d for Ca(OH)Pal at 25 C (' + VAVRUSOVA_2013 + '); [ASSUMED] band two decades either side until the joint fit (Ma 2015 Ca series) binds it', '[ASSUMED]', 0.0032, 32.0), _m('f_cs_direct', 0.0, '1', 'rate', 'share of beta-oxidation that may draw on soap directly (0: soap is used only as it dissolves). Evidence conflicts (Ca palmitate 2.2x the methane of palmitic acid, Wu 2022 [U]; no degradation in 110 d, He 2015 [U]); [ASSUMED] band 0-1, fitted', '[ASSUMED]', 0.0, 1.0), _m('S_sol16', 1e-06 * _M3_PER_L_INV * COD_PER_MOL_16, 'kg COD/m3', 'solubility', 'dissolved C16 (palmitate) above which a solid forms: ' + VORUM_1992 + " (37 C, phosphate buffer pH 7.4: palmitate aggregates below 1e-6 mol/L; x 1e3 L/m3 x 0.736 kg COD/mol = 7.36e-4 kg COD/m3; the value before 2026-11-21 dropped the 1e3 and sat 1000x low); band to sodium palmitate's CMC 2.1e-3 mol/L at 50 C, itself below its Krafft point, so an upper bound on its solubility at digester temperature (" + MUKERJEE_1971 + ' cpd 300 p.147; Krafft point 59 C [S Lin in Wolfrum 2018 p.61])', '[U]', 1e-06 * _M3_PER_L_INV * COD_PER_MOL_16, 0.0021 * _M3_PER_L_INV * COD_PER_MOL_16), _m('ps16_smoothing', 0.001, '1', 'numerical', "width of the precipitate's saturation switch on the saturation ratio S_fa16/S_sol16 (dimensionless; _saturation_switch): an [ASSUMED] numerical guard. Below 1e-6 the switch is a corner the integrator chatters on (stage 1c sat 7 h at S_fa16 = S_sol16, slope 0.5 -> 4.6e5 /d); it moves the equilibrium by eps/2 sqrt(S_sol16/X_ps16) in the ratio, < 1e-5 at a standing precipitate", '[ASSUMED]', 1e-06, 0.01), _m('k_ps16', 0.32, '1/d', 'rate', 'C16 precipitation / redissolution rate constant: the Ca(OH)Pal precipitation rate (' + VAVRUSOVA_2013 + ') as the analog; [ASSUMED] band two decades either side, fitted', '[ASSUMED]', 0.0032, 32.0), _m('k_dmg_ac', 1.0, 'm3/(kg COD d)', 'rate', 'acetoclast damage per unit inhibitor: ' + ZONTA_THESIS + ' Eq. 3.3.37 writes the damage term S_fa,bio H with a unit coefficient; band two decades either side for the joint fit', '[V]', 0.01, 100.0), _m('r_max_ac', 0.066, '1/d', 'rate', 'maximum acetoclast recovery rate: ' + ZONTA_THESIS + " Table 3.7 (M2, sludge-A, D3,A); band Zonta's prior", '[V]', 0.0001, 2.0), _m('gamma_ac', 2.415, '1', 'inhibition', 'state-of-health coefficient (acetoclast uptake x H^gamma): ' + ZONTA_THESIS + " Table 3.7; band Zonta's prior 1-5", '[V]', 1.0, 5.0), _m('ac_health_floor', 1e-12, 'kg COD/m3', 'numerical', 'numerical floor under X_ac + X_acd in H (an [ASSUMED] guard)', '[ASSUMED]', 1e-15, 1e-09), _m('bio_cod_floor', 1e-09, 'kg COD/m3', 'numerical', 'numerical floor under the sorbent biomass in the per-biomass inhibitor (an [ASSUMED] guard: changes the inhibitor by < 1e-9 relative at any biomass > 1 g COD/m3)', '[ASSUMED]', 1e-12, 1e-06))
LCFA_DERIVED_SYMBOLS = {'a_Ca': "free Ca2+ activity (mol/L) on the engine's own speciation (twin: Davies; WaterTAP: its acid-base)", 'gamma_1': "monovalent activity coefficient on the engine's own Davies ionic strength", 'u_unsat': 'the unsaturated (C18:1-type) share of the lipid COD entering hydrolysis: a FEED property, blend-weighted by lipid COD; never defaulted (an unassayed fat feed carries a literature bracket, named)', 'soap_smoothing': 'engine-bound width of the soap saturation switch on Omega^1/3 (dimensionless; _saturation_switch; twin: 1e-3)', 'X_dec_sorbent': "decayed biomass the engine holds outside the kernel's states, sorbing LCFA in full (kg COD/m3): Zonta's scaffold X_dec; the full mADM1 merges decay into X_ch/X_pr/X_li, which do not sorb, and binds 0"}

def _sum(*names: str) -> Expression:
    return add(*(_s(n) for n in names))
_X_BIO = add(_sum(*_SORBENT_BIOMASS), multiply(_s('f_sorb_XI'), _s('X_I')), _s('X_dec_sorbent'))
_INHIBITOR = multiply(_sum(S_AB18, S_AB16), power(multiply(_s('X_ref_lcfa'), power(add(_X_BIO, _s('bio_cod_floor')), -1.0)), _s('m_lcfa_basis')))
I_LCFA_FA = named_factor('I_lcfa_fa', noncompetitive_inhibition(_INHIBITOR, _s('K_lcfa_fa')))
I_LCFA_AC = named_factor('I_lcfa_ac', noncompetitive_inhibition(_INHIBITOR, _s('K_lcfa_ac')))
I_LCFA_H2 = named_factor('I_lcfa_h2', noncompetitive_inhibition(_INHIBITOR, _s('K_lcfa_h2')))
LCFA_FACTORS: dict[int, Expression] = {0: I_LCFA_FA, 1: I_LCFA_FA, 2: I_LCFA_FA, 9: I_LCFA_AC, 10: I_LCFA_H2}
REPLACED_PROCESS_INDICES = (5,)
_HYD_LI = next((p for p in MADM1_SFE_KERNEL.processes if p.process_id == 'hydrolysis_lipids'))
_DECAY_FA = next((p for p in MADM1_SFE_KERNEL.processes if p.process_id == 'decay_Xfa'))
_DECAY_AC = next((p for p in MADM1_SFE_KERNEL.processes if p.process_id == 'decay_Xac'))

def _one_minus(*names: str) -> Expression:
    return add(1.0, *(multiply(-1.0, _s(n)) for n in names))

@dataclass(frozen=True)
class LcfaProcessDefinition(BiokineticProcessDefinition):
    """A process of the LCFA extension; ``index`` its full-stack twin index; rates per m3 of liquid per day; may be a
    NET rate (sorption, soap) whose sign is the direction."""
    equations: str = ''

def _sorption(pid: str, index: int, liquid: str, adsorbed: str, sorbent: Expression, k_ads: str, k_des: str, q_sat: str, eq: str) -> LcfaProcessDefinition:
    capacity = multiply(_s(q_sat), sorbent)
    rate = add(multiply(_s(k_ads), _s(liquid), add(capacity, multiply(-1.0, _s(adsorbed)))), multiply(-1.0, _s(k_des), _s(adsorbed)))
    return LcfaProcessDefinition(pid, index, rate, liquid, {liquid: _st(x=-1.0)['x'], adsorbed: _st(x=1.0)['x']}, None, equations=eq)
_BIO_TS = multiply(_s('TS_per_COD_X'), _X_BIO)
_UPTAKE_INHIBITION = multiply(_nutrients(), _hill_ph('aa'), _h2('KI_h2_fa'), I_LCFA_FA)

def _uptake18(pid: str, index: int, pool: str, remainder_to: str, eq: str) -> LcfaProcessDefinition:
    """Zonta P3/P4: C18 from a sorbed pool -> acetate, H2, X_fa and a C16 remainder on the same sorbent."""
    rate = multiply(_s('k_fa'), _s('X_fa'), monod(_s(pool), _s('K_fa')))
    stoich = {pool: _st(x=-1.0)['x'], 'X_fa': _s('Y_fa'), 'S_ac': multiply(_one_minus('Y_fa'), _s('beta_ac')), 'S_h2': multiply(_one_minus('Y_fa'), _s('beta_h2')), remainder_to: multiply(_one_minus('Y_fa'), _one_minus('beta_ac', 'beta_h2'))}
    return LcfaProcessDefinition(pid, index, rate, pool, stoich, _UPTAKE_INHIBITION, equations=eq)

def _uptake16(pid: str, index: int, pool: str, eq: str) -> LcfaProcessDefinition:
    """Zonta P7/P8: C16 from a sorbed pool -> acetate (1 - alpha), H2 alpha, X_fa16 (alpha = the kernel's 1 - f_ac_fa)."""
    rate = multiply(_s('k_fa'), _s(X_FA16), monod(_s(pool), _s('K_fa')))
    stoich = {pool: _st(x=-1.0)['x'], X_FA16: _s('Y_fa'), 'S_ac': multiply(_one_minus('Y_fa'), _s('f_ac_fa')), 'S_h2': multiply(_one_minus('Y_fa'), _one_minus('f_ac_fa'))}
    return LcfaProcessDefinition(pid, index, rate, pool, stoich, _UPTAKE_INHIBITION, equations=eq)

def _omega(liquid: str, pksp: str, cod_per_mol: float) -> Expression:
    """Soap saturation ratio a_Ca (gamma_1 f_dep [R-])^2 / Ksp, [R-] the liquid LCFA in mol/L, f_dep = Ka/(Ka + H).
    The liquid pool is kg COD/m3 and ``cod_per_mol`` kg COD/mol, so S_l / cod_per_mol is mol/m3: x 1e-3 to mol/L, the
    basis of Ksp and of a_Ca (``test_soap_saturation_ratio_is_on_mol_per_litre``)."""
    ka = power(10.0, multiply(-1.0, _s('pKa_lcfa')))
    f_dep = multiply(ka, power(add(ka, _s('H_ion')), -1.0))
    anion = multiply(_s('gamma_1'), f_dep, _s(liquid), 0.001 / cod_per_mol)
    return multiply(_s('a_Ca'), power(anion, 2.0), power(10.0, _s(pksp)))

def _vanishing_positive(x: Expression, eps: Expression) -> Expression:
    """x sigma(x), sigma(x) = (1 + x / sqrt(x^2 + eps^2)) / 2: ~x above 0, ~0 below, EXACTLY 0 at 0 and smooth through
    it (smooth_positive is eps/2 at 0, which a dissolution term would turn into an offset of the equilibrium)."""
    return multiply(0.5, x, add(1.0, multiply(x, power(add(power(x, 2.0), power(eps, 2.0)), -0.5))))

def _saturation_switch(formed: Expression, solid: Expression, ratio: Expression, eps: Expression) -> Expression:
    """Net formation of a solid from its liquid at saturation ratio ``ratio``: formed sp(ratio - 1, eps) - solid
    (1 - ratio) sigma(1 - ratio, eps). Precipitation above saturation, first-order redissolution below it, zero at
    saturation with a standing solid, one dimensionless width ``eps`` on BOTH terms and no corner: the earlier form
    smoothed each term with its own units (1e-9 on a dimensionless ratio), a corner where the slope jumps by
    solid / formed, which stalls the integrator wherever the system sits at saturation."""
    return add(multiply(formed, smooth_positive(add(ratio, -1.0), eps)), multiply(-1.0, solid, _vanishing_positive(add(1.0, multiply(-1.0, ratio)), eps)))

def _soap_switch(formed: Expression, solid: Expression, ratio: Expression, eps: Expression) -> Expression:
    """_saturation_switch with its formation term lifted to vanish at ratio 0: formed [sp(ratio - 1, eps) -
    sp(-1, eps) (1 - ratio)] - solid (1 - ratio) sigma(1 - ratio, eps). A soap's ratio is 0 whenever its calcium is
    (Omega = a_Ca (anion)^2 / Ksp), and sp(-1, eps) = eps^2 / 4 (~2.5e-7) kept forming soap from calcium that is not
    there, driving S_Ca below zero (the held-out no-calcium cases, 2026-11-22: a negative CCM IAP on day 1); the kernel's
    rates vanish at zero inventory. The lift is linear in the ratio, so saturation, the slope through it and the
    redissolution are unchanged; the formation term is convex, 0 at ratio 0 and increasing, so never negative."""
    floor = smooth_positive(-1.0, eps)
    formation = add(smooth_positive(add(ratio, -1.0), eps), multiply(-1.0, floor, add(1.0, multiply(-1.0, ratio))))
    return add(multiply(formed, formation), multiply(-1.0, solid, _vanishing_positive(add(1.0, multiply(-1.0, ratio)), eps)))

def _soap(pid: str, index: int, liquid: str, soap: str, pksp: str, nu: str, cod_per_mol: float, eq: str) -> LcfaProcessDefinition:
    """Net soap formation (kg LCFA COD/m3/d): k_cs x _soap_switch(S_l, X_cs, Omega^1/3); Ca on S_Ca."""
    root = power(_omega(liquid, pksp, cod_per_mol), 1.0 / 3.0)
    rate = multiply(_s('k_cs'), _soap_switch(_s(liquid), _s(soap), root, _s('soap_smoothing')))
    ca_per_cod = multiply(_s(nu), MW_CA * 0.001 / cod_per_mol)
    stoich = {liquid: _st(x=-1.0)['x'], soap: _st(x=1.0)['x'], 'S_Ca': multiply(-1.0, ca_per_cod)}
    return LcfaProcessDefinition(pid, index, rate, liquid, stoich, None, equations=eq)

def _soap_uptake(pid: str, index: int, soap: str, biomass: str, products: Mapping[str, Expression], nu: str, cod_per_mol: float, eq: str) -> LcfaProcessDefinition:
    """The fitted direct share: f_cs_direct k_fa X Monod(X_cs) I; the soap's Ca returns to S_Ca. Monod on the soap
    itself, 0 at no soap: the former floor inside it (Monod(X_cs + 1e-9)) took up soap that was not there, the pool
    went negative and the soap switch's redissolution of a negative solid then drew S_Ca below zero."""
    rate = multiply(_s('f_cs_direct'), _s('k_fa'), _s(biomass), monod(_s(soap), _s('K_fa')))
    stoich = {soap: _st(x=-1.0)['x'], **products, 'S_Ca': multiply(_s(nu), MW_CA * 0.001 / cod_per_mol)}
    return LcfaProcessDefinition(pid, index, rate, soap, stoich, _UPTAKE_INHIBITION, equations=eq)
_SAT_SHARE = LcfaProcessDefinition('lipid_hydrolysis_saturated_share', 86, multiply(_one_minus('u_unsat'), _s('f_fa_li'), _HYD_LI.rate, I_LCFA_FA), 'S_fa', {'S_fa': _st(x=-1.0)['x'], S_FA16: _st(x=1.0)['x']}, None, equations="(1 - u_unsat) of the LCFA the base lipid hydrolysis releases is C16-type: moved S_fa -> S_fa16 at the base row's own (LCFA-inhibited) rate (HOUSE-MADM1-LCFA-TWO-POOLS-C18-C16-20261120)")
_C18_PRODUCTS = {'X_fa': _s('Y_fa'), 'S_ac': multiply(_one_minus('Y_fa'), _s('beta_ac')), 'S_h2': multiply(_one_minus('Y_fa'), _s('beta_h2')), S_AB16: multiply(_one_minus('Y_fa'), _one_minus('beta_ac', 'beta_h2'))}
_C16_PRODUCTS = {X_FA16: _s('Y_fa'), 'S_ac': multiply(_one_minus('Y_fa'), _s('f_ac_fa')), 'S_h2': multiply(_one_minus('Y_fa'), _one_minus('f_ac_fa'))}
LCFA_PROCESSES: tuple[LcfaProcessDefinition, ...] = (_SAT_SHARE, _sorption('sorption_C18_biomass', 87, 'S_fa', S_AB18, _BIO_TS, 'k_ads_bio', 'k_des_bio', 'q_sat_bio', 'Zonta P1 / thesis Eq. 3.3.34'), _sorption('sorption_C18_bentonite', 88, 'S_fa', S_BN18, _s(X_BEN), 'k_ads_ben', 'k_des_ben', 'q_sat_ben', 'Zonta P2'), _sorption('sorption_C16_biomass', 89, S_FA16, S_AB16, _BIO_TS, 'k_ads_bio', 'k_des_bio', 'q_sat_bio', 'Zonta P5 (desorbing its own pool; the printed k_des,ben S_c18,ben is a slip)'), _sorption('sorption_C16_bentonite', 90, S_FA16, S_BN16, _s(X_BEN), 'k_ads_ben', 'k_des_ben', 'q_sat_ben', 'Zonta P6'), _uptake18('uptake_C18_biomass', 91, S_AB18, S_AB16, 'Zonta P4 (oleate on biomass -> palmitate remainder on biomass)'), _uptake18('uptake_C18_bentonite', 92, S_BN18, S_BN16, 'Zonta P3 (remainder left on bentonite; the printed S_c18,s read as a slip)'), _uptake16('uptake_C16_biomass', 93, S_AB16, 'Zonta P8'), _uptake16('uptake_C16_bentonite', 94, S_BN16, 'Zonta P7'), LcfaProcessDefinition('decay_Xfa16', 95, multiply(_s('b_fa'), _s(X_FA16)), X_FA16, {**{k: v for k, v in _DECAY_FA.stoichiometry.items() if k != 'X_fa'}, X_FA16: _st(x=-1.0)['x']}, None, equations="the kernel's decay_Xfa row on X_fa16"), _soap('calcium_soap_C18', 96, 'S_fa', X_CS18, 'pKsp_cs18', 'nu_cs18', COD_PER_MOL_18, "net Ca(oleate) precipitation/dissolution toward pKsp_cs18 on the engine's a_Ca and gamma_1"), _soap('calcium_soap_C16', 97, S_FA16, X_CS16, 'pKsp_cs16', 'nu_cs16', COD_PER_MOL_16, 'net Ca(palmitate) precipitation/dissolution toward pKsp_cs16'), _soap_uptake('uptake_soap_C18', 98, X_CS18, 'X_fa', _C18_PRODUCTS, 'nu_cs18', COD_PER_MOL_18, 'the fitted direct share of soap beta-oxidation (f_cs_direct, 0 by default)'), _soap_uptake('uptake_soap_C16', 99, X_CS16, X_FA16, _C16_PRODUCTS, 'nu_cs16', COD_PER_MOL_16, 'the fitted direct share, C16'))
PRECIPITATION_C16 = LcfaProcessDefinition('precipitation_C16', 100, multiply(_s('k_ps16'), _saturation_switch(_s('S_sol16'), _s(X_PS16), multiply(_s(S_FA16), power(_s('S_sol16'), -1.0)), _s('ps16_smoothing'))), S_FA16, {S_FA16: _st(x=-1.0)['x'], X_PS16: _st(x=1.0)['x']}, None, equations='net C16 precipitation above S_sol16 / first-order redissolution below it (HOUSE-MADM1-LCFA-C16-PRECIPITATE-POOL-20261120)')
M2_PROCESSES: tuple[LcfaProcessDefinition, ...] = (LcfaProcessDefinition('damage_Xac', 101, multiply(_s('k_dmg_ac'), _INHIBITOR, _s('X_ac')), 'X_ac', {'X_ac': _st(x=-1.0)['x'], X_ACD: _st(x=1.0)['x']}, None, equations='the damage term of Eq. 3.3.37 on the healthy acetoclasts'), LcfaProcessDefinition('recovery_Xac', 102, multiply(_s('r_max_ac'), _s(X_ACD)), X_ACD, {X_ACD: _st(x=-1.0)['x'], 'X_ac': _st(x=1.0)['x']}, None, equations='the recovery term of Eq. 3.3.37 (r_max (1 - H) of the population)'), LcfaProcessDefinition('decay_Xacd', 103, multiply(_s('b_ac'), _s(X_ACD)), X_ACD, {**{k: v for k, v in _DECAY_AC.stoichiometry.items() if k != 'X_ac'}, X_ACD: _st(x=-1.0)['x']}, None, equations="the kernel's decay_Xac row on X_acd"))
_HEALTH = multiply(_s('X_ac'), power(add(_s('X_ac'), _s(X_ACD), _s('ac_health_floor')), -1.0))
I_AC_HEALTH = named_factor('I_ac_health', power(_HEALTH, add(_s('gamma_ac'), -1.0)))
LCFA_BASES: dict[str, dict] = {'unacclimated_zonta_2013': {'K_lcfa_fa': 0.324, 'K_lcfa_ac': 0.045, 'default': True, 'source': ZONTA_THESIS + ' Table 3.5; ' + ZONTA_2013 + ' Table 4'}, 'acclimated': {'K_lcfa_fa': 4.862, 'K_lcfa_ac': 0.9741, 'source': 'house joint fit stage 3 (M1, m = 1) on Silva et al. 2014 and Cavaleiro et al. 2008'}}

@dataclass(frozen=True)
class LcfaExtension:
    extension_id: str
    base_kernel_id: str
    base_kernel_sha256: str
    contents: tuple[ComponentContent, ...]
    engine_components: Mapping[str, str]
    parameters: tuple[LcfaParameter, ...]
    processes: tuple[LcfaProcessDefinition, ...]
    factors: Mapping[int, Expression]
    replaced_process_indices: tuple[int, ...]
    derived_symbols: Mapping[str, str]
    bases: Mapping[str, Mapping]
    source: str
    acetoclast_form: str = 'M1'

    @property
    def component_ids(self) -> tuple[str, ...]:
        return tuple((c.component_id for c in self.contents))

    def parameter(self, name: str) -> LcfaParameter:
        for p in self.parameters:
            if p.name == name:
                return p
        raise KeyError(name)

    def parameter_values(self) -> dict[str, float]:
        return {p.name: float(p.value) for p in self.parameters}

    @property
    def sha256(self) -> str:

        def stoich(mapping):
            return sorted(((k, v.to_dict()) for k, v in mapping.items()))
        body = {'extension_id': self.extension_id, 'base': [self.base_kernel_id, self.base_kernel_sha256], 'contents': [sorted(vars(c).items()) for c in self.contents], 'engine_components': dict(self.engine_components), 'parameters': [sorted(vars(p).items()) for p in self.parameters], 'processes': [[p.process_id, p.index, p.reference_component, p.rate.to_dict(), stoich(p.stoichiometry)] for p in self.processes], 'factors': {str(k): v.to_dict() for k, v in sorted(self.factors.items())}, 'replaced': list(self.replaced_process_indices), 'derived_symbols': dict(self.derived_symbols), 'bases': {k: dict(v) for k, v in sorted(self.bases.items())}, 'source': self.source, 'acetoclast_form': self.acetoclast_form}
        return hashlib.sha256(json.dumps(body, sort_keys=True, default=str).encode()).hexdigest()

def lcfa_parameter_values(overrides: Optional[Mapping[str, float]]=None, *, basis: Optional[str]=None, extension: Optional['LcfaExtension']=None) -> dict[str, float]:
    """The S/Fe kernel's parameters, its derived stoichiometric parameters and this extension's, with a NAMED inhibition
    basis (default: the one marked default) and ``overrides`` applied; an unknown name or basis is refused."""
    from .madm1_biokinetics import derived_parameter_values
    ext = extension or MADM1_LCFA_EXTENSION
    values = {**MADM1_SFE_KERNEL.parameter_values(), **ext.parameter_values()}
    chosen = basis or next((k for k, v in ext.bases.items() if v.get('default')))
    if chosen not in ext.bases:
        raise KeyError(f'LCFA inhibition basis {chosen!r} is not one of {sorted(ext.bases)}')
    values.update({k: float(v) for k, v in ext.bases[chosen].items() if k.startswith('K_lcfa')})
    for name, value in (overrides or {}).items():
        if name not in values:
            raise KeyError(f'{name!r} is not a parameter of the S/Fe kernel or {ext.extension_id}')
        values[name] = float(value)
    values.update(derived_parameter_values(values))
    return values

def _symbols(expression: Expression) -> set[str]:
    found: set[str] = set()

    def walk(node):
        if isinstance(node, dict):
            if node.get('op') == 'symbol':
                found.add(node['name'])
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)
    walk(expression.to_dict())
    return found

def _value(expression: Expression, values: Mapping[str, float]) -> float:
    data = expression.to_dict()

    def ev(node):
        op = node['op']
        if op == 'constant':
            return float(node['value'])
        if op == 'symbol':
            return float(values[node['name']])
        if op == 'add':
            return sum((ev(v) for v in node['values']))
        if op == 'multiply':
            out = 1.0
            for v in node['values']:
                out *= ev(v)
            return out
        if op == 'power':
            return ev(node['left']) ** ev(node['right'])
        raise ValueError(f'a stoichiometric coefficient may not use {op!r}')
    return ev(data)
_DOI = re.compile('doi:10\\.\\d{4,9}/\\S+')

def validate_lcfa_extension(ext: 'LcfaExtension') -> None:
    """Refuse an extension that would not compile against its base or does not close (COD, Ca, C/N/P via carriers)."""
    base = MADM1_SFE_KERNEL
    if ext.base_kernel_sha256 != base.sha256:
        raise ValueError('the LCFA extension is defined against a different S/Fe kernel')
    clash = set(ext.component_ids) & set(base.component_ids)
    if clash:
        raise ValueError(f'LCFA components already in the base: {sorted(clash)}')
    params = {p.name for p in base.parameters} | {p.name for p in ext.parameters}
    if len(params) != len(base.parameters) + len(ext.parameters):
        raise ValueError('an LCFA parameter shadows a base-kernel parameter')
    for p in ext.parameters:
        if p.tag not in _TAGS:
            raise ValueError(f'{p.name}: tag {p.tag!r} is not one of {_TAGS}')
        if p.tag in BANDED_TAGS and (p.low is None or p.high is None):
            raise ValueError(f'{p.name}: an {p.tag} value carries its band (low, high)')
        if p.low is not None and (not p.low <= p.value):
            raise ValueError(f"{p.name}: default {p.value} below its band's low edge {p.low}")
        if p.high is not None and (not p.value <= p.high):
            raise ValueError(f"{p.name}: default {p.value} above its band's high edge {p.high}")
        if p.tag not in ('[ASSUMED]', '[RULED]') and (not _DOI.search(p.source)) and ('thesis' not in p.source):
            raise ValueError(f'{p.name}: neither a DOI nor a thesis locator nor an [ASSUMED]/[RULED] reason')
    liquid = set(base.component_ids) | set(ext.component_ids) | set(ext.engine_components)
    symbols = params | set(DERIVED_PARAMETERS) | set(base.derived_symbols) | set(MADM1_SFE_DERIVED_SYMBOLS) | set(ext.derived_symbols) | liquid
    values = lcfa_parameter_values(extension=ext)
    cod = {c.component_id: 1.0 for c in (*base.components, *ext.contents) if c.measured_as == 'COD'}
    first = ext.processes[0].index
    for offset, proc in enumerate(ext.processes):
        if proc.index != first + offset:
            raise ValueError(f'{proc.process_id}: index {proc.index}, expected {first + offset}')
        for expr in (proc.rate, *proc.stoichiometry.values()):
            unknown = _symbols(expr) - symbols
            if unknown:
                raise ValueError(f'{proc.process_id}: reads unknown symbols {sorted(unknown)}')
        if set(proc.stoichiometry) - liquid:
            raise ValueError(f'{proc.process_id}: stoichiometry names unknown {sorted(set(proc.stoichiometry) - liquid)}')
        if proc.stoichiometry.keys() & set(base.conserved_carriers.values()):
            raise ValueError(f'{proc.process_id}: a conserved carrier is closed, never stated')
        for edge in ('value', 'low', 'high'):
            at = dict(values)
            for p in ext.parameters:
                v = getattr(p, edge) if edge != 'value' else p.value
                if v is not None:
                    at[p.name] = float(v)
            at['u_unsat'] = 0.5
            rows = {k: _value(v, at) for k, v in proc.stoichiometry.items()}
            cod_row = sum((c * cod.get(k, 0.0) for k, c in rows.items()))
            if abs(cod_row) > 1e-12:
                raise ValueError(f'{proc.process_id}: the COD row does not close at the {edge} edges ({cod_row!r})')
            ca_soap = {X_CS18: at['nu_cs18'] * MW_CA * 0.001 / COD_PER_MOL_18, X_CS16: at['nu_cs16'] * MW_CA * 0.001 / COD_PER_MOL_16}
            ca_row = rows.get('S_Ca', 0.0) + sum((rows.get(k, 0.0) * f for k, f in ca_soap.items()))
            if abs(ca_row) > 1e-12:
                raise ValueError(f'{proc.process_id}: the Ca row does not close at the {edge} edges ({ca_row!r})')
    targets = {p.index: p for p in base.processes}
    for index, factor in ext.factors.items():
        if index not in targets:
            raise ValueError(f'an LCFA factor targets {index}, not a process of the S/Fe kernel')
        unknown = _symbols(factor) - symbols
        if unknown:
            raise ValueError(f'the LCFA factor on {index} reads unknown symbols {sorted(unknown)}')
    for index in ext.replaced_process_indices:
        if targets.get(index) is None or targets[index].process_id != 'uptake_LCFA':
            raise ValueError(f'the LCFA extension may replace only uptake_LCFA, not {index}')
    defaults = [k for k, v in ext.bases.items() if v.get('default')]
    if len(defaults) != 1:
        raise ValueError(f'exactly one default LCFA basis, found {defaults}')
    for name, b in ext.bases.items():
        if set((k for k in b if k.startswith('K_lcfa'))) - params:
            raise ValueError(f'basis {name} names an unknown constant')
_SOURCE = '; '.join(RULINGS) + f'; backbone {ZONTA_2013} (LCFA-M1) with {ZONTA_THESIS} Tables 3.1-3.7; calcium soaps {ROY_1985}, {DU_RIETZ_VIA_MARINAKIS}; Ca timing {MA_2015}; C16 solubility {VORUM_1992}, {MUKERJEE_1971}'

def _extension(form: str) -> LcfaExtension:
    m2 = form == 'M2'
    return LcfaExtension(extension_id=f'madm1_lcfa_{form.lower()}_v1', base_kernel_id=MADM1_SFE_KERNEL.kernel_id, base_kernel_sha256=MADM1_SFE_KERNEL.sha256, contents=LCFA_CONTENTS, engine_components=LCFA_ENGINE_COMPONENTS, parameters=LCFA_PARAMETERS, processes=LCFA_PROCESSES + (PRECIPITATION_C16,) + (M2_PROCESSES if m2 else ()), factors={**LCFA_FACTORS, 9: I_AC_HEALTH} if m2 else dict(LCFA_FACTORS), replaced_process_indices=REPLACED_PROCESS_INDICES, derived_symbols=LCFA_DERIVED_SYMBOLS, bases=LCFA_BASES, source=_SOURCE, acetoclast_form=form)
MADM1_LCFA_EXTENSION = _extension('M1')
MADM1_LCFA_M2_EXTENSION = _extension('M2')
LCFA_FORMS = {'M1': MADM1_LCFA_EXTENSION, 'M2': MADM1_LCFA_M2_EXTENSION}
for _ext in LCFA_FORMS.values():
    validate_lcfa_extension(_ext)
