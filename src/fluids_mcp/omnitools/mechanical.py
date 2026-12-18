"""Mechanical tools delegate to the shared deterministic calculation library."""
from puran_mcp_support import fluid_mechanics
from puran_mcp_support.fluid_mechanics import EductorInput, NoiseInput, ReliefValveInput

def _suction_schema():
    try:
        from puran_mcp_support.pump_suction import SuctionBasis
    except ModuleNotFoundError as exc:
        if exc.name != 'puran_mcp_support.pump_suction':
            raise
        from pathlib import Path
        import puran_mcp_support
        for parent in Path(__file__).resolve().parents:
            candidate = parent / 'libs/mcp-engineering-support/src/puran_mcp_support'
            if (candidate / 'pump_suction.py').is_file():
                puran_mcp_support.__path__.insert(0, str(candidate))
                break
        from puran_mcp_support.pump_suction import SuctionBasis
    return SuctionBasis
SuctionBasis = _suction_schema()

def pump_suction_check(request: SuctionBasis) -> dict:
    """Source-bound suction NPSHa and vendor NPSHr comparison, SI units.

    Supply minimum liquid level and pump centreline on the same datum, surface
    and atmospheric pressures, vapour pressure, density, and suction losses at
    the stated flow, with source_refs for every physical input and the material.
    Missing facts, vendor curve or margin basis remain named holds. Preserve
    negative NPSHa; discharge head is not a suction basis.
    """
    from puran_mcp_support.pump_suction import available_npsh
    return available_npsh(request)
pump_speed_curve = getattr(fluid_mechanics, 'pump_speed_curve', None)

def relief_valve_size(request: ReliefValveInput) -> dict:
    """API 520 gas/steam/liquid sizing; API 521 case/load supplied. SI units.

    Missing set pressure, back pressure, case/load/factors or fire basis return
    named holds. Set pressure is Pa gauge; back pressure is Pa absolute.
    """
    from puran_mcp_support.fluid_mechanics import relief_valve_size as calculate
    return calculate(request)

def valve_noise(request: NoiseInput) -> dict:
    """IEC 60534 gas/liquid valve noise, or API 521 unweighted flare-tip noise.

    Explicit SI properties, geometry, correction factors and basis are required.
    Select the correlation; API 521 is not an IEC valve-noise calculation.
    """
    from puran_mcp_support.fluid_mechanics import valve_noise as calculate
    return calculate(request)

def eductor_size(request: EductorInput) -> dict:
    """Single-phase liquid jet eductor; exactly two unknowns, SI inputs.

    Explicit material, diffuser geometry and loss coefficients; no gas or
    cavitation-qualified ejector design. Uses fluids.jet_pump.
    """
    from puran_mcp_support.fluid_mechanics import eductor_size as calculate
    return calculate(request)
