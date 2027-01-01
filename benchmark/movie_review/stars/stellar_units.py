"""CGS conversion factors for simulations in units G = c = M_sun = 1."""
from decimal import Decimal, localcontext
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from tools.physical_constants import CGS_SOURCE_DECIMALS


# Derive the units before rounding them to the working precision of the plots.
with localcontext() as ctx:
    ctx.prec = 40
    _gm = Decimal(CGS_SOURCE_DECIMALS["SOLAR_MASS_PARAMETER"])
    _c = Decimal(CGS_SOURCE_DECIMALS["SPEED_OF_LIGHT"])
    _mass = _gm / Decimal(CGS_SOURCE_DECIMALS["GRAVITATIONAL_CONSTANT"])
    _length = _gm / _c**2
    _time_ms = 1000 * _length / _c
    _density = _mass / _length**3
    KM = float(_length / 10**5)
    MS = float(_time_ms)
    UNIT = float(_density / 10**14)  # 10¹⁴ g/cm³
    PRESSURE = float(_density * _c**2 / 10**33)  # 10³³ dyn/cm²


def cadence(duration_ms, intervals):
    """Code time between equal output intervals, including the final sample."""
    if not isinstance(intervals, int) or intervals <= 0:
        raise ValueError("Expected a positive number of intervals")
    with localcontext() as ctx:
        ctx.prec = 40
        duration = Decimal(str(duration_ms))
        if not duration.is_finite() or duration <= 0:
            raise ValueError("Expected a positive duration in milliseconds")
        return float(duration / (_time_ms * intervals))
