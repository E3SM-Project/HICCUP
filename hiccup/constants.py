"""
Physical constants and the saturation formula, as EAMxx defines them.

Values follow components/eamxx/src/share/physics/physics_constants.hpp, so an IC
built with them is hydrostatically consistent with the model's own equation of
state, and the supersaturation limit matches P3's. EAMxx takes most of them
from E3SM's shared constants (share/util_cxx/pcd_const.h); they are written
here the same way, so the arithmetic gives the same doubles.
"""
import math

from numba import njit

# --------------------------------------------------------------------------------------------------
# EAMxx constants
R_GAS = 6.02214076e+23 * 1.380649e-23    # molar gas constant, Avogadro x Boltzmann [J/mol/K]
MWDRY_KG = 0.028966      # dry air molar mass [kg/mol]
MWH2O_KG = 0.018016      # water molar mass [kg/mol]
RD = R_GAS / MWDRY_KG    # dry air gas constant [J/kg/K]
RV = R_GAS / MWH2O_KG    # water vapour gas constant [J/kg/K]
G = 9.80665              # standard gravity [m/s2]
MWDRY = 1000 * MWDRY_KG  # dry air molar mass [g/mol]
MWH2O = 1000 * MWH2O_KG  # water molar mass [g/mol]
MWO3 = 47.9982           # ozone molar mass [g/mol]
EP2 = MWH2O / MWDRY
ZVIR = RV / RD - 1.0     # Tv = T*(1 + ZVIR*q), q = specific humidity

# --------------------------------------------------------------------------------------------------
# Below-ground extrapolation (Trenberth et al. 1993, as used by ECMWF and CAM)
GAMMA_STD = 0.0065       # standard lapse rate [K/m]
T_WARM_CAP = 290.5       # [K] limit on extrapolated virtual temperature

# --------------------------------------------------------------------------------------------------
# State limits
QV_MIN = 1.0e-12         # floor for water vapour [kg/kg]
P0_DEFAULT = 1.0e5       # reference pressure when a vertical grid file has none [Pa]


# --------------------------------------------------------------------------------------------------
# Saturation over liquid
# Murphy & Koop (2005) eq. 10 coefficients, in the order of EAMxx's lq[] in
# physics_saturation_impl.hpp
MK_LIQ = (54.842763, 6763.22, 4.210, 0.000367, 0.0415, 218.8, 53.878, 1331.22, 9.44523, 0.014025)

@njit(cache=True)
def svp_liq(T):
    """Saturation vapour pressure over liquid [Pa], Murphy & Koop (2005)
    eq. 10, as in EAMxx MurphyKoop_svp (EAMxx's default)."""
    c = MK_LIQ
    lt = math.log(T)
    return math.exp(c[0] - c[1] / T - c[2] * lt + c[3] * T
                    + math.tanh(c[4] * (T - c[5]))
                    * (c[6] - c[7] / T - c[8] * lt + c[9] * T))


@njit(cache=True)
def qsat_liq(T, p):
    """Saturation specific humidity over liquid [kg/kg]. Returns 1 where
    saturation cannot be reached (e comparable to p, upper atmosphere)."""
    e = svp_liq(T)
    den = p - (1.0 - EP2) * e
    if den <= EP2 * e:
        return 1.0
    return EP2 * e / den
