"""Single source of truth for the Wave 25 Lane A SM light-spectrum inputs.

Every number that the builder, the controls and the tests use lives here.
Exact quantities are fractions.Fraction; declared masses are decimal strings.
Units: alpha = e^2 / (4 pi); masses in GeV.
"""
from fractions import Fraction as F

# ---- normalization (Wave 24 track 24E convention) ---------------------------
M_PL_GEV = "1.22089e19"            # non-reduced Planck mass, M_Pl = G^(-1/2)
G_REF_GEV_MINUS2 = "6.70883e-39"   # value quoted in design_gate T6
MU_IR_GEV = "1"                    # S1 threshold split: integrated if m >= mu_IR (decimal string)
BORDERLINE_FRACTION = "0.3"        # flag species within 30 percent of mu_IR (decimal string)

# ---- Drummond-Hathrell, spinor loop: BDS08 eq. (1.6) ------------------------
# L = 1/(180 (4 pi)^2 m^2) [ 5 R F^2 - 26 R_mn F F + 2 R_mnab F F + 24 (div F)^2 ]
# with e absorbed into F. In units alpha/(pi m^2) the prefactor is 1/720:
#   e^2 / (180 * 16 pi^2) = alpha / (720 pi).
DH_SPINOR_NUMERATORS = {"RF2": 5, "RicciFF": -26, "RiemFF": 2, "divF2": 24}
DH_SPINOR_DIVISOR_IN_ALPHA_OVER_PI = 720

# ---- DH, complex scalar: BDS08 eq. (5.5), comparator only -------------------
# L = 1/(16 pi^2) e^2/m^2 [ (1/12)(xi_bar + 1/12) R F^2 - (1/90) R_mn F F
#                          - (1/180) R_mnab F F + (1/60) (div F)^2 ]
# with xi_bar = xi - 1/4 (BDS08 eq. 2.20), so (xi_bar + 1/12) = xi - 1/6.
# e^2 / (16 pi^2) = alpha / (4 pi): factor 1/4 in units alpha/(pi m^2).
SCALAR_XI = F(0)                   # minimal coupling
SCALAR_PREFACTOR_IN_ALPHA_OVER_PI = F(1, 4)


def scalar_dh_units_alpha_over_pi():
    rf2 = F(1, 12) * (SCALAR_XI - F(1, 6))
    return {
        "RF2": rf2 * SCALAR_PREFACTOR_IN_ALPHA_OVER_PI,
        "RicciFF": F(-1, 90) * SCALAR_PREFACTOR_IN_ALPHA_OVER_PI,
        "RiemFF": F(-1, 180) * SCALAR_PREFACTOR_IN_ALPHA_OVER_PI,
        "divF2": F(1, 60) * SCALAR_PREFACTOR_IN_ALPHA_OVER_PI,
    }


def spinor_dh_units_alpha_over_pi_per_nc_q2():
    return {
        k: F(v, DH_SPINOR_DIVISOR_IN_ALPHA_OVER_PI)
        for k, v in DH_SPINOR_NUMERATORS.items()
    }


# ---- Euler-Heisenberg, spinor loop (per N_c Q^4), units alpha^2 / m^4 -------
# L_4 = e^4/(360 pi^2 m^4) [ (E^2 - B^2)^2 + 7 (E.B)^2 ]
#     = alpha^2 (2/45)/m^4 [ ... ]
# In F-invariants: (E^2-B^2)^2 = (F^2)^2/4 and (E.B)^2 = (F Ftilde)^2/16, so
#   c1 = alpha^2/(90 m^4) and c2 = 7 alpha^2/(360 m^4) per N_c Q^4.
EH_C1_PER_NCQ4 = F(1, 90)
EH_C2_PER_NCQ4 = F(7, 360)

# ---- species table ----------------------------------------------------------
# Dirac species: kind, N_c, Q, declared mass (GeV, decimal string), mass scheme.
# Masses are DECLARED inputs (PDG 2024-style values as quoted in the design gate,
# not cross-checked here). No exact-rational claim depends on them.
DIRAC_SPECIES = [
    {"name": "e", "kind": "lepton", "nc": 1, "q": F(-1), "mass_gev": "0.51099895e-3", "scheme": "pole (declared)"},
    {"name": "mu", "kind": "lepton", "nc": 1, "q": F(-1), "mass_gev": "0.1056583755", "scheme": "pole (declared)"},
    {"name": "tau", "kind": "lepton", "nc": 1, "q": F(-1), "mass_gev": "1.77686", "scheme": "pole (declared)"},
    {"name": "u", "kind": "quark", "nc": 3, "q": F(2, 3), "mass_gev": "2.16e-3", "scheme": "MS-bar at 2 GeV (declared)"},
    {"name": "d", "kind": "quark", "nc": 3, "q": F(-1, 3), "mass_gev": "4.67e-3", "scheme": "MS-bar at 2 GeV (declared)"},
    {"name": "s", "kind": "quark", "nc": 3, "q": F(-1, 3), "mass_gev": "0.0934", "scheme": "MS-bar at 2 GeV (declared)"},
    {"name": "c", "kind": "quark", "nc": 3, "q": F(2, 3), "mass_gev": "1.27", "scheme": "MS-bar at m_c (declared; pole conversion OPEN)"},
    {"name": "b", "kind": "quark", "nc": 3, "q": F(-1, 3), "mass_gev": "4.18", "scheme": "MS-bar at m_b (declared; pole conversion OPEN)"},
    {"name": "t", "kind": "quark", "nc": 3, "q": F(2, 3), "mass_gev": "172.57", "scheme": "pole (declared)"},
]

# Sectors that carry no coefficient in this unit.
OPEN_SECTORS = [
    {"name": "W+-", "spin": 1, "charge": "+-1", "mass_gev": "80.3692", "status": "OPEN",
     "reason": "no sourced spin-1 DH or EH coefficient in BDS08 (spin 0 and spin 1/2 only)"},
]
ZERO_SECTORS = [
    {"name": "nu_e, nu_mu, nu_tau", "charge": "0", "status": "ZERO", "reason": "neutral, no tree-level photon coupling"},
    {"name": "Z", "charge": "0", "mass_gev": "91.1876", "status": "ZERO", "reason": "neutral; photon coupling only via loops outside this scope"},
    {"name": "H", "charge": "0", "mass_gev": "125.20", "status": "ZERO", "reason": "neutral; no tree-level photon coupling"},
    {"name": "gluons (8)", "charge": "0", "status": "ZERO", "reason": "no photon coupling at one loop"},
    {"name": "gamma", "charge": "0", "status": "ZERO_IN_SCOPE_OPEN_SELF_LOOPS", "reason": "photon and graviton self-loops are not declared in this unit"},
]
# Charged physical scalars: none in the SM (charged Goldstones are eaten).
CHARGED_PHYSICAL_SCALARS = []


def is_integrated(species):
    from decimal import Decimal
    return Decimal(species["mass_gev"]) >= Decimal(MU_IR_GEV)


def is_borderline(species):
    from decimal import Decimal
    m = Decimal(species["mass_gev"])
    mu = Decimal(MU_IR_GEV)
    return abs(m - mu) / mu < Decimal(BORDERLINE_FRACTION)


def nc_q2(species):
    return species["nc"] * species["q"] ** 2


def nc_q4(species):
    return species["nc"] * species["q"] ** 4


def sums():
    dirac = DIRAC_SPECIES
    heavy = [s for s in dirac if is_integrated(s)]
    light = [s for s in dirac if not is_integrated(s)]
    return {
        "n_dirac_species": len(dirac),
        "sum_nc": sum(s["nc"] for s in dirac),
        "sum_nc_q2": sum(nc_q2(s) for s in dirac),
        "sum_nc_q4": sum(nc_q4(s) for s in dirac),
        "heavy_names": [s["name"] for s in heavy],
        "light_names": [s["name"] for s in light],
        "heavy_sum_nc_q2": sum(nc_q2(s) for s in heavy),
        "heavy_sum_nc_q4": sum(nc_q4(s) for s in heavy),
        "light_sum_nc_q2": sum(nc_q2(s) for s in light),
        "light_sum_nc_q4": sum(nc_q4(s) for s in light),
    }


BW_PREFACTOR = 2  # sigma = (BW_PREFACTOR * pi * alpha^2 / s) [...]; the Breit-Wheeler value is 2


def bw_sigma_hat(r):
    """Breit-Wheeler gamma gamma -> f fbar in units alpha^2/m^2, r = s/m^2 >= 4.

    sigma = (2 pi alpha^2 / s) [ (3 - b^4) ln((1+b)/(1-b)) - 2 b (2 - b^2) ],
    b = sqrt(1 - 4/r). Returned value is sigma * m^2 / alpha^2.
    """
    import mpmath as mp
    with mp.workdps(50):
        r = mp.mpf(r)
        b = mp.sqrt(1 - 4 / r)
        L = mp.log((1 + b) / (1 - b))
        return (BW_PREFACTOR * mp.pi / r) * ((3 - b**4) * L - 2 * b * (2 - b**2))


def m_gap_from_lambda(lam, m_pl=None):
    """Certified gap mass from lambda = G M_gap^2 with G = 1/M_Pl^2.

    The Planck mass is read at call time, so a changed module constant is seen.
    """
    import mpmath as mp
    m_pl = M_PL_GEV if m_pl is None else m_pl
    with mp.workdps(40):
        return mp.mpf(m_pl) * mp.sqrt(mp.mpf(lam))


def g_from_m_pl(m_pl=None):
    import mpmath as mp
    m_pl = M_PL_GEV if m_pl is None else m_pl
    with mp.workdps(40):
        return 1 / mp.mpf(m_pl) ** 2
