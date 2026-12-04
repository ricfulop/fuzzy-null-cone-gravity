"""Rational bounds on the y=(-1,2/5) projection of the frozen running."""


from fractions import Fraction as Q


def log_interval(value):
    """Positive Taylor coefficients plus a geometric tail on x in [1,2]."""
    if value < 1:
        lo,hi = log_interval(1/value)
        return -hi,-lo
    n = 0
    while value >= 2:
        value /= 2
        n += 1

    def series(x):
        z = (x-1)/(x+1)
        lower = 2*sum(z**(2*k+1)/(2*k+1) for k in range(12))
        return lower, lower + 2*z**25/(25*(1-z*z))
    lo2,hi2 = series(Q(2))
    lo,hi = series(value)
    return n*lo2+lo,n*hi2+hi


def validate_supply_guards(gx, rg):
    assert Q(str(gx["g_s_primary"])) == 1 and Q(str(rg["g_str"][0])) == Q(1,2)
    kappa = Q(str(gx["Kaplunovsky_kappa"]))
    pi_upper = Q(22,7)
    shifted_square_upper = 64*kappa*kappa*pi_upper**3/3
    assert log_interval(shifted_square_upper)[1]/2 < Q(241,100)
    assert log_interval(16*pi_upper)[1]/6 < Q(2,3)
    assert log_interval(64*pi_upper)[1]/6 < Q(9,10)


def projected_envelope_bound(rg):
    mz = Q(str(rg["MZ_GeV"]))
    ms_lo, ms_hi = map(Q,rg["MS_GeV"])
    gs_lo, gs_hi = (Q(str(v)) for v in rg["g_str"])
    mstr_lo,mstr_hi = rg["string_prefactor"]*gs_lo,rg["string_prefactor"]*gs_hi
    assert log_interval(ms_hi/mz)[1] < 24
    assert log_interval(mstr_hi/ms_lo)[1] < 19
    sm_min = log_interval(ms_lo/mz)[0]
    mssm_min_at_same_ms = log_interval(mstr_lo/ms_lo)[0]
    electromagnetic, sw = Q("127.93"),Q("0.23122")
    alpha_s_hi = sum(Q(str(v)) for v in rg["alpha_s_centre_sigma"])
    initial = -Q(3,5)*electromagnetic*(1-sw) + Q(3,5)*electromagnetic*sw + Q(2,5)/alpha_s_hi
    # pi < 22/7, and the initial projection is negative.
    assert initial < 0
    initial_lower = Q(44,7)*initial
    # Projected gauge b = (8.8,7.2); the projection cancels the top term at two loops.
    # The SM (MSSM) gauge correction is bounded using g2^2<=1/2 (1) and g3^2<=2.
    sm_correction = -Q(13,5)*Q(1,2)*24/144
    mssm_correction = -(Q(66,5)+Q(12,5)*2)*19/144
    scheme = -Q(2,5)
    raw = initial_lower + Q(44,5)*sm_min + Q(36,5)*mssm_min_at_same_ms
    raw += sm_correction + mssm_correction + scheme
    assert raw > Q(89,2)
    return Q(89,2)
