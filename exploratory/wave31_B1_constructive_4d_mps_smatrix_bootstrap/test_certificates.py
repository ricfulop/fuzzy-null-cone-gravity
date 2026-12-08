import json

from mpmath import mp

from exact import PHI, P, Q, Smearing, arb, bernstein, interval_sign, jacobi, unit_integral
from projections import born_projection, wigner_entry
from reproduce import ARTIFACT, calibration, provenance
from scalar_cone import series_remainder, spin_support, weight_moment


def test_exact_preservation_and_compton_multiplier():
    for eps in (Q(1, 100), Q(1, 1024)):
        rule = Smearing(eps)
        assert [rule.moment(k) for k in (0, 2, 4)] == [
            unit_integral(PHI * P**k) for k in (0, 2, 4)
        ]
        assert 3*(rule.moment(0)-rule.moment(2)) == Q(1759, 660)
    assert jacobi(2, 0)(Q(1, 2)) == Q(-1, 2)


def test_pole_coefficient_by_direct_piecewise_quadrature():
    eps = Q(1, 100)
    rule = Smearing(eps)
    constant, log2, logir = rule.pole()
    # Antiderivative check for the three integration ranges, independently
    # evaluate the moment decomposition through a high-precision enclosure.
    lhs = arb(constant) + arb(log2)*arb(2).log() + arb(logir)*arb(100).log()
    with mp.workdps(105):
        e = mp.mpf(1)/100
        eta = [mp.mpf(int(x.p))/int(x.q) for x in rule.eta]

        def plain(p):
            return (1-p)**6 * (23*p + 30*p*p + 395*p**3) / p**2

        def repair(s):
            return sum(a*s**k for k, a in enumerate(eta))*(1-s)**2/(e*(1+s)**2)

        expected = mp.quad(plain, [e, 1]) + mp.quad(repair, [0, 1])
        assert (lhs - arb(str(expected))).abs_upper() < arb("1e-95")


def test_uniform_certificate_distinguishes_interior_negativity():
    pos = (P-Q(1, 2))**2 + Q(1, 100)
    neg = (P-Q(1, 2))**2 - Q(1, 100)
    assert interval_sign(bernstein(pos))[0] > 0
    assert interval_sign(bernstein(neg))[2] > 0


def test_restricted_scalar_support_nested_by_energy_grid():
    assert weight_moment(0, Q(0)) == Q(1, 6)
    assert 0 < series_remainder(16) < series_remainder(8) < series_remainder(4)
    for spin in (0, 2, 16):
        lo, hi, _ = spin_support(spin, 8, 8)
        a, b, _ = spin_support(spin, 8, 16)
        assert 0 <= lo <= a <= b <= hi


def test_rotation_diagonal_and_flip():
    y = Q(1, 4)
    for j, m in ((0, 0), (2, 2), (4, 0), (5, 4)):
        expected = (1-y)**m * jacobi(j-m, 2*m)(y)
        assert wigner_entry(j, m, m, y).contains(arb(expected))
    assert wigner_entry(3, 4, 2, y) == 0
    assert wigner_entry(4, 4, 0, Q(0)) == 0
    assert born_projection(0, 0, Q(1, 100)).overlaps(arb(100).log())


def test_pinned_inputs_and_quarantine():
    data = calibration()
    assert data["A5_log_coefficient"] == "2801/100"
    assert data["A1c_RN_WGC_log_coefficient"] == "19191/250"
    assert data["corridors"]["1e-6"]["A2d_hh_raw_Mb"] == 6444
    assert data["corridors"]["1e-6"]["A3g_hpsi_raw_Mb"] == 16811
    assert provenance()["frozen_diff_bytes"] == 0


def test_committed_scorecard_scope_and_mutations():
    score = json.loads((ARTIFACT / "scorecard.json").read_text())
    mps = score["moments_and_positivity"]["continuum_diagonal_certificates"]
    assert [row["J"] for row in mps] == list(range(201))
    assert all(c["certified"] for row in mps for c in row["channels"].values())
    assert score["scalar_relaxation"]["physical_2to2_SDPs"] == 0
    lean = json.loads((ARTIFACT / "lean_verification.json").read_text())
    assert len(lean["mutations_rejected"]) == 8


def test_bose_normalized_spin_zero_support():
    # Independent x integration gives 1/[2(1-p^2/8)^2].
    # The two cuts times the 32*pi identical-state amplitude normalization give 64.
    lo, hi, _ = spin_support(0, 16, 32)
    with mp.workdps(105):
        analytic = 32 * mp.quad(lambda p: p*(1-p**2)**2/(1-p**2/8)**2, [mp.mpf(1)/100, 1])
        assert arb(lo) < arb(str(analytic)) < arb(hi)
