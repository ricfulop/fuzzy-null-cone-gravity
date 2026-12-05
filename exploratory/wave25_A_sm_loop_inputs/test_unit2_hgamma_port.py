"""Wave 25 Lane A, Unit 2: tests for unit2_hgamma_port.py (the U2-T3 amplitude port).

The port is checked against the frozen U2-T2 values (EXPECTED_PHYSICAL in test_unit2_ward.py) and
against the same Ward rows. Mutation tests change one diagram weight in memory; each must be caught
by the Ward row named for it. The flip-C blind spot on the physical-graviton photon row is asserted,
not hidden.

Scope. The port inherits the U2-T2 truncation: the eta_{mu nu} parts of the vertices are omitted.
That is exact for traceless, transverse graviton modes, which is the only class tested here.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_unit2_hgamma_port.py
"""
import functools
import os
import re

import mpmath as mp
import pytest

import unit2_hgamma_port as hp
from unit2_photon_control import METRIC, dot

HERE = os.path.dirname(os.path.abspath(__file__))
FROZEN_TEST = os.path.join(HERE, "test_unit2_ward.py")
FROZEN_EXACT = os.path.join(HERE, "unit2_ward_exact.py")
NEW_FILES = ["unit2_hgamma_port.py", "test_unit2_hgamma_port.py"]
DPS = 50
VAL_TOL = mp.mpf("1e-30")  # relative, against the frozen rationals
WARD_TOL = mp.mpf("1e-30")  # absolute; nonzero rows are O(1) to O(100)
MUT_MIN = mp.mpf("1e-6")  # absolute size a mutation must move its named row
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally

XI = {
    "xi_a": [0, 1, 1, 0],
    "xi_b": [0, 1, 0, 0],
    "xi_c": [2, 1, -1, -2],
    "xi_parallel_k2": [1, 0, 0, -1],
}
GRAV_KEYS = ["graviton_ward_" + name for name in XI] + ["graviton_ward_xi_a_photon_e2"]
# name, diagram weights (A, B, C, D), the Ward row that must detect it
MUT_CASES = [
    ("flip_A", (-1, 1, 1, 1), "photon_ward_pure_gauge_graviton"),
    ("flip_B", (1, -1, 1, 1), "photon_ward_pure_gauge_graviton"),
    ("flip_C", (1, 1, -1, 1), "photon_ward_pure_gauge_graviton"),
    ("double_C", (1, 1, 2, 1), "photon_ward_pure_gauge_graviton"),
    ("flip_D", (1, 1, 1, -1), "graviton_ward_xi_a"),
    ("drop_D", (1, 1, 1, 0), "graviton_ward_xi_a"),
]
POINTS = ["sym", "gen"]


def _read(path):
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def _frac(text):
    num, den = text.split("/")
    return mp.mpf(int(num)) / mp.mpf(int(den))


@functools.lru_cache(maxsize=None)
def _rows_for(point, weights):
    """Physical value and every Ward row for one point and one set of diagram weights."""
    with mp.workdps(DPS):
        kin, m = hp.u2t2_points()[point]
        eps2 = hp.eps2_physical_upper()
        xi_a = XI["xi_a"]
        out = {
            "physical": hp.squared(hp.amplitude(kin, hp.EX, eps2, m, weights=weights), kin, m),
            "photon_ward_physical_graviton": hp.squared(
                hp.amplitude(kin, kin["k1"], eps2, m, weights=weights), kin, m),
            "photon_ward_pure_gauge_graviton": hp.squared(
                hp.amplitude(kin, kin["k1"], hp.pure_gauge(kin["k2"], xi_a), m, weights=weights), kin, m),
            "graviton_ward_xi_a_photon_e2": hp.squared(
                hp.amplitude(kin, hp.EY, hp.pure_gauge(kin["k2"], xi_a), m, weights=weights), kin, m),
        }
        for name, xi in XI.items():
            out["graviton_ward_" + name] = hp.squared(
                hp.amplitude(kin, hp.EX, hp.pure_gauge(kin["k2"], xi), m, weights=weights), kin, m)
        return out


def _expected_physical(point):
    text = _read(FROZEN_TEST)
    m = re.search(r'EXPECTED_PHYSICAL = \{"sym": "([0-9]+/[0-9]+)", "gen": "([0-9]+/[0-9]+)"\}', text)
    assert m is not None, "EXPECTED_PHYSICAL not found in the frozen U2-T2 test"
    return _frac(m.group(1) if point == "sym" else m.group(2))


# ---- anchors to the frozen U2-T2 result ------------------------------------------------
def test_frozen_expected_values_are_the_u2t2_rationals():
    text = _read(FROZEN_TEST)
    assert '"sym": "153427968/5784025", "gen": "3682432/233289"' in text


@pytest.mark.parametrize("point", POINTS)
def test_port_reproduces_frozen_physical_value(point):
    with mp.workdps(DPS):
        value = _rows_for(point, (1, 1, 1, 1))["physical"]
        expected = _expected_physical(point)
        assert abs(mp.im(value)) <= VAL_TOL * abs(value)
        assert abs(mp.re(value) - expected) <= VAL_TOL * abs(expected)


@pytest.mark.parametrize("point", POINTS)
def test_physical_value_is_not_vacuous(point):
    assert abs(_rows_for(point, (1, 1, 1, 1))["physical"]) > 1


def test_gauge_vectors_match_the_frozen_u2t2_set():
    text = _read(FROZEN_EXACT)
    for name, comps in XI.items():
        literal = '"%s": _vec(%s)' % (name, ", ".join(str(c) for c in comps))
        assert literal in text, literal


# ---- kinematics, polarisations, gauge modes -----------------------------------------------
@pytest.mark.parametrize("point", POINTS)
def test_gauge_vectors_satisfy_xi_dot_k2_zero(point):
    with mp.workdps(DPS):
        kin, _ = hp.u2t2_points()[point]
        for name, xi in XI.items():
            assert dot(xi, kin["k2"]) == 0, name


@pytest.mark.parametrize("point", POINTS)
def test_pure_gauge_modes_are_traceless_and_transverse(point):
    with mp.workdps(DPS):
        kin, _ = hp.u2t2_points()[point]
        k2 = kin["k2"]
        for name, xi in XI.items():
            eps = hp.pure_gauge(k2, xi)
            trace = sum(METRIC[mu] * eps[mu][mu] for mu in range(4))
            assert trace == 0, name
            for nu in range(4):
                assert sum(METRIC[mu] * k2[mu] * eps[mu][nu] for mu in range(4)) == 0, (name, nu)


@pytest.mark.parametrize("point", POINTS)
def test_graviton_tt_basis_is_transverse_traceless_and_normalised(point):
    with mp.workdps(DPS):
        kin, _ = hp.u2t2_points()[point]
        k2 = kin["k2"]
        basis = hp.graviton_tt_basis()

        def contract(a, b):
            return sum(METRIC[i] * METRIC[j] * a[i][j] * b[i][j] for i in range(4) for j in range(4))

        for label, eps in basis.items():
            assert sum(METRIC[mu] * eps[mu][mu] for mu in range(4)) == 0, label
            for nu in range(4):
                assert sum(METRIC[mu] * k2[mu] * eps[mu][nu] for mu in range(4)) == 0, (label, nu)
            assert abs(contract(eps, eps) - 1) <= VAL_TOL, label
        assert abs(contract(basis["plus"], basis["cross"])) <= VAL_TOL


def test_photon_polarisations_are_transverse_and_spacelike_unit():
    k1 = [5, 0, 0, 5]
    for e in (hp.EX, hp.EY):
        assert dot(e, k1) == 0
        assert dot(e, e) == -1


# ---- Ward identities ------------------------------------------------------------------------
@pytest.mark.parametrize("point", POINTS)
def test_photon_ward_identity_zero_for_physical_graviton(point):
    assert abs(_rows_for(point, (1, 1, 1, 1))["photon_ward_physical_graviton"]) <= WARD_TOL


@pytest.mark.parametrize("point", POINTS)
def test_photon_ward_identity_zero_for_pure_gauge_graviton(point):
    assert abs(_rows_for(point, (1, 1, 1, 1))["photon_ward_pure_gauge_graviton"]) <= WARD_TOL


@pytest.mark.parametrize("point", POINTS)
@pytest.mark.parametrize("key", GRAV_KEYS)
def test_graviton_ward_identity_zero_for_every_gauge_mode(point, key):
    assert abs(_rows_for(point, (1, 1, 1, 1))[key]) <= WARD_TOL, key


# ---- mutation tests -------------------------------------------------------------------------
@pytest.mark.parametrize("point", POINTS)
@pytest.mark.parametrize("name, weights, detector", MUT_CASES, ids=[c[0] for c in MUT_CASES])
def test_mutation_is_caught_by_its_named_ward_row(name, weights, detector, point):
    assert weights != (1, 1, 1, 1), "the mutation must change the amplitude"
    assert abs(_rows_for(point, weights)[detector]) > MUT_MIN, (name, detector)


@pytest.mark.parametrize("point", POINTS)
@pytest.mark.parametrize("name, weights, detector", MUT_CASES, ids=[c[0] for c in MUT_CASES])
def test_mutation_moves_the_physical_number(name, weights, detector, point):
    with mp.workdps(DPS):
        base = _rows_for(point, (1, 1, 1, 1))["physical"]
        mut = _rows_for(point, weights)["physical"]
        assert abs(mut - base) > MUT_MIN * abs(base), name


@pytest.mark.parametrize("point", POINTS)
def test_flip_C_blind_spot_on_physical_graviton_is_asserted(point):
    # The contact term drops out of the photon identity for a physical graviton. Only the
    # pure-gauge photon row sees flip C; this test records that the blind spot is real.
    assert abs(_rows_for(point, (1, 1, -1, 1))["photon_ward_physical_graviton"]) <= WARD_TOL


# ---- hygiene ----------------------------------------------------------------------------------
def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        assert BANNED not in _read(os.path.join(HERE, name)).lower(), name
