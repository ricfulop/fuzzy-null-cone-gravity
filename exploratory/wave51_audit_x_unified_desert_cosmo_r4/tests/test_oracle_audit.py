"""Fast checks of the Probe B pure-gauge and dense two-loop oracle part (dense_oracle.py, oracle_audit.py).

The independent oracle is checked against textbook SM two-loop RGEs and exact group theory; the audited
engine is imported (tensor_rge only, the object under test) at one regenerated seed point.  The import
helper must leave sys.path and the lane's shared module names (verdict, assemble, lean_check) as found.
"""
from fractions import Fraction as F
import importlib.util
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

LANE = Path(__file__).resolve().parents[1]
PART = LANE / "results" / "parts" / "b_oracle.json"
OWN_FILES = ("dense_oracle.py", "oracle_audit.py", "tests/test_oracle_audit.py", "results/parts/b_oracle.json")
KEYS = {
    "B_gauge_b1_max_abs_err": float,
    "B_gauge_b2_max_abs_err": float,
    "B_oracle_1loop_max_rel_err": float,
    "B_oracle_2loop_max_rel_err": float,
    "I_oracle_phases_covered": int,
    "I_oracle_points_per_phase_min": int,
}


def _load(name: str, rel: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, LANE / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


OA = _load("lane_oracle_audit_under_test", "oracle_audit.py")
DO = OA.do


def _model(label: str):
    return DO.DenseModel(DO.PHASES[label])


# ---------------------------------------------------------------------------
# independent oracle
# ---------------------------------------------------------------------------
def test_sm_oracle_matches_textbook_two_loop():
    m = _model("SM")
    rng = np.random.default_rng(20261210)
    for _ in range(2):
        st = {"g1": rng.uniform(0.4, 0.7), "g2": rng.uniform(0.5, 0.7), "g3": rng.uniform(0.6, 1.2),
              "yt": rng.uniform(0.5, 1.0), "d11": rng.uniform(-0.3, 0.3), "ytau": rng.uniform(-0.3, 0.3),
              "lH": rng.uniform(0.05, 0.3)}
        o = DO.oracle_state_betas(m, st)
        ref = DO.sm_reference(st["g1"], st["g2"], st["g3"], st["yt"], st["d11"], st["ytau"], st["lH"])
        for loop in (1, 2):
            for n, v in ref[f"beta{loop}"].items():
                assert abs(o[f"beta{loop}"][n] - v) <= 1e-12 * abs(v), (loop, n)


def test_exact_gauge_coefficients():
    b, bij = DO.exact_gauge_coefficients(DO.PHASES["SM"])
    assert b == [F(41, 10), F(-19, 6), F(-7)]
    assert bij == [[F(199, 50), F(27, 10), F(44, 5)], [F(9, 10), F(35, 6), F(12)], [F(11, 10), F(9, 2), F(-26)]]
    assert DO.exact_gauge_coefficients(DO.PHASES["SM_S_2D"])[0] == [F(139, 30), F(-19, 6), F(-17, 3)]
    assert DO.exact_gauge_coefficients(DO.PHASES["FULL_UV"])[0] == [F(51, 10), F(7, 6), F(-3)]


def test_dense_pure_gauge_matches_exact_full_uv():
    key = DO.PHASES["FULL_UV"]
    m = DO.DenseModel(key)
    b, bij = DO.exact_gauge_coefficients(key)
    g = np.array([0.55, 0.62, 0.9])
    o = DO.oracle_state_betas(m, dict(zip(DO.STATE_GAUGE, g)))
    for k in range(3):
        e1 = float(b[k]) * g[k] ** 3
        e2 = g[k] ** 3 * sum(float(bij[k][l]) * g[l] ** 2 for l in range(3))
        assert abs(o["beta1"][DO.STATE_GAUGE[k]] - e1) <= 1e-12 * max(1.0, abs(e1))
        assert abs(o["beta2"][DO.STATE_GAUGE[k]] - e2) <= 1e-12 * max(1.0, abs(e2))


def test_generators_and_basis_gauge_invariance_full_uv():
    """Generator properties, then invariance of every Yukawa and potential operator, checked as polynomial
    identities at random field values (LWX eq. 17 for Y; sum over the four legs for lambda)."""
    m = _model("FULL_UV")
    ns, ne = m.ns, m.ne
    rng = np.random.default_rng(7)
    for k in range(3):
        th, tf = m.th[k], m.tf[k]
        assert np.abs(th.real).max() == 0.0
        assert np.abs(th + th.transpose(0, 2, 1)).max() == 0.0
        assert np.abs(tf - tf.conj().transpose(0, 2, 1)).max() <= 1e-15
        for _ in range(2):
            u = rng.normal(size=m.nf) + 1j * rng.normal(size=m.nf)
            v = rng.normal(size=m.nf) + 1j * rng.normal(size=m.nf)
            uyv = np.einsum("i,oaij,j->oa", u, m.yuk_basis, v)
            for A in range(th.shape[0]):
                tu, tv = tf[A] @ u, tf[A] @ v
                res = (np.einsum("i,oaij,j->oa", tu, m.yuk_basis, v) + np.einsum("i,oaij,j->oa", u, m.yuk_basis, tv)
                       - uyv[:, :ns] @ th[A].T)
                assert np.abs(res).max() <= 1e-13 * max(1.0, np.abs(uyv).max()), k
            phi = rng.normal(size=ne)
            cubic = np.einsum("oabcd,b,c,d->oa", m.sc_basis, phi, phi, phi)
            for A in range(th.shape[0]):
                dphi = np.zeros(ne, complex)
                dphi[:ns] = th[A] @ phi[:ns]                     # the dummy component carries no charge
                assert np.abs(cubic @ dphi).max() <= 1e-13 * max(1.0, np.abs(cubic).max()), k


def test_fermion_compaction_is_exact():
    m = _model("SM_S")
    st = {"g1": 0.5, "g2": 0.6, "g3": 1.0, "yt": 0.9, "d11": 0.1, "ytau": 0.05,
          "lH": 0.12, "lS": 0.2, "lHS": 0.05}
    st = {k: v for k, v in st.items() if k in DO.STATE_GAUGE or k in m.yuk_names or k in m.sc_names}
    assert len(st) >= 8
    a = DO.oracle_state_betas(m, st, compact=True)
    b = DO.oracle_state_betas(m, st, compact=False)
    for loop in (1, 2):
        for n, v in a[f"beta{loop}"].items():
            assert abs(v - b[f"beta{loop}"][n]) <= 1e-14 * max(1.0, abs(v)), (loop, n)


# ---------------------------------------------------------------------------
# audited engine at one regenerated seed point (both include_relevant variants) and a mutation control
# ---------------------------------------------------------------------------
def test_engine_matches_oracle_at_seed_77_and_mutation_is_seen():
    path_before = list(sys.path)
    shared_before = {n: sys.modules.get(n) for n in OA.SHARED_MODULE_NAMES}
    tr = OA.load_tr()
    assert sys.path == path_before
    assert {n: sys.modules.get(n) for n in OA.SHARED_MODULE_NAMES} == shared_before
    key = DO.PHASES["FULL_UV"]
    x = OA.r4_seed_point(tr, key, 77)
    m = DO.DenseModel(key)
    rec = OA.compare_point(tr, m, key, x)
    for name in ("err1_include_relevant_True", "err1_include_relevant_False",
                 "err2_include_relevant_True", "err2_include_relevant_False"):
        assert rec[name] <= 1e-12, (name, rec[name])
    assert rec["relevant_err1"] <= 1e-12 and rec["relevant_err2"] <= 1e-12
    assert max(rec["closure"].values()) <= 1e-12
    mut = OA.compare_point(tr, m, key, x, drop=frozenset({"Q2_Alam"}))
    assert mut["err2"] > 1e-6
    assert mut["err1"] <= 1e-12


def test_rel_err_definition():
    assert OA.rel_err(np.array([1.0, 2.0]), np.array([1.0, 2.0])) == 0.0
    assert OA.rel_err(np.array([1e-6]), np.array([0.0])) == 1e-3          # floor max(1e-3, .)
    assert OA.rel_err(np.array([2.5, 0.0]), np.array([2.0, 0.0])) == 0.25


# ---------------------------------------------------------------------------
# parts file and hygiene
# ---------------------------------------------------------------------------
def _finite(obj) -> bool:
    if isinstance(obj, float):
        return math.isfinite(obj)
    if isinstance(obj, dict):
        return all(_finite(v) for v in obj.values())
    if isinstance(obj, list):
        return all(_finite(v) for v in obj)
    return True


def test_parts_file_schema_and_values():
    raw = PART.read_text()
    d = json.loads(raw)
    assert raw == json.dumps(d, indent=2, sort_keys=True, allow_nan=False) + "\n"
    assert d["schema"] == 1
    assert d["baseline"] == "13da79c2f7c572b31acecbc4225a4e1188e9d71d"
    assert d["producer"] == "oracle_audit.py"
    meas = d["measurements"]
    assert set(meas) == set(KEYS)
    for k, typ in KEYS.items():
        assert type(meas[k]) is typ, k
    assert _finite(d)
    assert meas["I_oracle_phases_covered"] == 8
    assert meas["I_oracle_points_per_phase_min"] == min(d["diagnostics"]["points_per_phase"].values())
    assert set(d["diagnostics"]["points_per_phase"]) == set(DO.PHASES)
    assert d["diagnostics"]["sm_textbook_validation"]["passes_1e-12"] is True


def test_own_files_hygiene():
    tokens = (
        "".join(map(chr, (111, 114, 120))),
        "w26" + "-1",
        "ab0" + "ae252",
        "/" + "users" + "/",
        "/" + "home" + "/",
        "/" + "private" + "/",
        "/var" + "/folders",
        "/" + "tmp" + "/",
        "ric" + "fulop",
    )
    ipv4 = re.compile(r"(?<![\d.])(?:25[0-5]|2[0-4]\d|1?\d?\d)(?:\.(?:25[0-5]|2[0-4]\d|1?\d?\d)){3}(?![\d.])")
    lane_rel = LANE.relative_to(LANE.parents[1]).as_posix()
    for rel in OWN_FILES:
        text = (LANE / rel).read_text()
        for blob in (text.lower(), f"{lane_rel}/{rel}".lower()):
            assert not [t for t in tokens if t in blob], rel
            assert ipv4.search(blob) is None, rel
