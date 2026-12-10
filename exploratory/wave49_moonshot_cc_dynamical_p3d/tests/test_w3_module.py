"""Fast unit tests for w3_p3d_ramp.py (W49 mechanism W3); no production result is read or written."""
from __future__ import annotations

import copy
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


W = _load("w49_w3_module_under_test", LANE / "w3_p3d_ramp.py")
V = _load("w49_verdict_for_w3_module_tests", LANE / "verdict.py")
C = W.C
GATE = V.load_gate()


def test_interface_constants_and_header():
    assert W.MECHANISM == "w3" and W.RESULTS_NAME == "w3_p3d_ramp_dynamical.json"
    assert W.parts("full") == ["exchange:gf", "exchange:gg", "single", "alpha", "dynamical"]
    assert W.parts("smoke") == W.parts("full")
    h = W.header()
    assert h["mechanism"] == "w3" and h["schema_version"] == 1
    assert h["inputs"] == {k: GATE["pinned_inputs"][k]["sha256"] for k in W.INPUT_KEYS}
    with pytest.raises(ValueError):
        W.parts("fast")


def test_ramp_functions_match_reducer():
    for t in np.linspace(-0.5, 1.5, 81):
        assert W.psi(float(t)) == V.psi(float(t))
    for n in (2, 3, 4, 5, 19):
        for d in (0, 1, 2, 3, 4):
            assert W.n_eff(n, d) == V.n_eff(n, d)
            for s in range(1, n + 1):
                assert W.chi(s - 0.5, n, d) == V.chi(s - 0.5, n, d)
    assert [W.n_eff(4, d) for d in (1, 2, 3)] == [3.5, 3.0, 2.5]
    assert [W.n_eff(5, d) for d in (1, 2, 3)] == [4.5, 4.0, 3.5]


@pytest.mark.parametrize("name", ["g", "f", "fbar"])
@pytest.mark.parametrize("nsh", [2, 3, 4, 5, 7])
def test_hard_edge_is_bit_identical_to_w45(name, nsh):
    k02, rho = C.PARTICLES[name]
    ref, mine = C.gn_classical(k02, rho, nsh), W.gn_classical_ramped(k02, rho, nsh, 0)
    assert set(ref) == set(mine)
    for key, val in ref.items():
        if isinstance(val, np.ndarray):
            assert val.dtype == mine[key].dtype and val.tobytes() == mine[key].tobytes(), key
        elif isinstance(val, list) and val and isinstance(val[0], np.ndarray):
            assert all(a.tobytes() == b.tobytes() for a, b in zip(val, mine[key])), key
        else:
            assert val == mine[key], key


@pytest.mark.parametrize("name", ["g", "f"])
@pytest.mark.parametrize("nsh,delta", [(4, 1), (4, 3), (5, 2)])
def test_ramp_scales_each_shell_coupling(name, nsh, delta):
    k02, rho = C.PARTICLES[name]
    hard, ramp = C.gn_classical(k02, rho, nsh), W.gn_classical_ramped(k02, rho, nsh, delta)
    sh = hard["shell2"]
    j2min = abs(k02)
    for s in range(1, nsh + 1):
        rows = np.where(sh == j2min + 2 * (s - 1))[0]
        cols = np.where(sh == j2min + 2 * s)[0]
        w = W.chi(s - 0.5, nsh, delta)
        for key in ("Kp",):
            np.testing.assert_allclose(ramp[key][np.ix_(rows, cols)], w * hard[key][np.ix_(rows, cols)], rtol=0, atol=1e-15)
        kz_h, kz_r = hard["K"][2], ramp["K"][2]
        np.testing.assert_allclose(kz_r[np.ix_(rows, cols)], w * kz_h[np.ix_(rows, cols)], rtol=0, atol=1e-15)
    same = sh[:, None] == sh[None, :]
    np.testing.assert_array_equal(ramp["K"][2][same], hard["K"][2][same])
    assert ramp["formula_residual"] < 1e-14


def test_flip_index_equals_flip_matrix():
    rng = np.random.default_rng(7)
    for d1, d2 in ((5, 3), (12, 21), (21, 21)):
        perm, sig = C.flip(d1, d2), W.flip_index(d1, d2)
        x = rng.standard_normal((d1 * d2, d1 * d2)) + 1j * rng.standard_normal((d1 * d2, d1 * d2))
        assert np.array_equal(perm.T @ x @ perm, x[np.ix_(sig, sig)])


@pytest.mark.parametrize("delta", [0, 2])
def test_r_dense_matches_w45(delta):
    p = C.p_of(4096)
    _, h1 = W.ramped_particle("g", 2, p, delta)
    _, h2 = W.ramped_particle("f", 2, p, delta)
    for sector, (x, y) in (("A", (h1, h2)), ("B", (h2, h1))):
        r = C.r_factor(x, y, sector)
        assert np.max(np.abs(W.r_dense(r) - C.r_dense(r))) < 1e-14


def _w45_style(area, nsh, delta, product):
    """Direct W45 s2_hopf.r_unitarity_diagnostic arithmetic: dense flip matrix, inv, SVD norm."""
    p = C.p_of(area)
    n1, n2 = W.PRODUCTS[product]
    cl1, h1 = W.ramped_particle(n1, nsh, p, delta)
    cl2, h2 = W.ramped_particle(n2, nsh, p, delta)
    perm = C.flip(h1["dim"], h2["dim"])
    ra = C.r_dense(C.r_factor(h1, h2, "A"))
    rb21 = perm.T @ C.r_dense(C.r_factor(h2, h1, "B")) @ perm
    r = ra @ np.linalg.inv(rb21)
    unit = r.conj().T @ r - np.eye(r.shape[0])
    i1 = np.where(C.ir_mask(cl1, C.IR_TWO))[0]
    i2 = np.where(C.ir_mask(cl2, C.IR_TWO))[0]
    ir = np.array([a * h2["dim"] + b for a in i1 for b in i2])
    return C.opnorm(unit), C.opnorm(unit[:, ir])


@pytest.mark.parametrize("args", [(128, 2, 0, "gf"), (4096, 3, 0, "gg"), (512, 3, 1, "gf")])
def test_exchange_row_matches_w45_arithmetic(args):
    row = W.exchange_row(*args)
    eps, eps_ir = _w45_style(*args)
    assert abs(row["eps_full"] - eps) <= 1e-9 * eps
    assert abs(row["eps_ir"] - eps_ir) <= 1e-12 + 1e-6 * eps_ir
    assert row["p"] == args[0] // 4 + 2 and row["n_eff"] == V.n_eff(args[1], args[2])


def test_hermitian_norm_equals_svd_norm():
    unit, _ = W.exchange_unit(512, 3, 2, "gg")
    a, b = W.hermitian_opnorm(unit), C.opnorm(unit)
    assert abs(a - b) <= 1e-12 * b


def test_exchange_replays_w48_horizon_row():
    horizon = json.loads((W.REPO / GATE["pinned_inputs"]["w48_horizon"]["path"]).read_text(encoding="utf-8"))
    ref = {c["area"]: c["exchange"]["r_dagger_r_minus_1"] for c in horizon["compression"]}
    row = W.exchange_row(4096, 4, 0, "gf")
    assert row["dim"] == 1350 and abs(row["eps_full"] - ref[4096]) <= 1e-6 * ref[4096]


def test_alpha_rows_match_reducer_and_control():
    rows = W.run_part("alpha", "full", progress=None)["alpha"]
    cells = V.cell_areas(GATE)
    ac = GATE["w3"]["alpha_cg"]
    assert len(rows) == len(ac["cells"]) * len(ac["delta_cells"]) * len(ac["areas_log2"])
    for r in rows:
        assert r["cell_area"] == cells[r["cell"]]
        assert r["alpha"] == V.alpha_cg(r["area"], cells[r["cell"]], r["delta_cell"])
        assert (r["n_cont"], r["S"]) == V.entropy_cg(r["area"], cells[r["cell"]], r["delta_cell"])
    ctl = GATE["w3"]["controls_integrity"]["w48_alpha_species_hard_2p21"]
    [a21] = [r["alpha"] for r in rows if (r["cell"], r["delta_cell"], r["area"]) == ("species", 0, 2 ** 21)]
    assert abs(a21 - ctl["value"]) <= ctl["abs_tol"]


def test_fock_block():
    assert W.N_FOCK == 16 and len(set(W.FOCK_J)) == 9
    assert max(W.T00_DIAG) == 10.0 and min(W.J0_DIAG) == -2.0 and max(W.J0_DIAG) == 2.0 / 3.0


def test_dynamical_rows_small_truncation():
    rows = {r["model"]: r for r in W.dynamical_rows_at(2 ** 16, nc=4)}
    assert set(rows) == set(GATE["w3"]["dynamical"]["models"])
    lam = 4.0 * math.pi / 2 ** 16
    for r in rows.values():
        assert r["lambda"] == lam and r["ghosts"] == 0 and r["ir_hermiticity"] < 1e-13
    assert rows["BR_DRESS"]["cocycle_rel_residual"] < 1e-12
    assert abs(rows["BR_STRESS"]["cocycle_rel_residual"] - 1.0) < 1e-12
    assert rows["BR_MIN"]["cocycle_rel_residual"] > 1e-3
    # BR_STRESS shifts K_z by lambda T_00 (max T_00 = 10); the q-deformation defect is ~(pi/p)^2 << lambda here
    assert abs(rows["BR_STRESS"]["ir_defect"] - 10.0 * lam) <= 1e-3 * 10.0 * lam
    # at N_c = 4 the dressing reaches the truncated top shell at O(lambda^2); production uses N_c >= 5
    assert rows["BR_DRESS"]["ir_defect"] < 0.1 * lam


def test_dress_generators_are_unitary_conjugates():
    part = C.particle("g", 3, C.p_of(1024), "A")
    lam = 0.3
    gens = W.deformed_generators("BR_DRESS", part["L"], part["K"], lam)
    big = np.kron(part["K"][2], np.diag(W.J0_DIAG))
    w, v = np.linalg.eigh(0.5 * (big + big.conj().T))
    u = (v * np.exp(1j * lam * w)[None, :]) @ v.conj().T
    for g, x in zip(gens, list(part["L"]) + list(part["K"])):
        assert np.max(np.abs(g - u @ np.kron(x, np.eye(16)) @ u.conj().T)) < 1e-12


def _fake_parts():
    rows = []
    for a in (128, 256):
        for prod in ("gf", "gg"):
            for n, d in W.exchange_configs():
                rows.append({"area": a, "p": a // 4 + 2, "shells": n, "delta": d, "product": prod, "eps_full": 1e-3,
                             "eps_ir": 1e-15, "n_eff": W.n_eff(n, d), "dim": 1})
    single = [{"area": 128, "shells": 5, "delta": d, "ir_hermiticity": 1e-16} for d in (3, 0, 2, 1)]
    alpha = W.run_part("alpha", "smoke", progress=None)
    dyn = [{"model": m, "area": 128, "lambda": 0.1, "n_shells": 5, "ir_defect": 1.0, "ir_hermiticity": 0.0, "ghosts": 0,
            "cocycle_rel_residual": 1.0} for m in reversed(W.MODELS)]
    return {"exchange:gf": {"exchange:gf": [r for r in rows if r["product"] == "gf"][::-1]},
            "exchange:gg": {"exchange:gg": [r for r in rows if r["product"] == "gg"]},
            "single": {"single": single}, "alpha": alpha, "dynamical": {"dynamical": dyn}}


def test_assemble_orders_rows_and_requires_every_part():
    parts = _fake_parts()
    out = W.assemble(parts, "smoke")
    assert out["mechanism"] == "w3" and set(out) >= {"exchange", "single", "alpha", "dynamical", "inputs", "controls"}
    keys = [(r["area"], r["product"]) for r in out["exchange"]]
    assert keys == sorted(keys, key=lambda k: (k[0], ["gf", "gg"].index(k[1])))
    assert [r["delta"] for r in out["single"]] == [0, 1, 2, 3]
    assert [r["model"] for r in out["dynamical"]] == list(W.MODELS)
    merged = {k: v for k, v in parts.items() if not k.startswith("exchange")}
    merged["exchange"] = {"exchange": parts["exchange:gg"]["exchange:gg"] + parts["exchange:gf"]["exchange:gf"]}
    assert W.assemble(merged, "smoke") == out
    json.dumps(out, allow_nan=False)
    broken = copy.deepcopy(parts)
    del broken["single"]
    with pytest.raises(ValueError):
        W.assemble(broken, "smoke")


def test_smoke_grid_and_finite_guard():
    assert W._areas(GATE["w3"]["areas_log2"], "smoke") == [2 ** k for k in range(7, 13)]
    with pytest.raises(ValueError):
        W._check_finite({"x": [1.0, float("nan")]}, "t")


def test_module_hygiene():
    banned = [chr(111) + chr(114) + chr(120)] + ["/" + s + "/" for s in ("Users", "home", "private", "tmp")]
    banned.append("/" + "var" + "/" + "folders" + "/")
    for path in (LANE / "w3_p3d_ramp.py", Path(__file__)):
        text = path.read_text(encoding="utf-8")
        assert not any(b in text for b in banned), path.name
