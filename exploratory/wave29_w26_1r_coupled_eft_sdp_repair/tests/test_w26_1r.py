"""Tests for the W26-1R lane.  Run from the lane folder:

    PYTHONDONTWRITEBYTECODE=1 python -m pytest -W error -p no:cacheprovider tests

They check the frozen gate, every finding against its result file, live recomputations of
representative values, the Lean certificate, the figures, hygiene and the verdict record.
"""
from __future__ import annotations

import copy
import hashlib
import os
import re
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import pytest  # noqa: E402

import build_verdict_inputs as BVI  # noqa: E402
import hygiene as H  # noqa: E402
import verdict as V  # noqa: E402

RESULTS = LANE / "results"
FREEZE = "3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3"
LANE_REL = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
WITNESSES = ("pure_g2", "rn_wgc_2x2", "rn_wgc_4x4", "rn_wgc_5x5")


def load(name: str):
    return V.load_strict_json(RESULTS / name)


def read_text(rel: str) -> str:
    with (LANE / rel).open(encoding="utf-8") as fh:
        return fh.read()


def git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(LANE), *args], capture_output=True)


@pytest.fixture(scope="session", autouse=True)
def _no_bytecode_left():
    yield
    for p in sorted(LANE.rglob("*.pyc")):
        p.unlink()
    for d in sorted(LANE.rglob("__pycache__"), reverse=True):
        d.rmdir()


# ------------------------------------------------------------------ frozen gate and verdict rules

@pytest.mark.parametrize("name", ["design_gate.json", "verdict.py"])
def test_frozen_file_equals_freeze_commit(name):
    top = git("rev-parse", "--show-toplevel").stdout.decode().strip()
    blob = subprocess.run(["git", "-C", top, "show", f"{FREEZE}:{LANE_REL}/{name}"], capture_output=True).stdout
    assert blob and blob == (LANE / name).read_bytes()


def test_verdict_selftest_passes():
    assert V.selftest()["selftest_cases"] >= 10


def test_verdict_record_matches_fresh_build():
    record, evaluation = BVI.build()
    assert load("verdict_inputs.json") == record
    assert load("verdict.json") == evaluation


def test_finding_outcomes():
    ev = V.evaluate(load("verdict_inputs.json"))
    assert ev["finding_outcomes"] == {"C1": "REPAIRED", "C2": "SCOPED", "M1": "REPAIRED", "M2": "REPAIRED",
                                      "m1": "REPAIRED", "m2": "REPAIRED", "REG": "REPAIRED"}
    assert all(ev["scope_invariants"].values())


def test_verdict_given_all_deliverables_is_scoped_obstruction():
    gate = V.load_strict_json(LANE / "design_gate.json")
    rec = copy.deepcopy(load("verdict_inputs.json"))
    rec["deliverables"] = {k: True for k in gate["deliverables"]}
    assert V.evaluate(rec, gate)["verdict"] == "SCOPED_OBSTRUCTION"
    flipped = copy.deepcopy(rec)
    flipped["checks"]["C2.unconditional_all_J_positivity"] = True
    assert V.evaluate(flipped, gate)["verdict"] == "PASS"
    missing = copy.deepcopy(rec)
    missing["deliverables"].pop("D.pytest_clean")
    assert V.evaluate(missing, gate)["verdict"] == "HOLD_EXACT_OPEN_GAP"


# ------------------------------------------------------------------ C1

def _phi_univ() -> list[Q]:
    out = [Q(0)] * 10
    for i, c in ((1, 23), (2, 30), (3, 395)):
        for j in range(7):
            from math import comb
            out[i + j] += c * comb(6, j) * (-1) ** j
    return out


def _mom(coeffs: list[Q], k: int) -> Q:
    return sum((c / (j + k + 1) for j, c in enumerate(coeffs)), Q(0))


def test_c1_residue_weight_exact():
    phi = _phi_univ()
    mu0, mu2 = _mom(phi, 0), _mom(phi, 2)
    assert (mu0, mu2) == (1, Q(221, 1980))
    assert 4 * Q(3, 4) * (mu0 - mu2) == Q(1759, 660) == V.BETA2_PER_W
    assert 4 * Q(3, 4) * mu0 == 3
    assert Q(23) / Q(1759, 660) == Q(15180, 1759)


def test_c1_constant_a_fails_envelope_at_j3():
    phi = _phi_univ()
    ap = sum((c * (Q(1, 4) / (j + 1) - Q(1, 4) / (j + 3)) for j, c in enumerate(phi)), Q(0))
    const = sum((c * (Q(1, 4) / (j + 1) - Q(1) / (j + 3)) for j, c in enumerate(phi)), Q(0))
    assert (ap, const) == (Q(1759, 7920), Q(137, 990)) and const < ap


@pytest.mark.parametrize("wid", WITNESSES)
def test_c1_weight_rule_and_c1_tot(wid):
    gate = V.load_strict_json(LANE / "design_gate.json")
    ws = gate["witnesses"][wid]
    eng = load("w2r_engine.json")["witnesses"][wid]
    gamma, pinned = Q(ws["gamma_gg"]), Q(ws["w26_1_weights"]["w_hg"])
    w = V.resolve_w_hg(gamma, pinned)
    assert Q(eng["weights_resolved"]["w_hg"]) == w
    assert V.net_beta2(gamma, w) <= 0 and Q(eng["net_beta2"]) == V.net_beta2(gamma, w)
    if V.net_beta2(gamma, pinned) > 0:
        assert V.net_beta2(gamma, w - V.W_STEP) > 0
    res = {k: Q(v) for k, v in eng["weights_resolved"].items()}
    c1 = Q(ws["c1_gg"]) + 23 * sum(res.get(k, Q(0)) for k in ("w_hg", "w_hh", "w_psipsi", "w_hpsi"))
    assert Q(eng["c1_tot"]) == c1


@pytest.mark.parametrize("wid", WITNESSES)
def test_c1_witness_certified_and_sampled(wid):
    eng = load("w2r_engine.json")["witnesses"][wid]
    assert eng["all_spin_blocks_certified"] is True and eng["n_failed_cells"] == 0 and eng["cells"] == 1358
    assert load("sample_blocks.json")["checks"][f"{wid}.independent_samples_positive"] is True


def test_c1_exact_layer_recomputes():
    import c1_exact
    fresh = c1_exact.build()
    disk = load("c1_exact.json")
    assert fresh == disk and V.dump_strict_json(fresh) == read_text("results/c1_exact.json")
    assert all(disk[k] is True for k in disk if k.startswith("C1."))


# ------------------------------------------------------------------ C2

def test_c2_checks_scoped():
    checks = load("c2_finite_ir.json")["checks"]
    assert checks.pop("C2.unconditional_all_J_positivity") is False
    assert checks and all(v is True for v in checks.values())


def test_c2_corridor_table_monotone():
    rows = load("c2_corridor_table.json")["entries"]
    eps = [Q(r["eps_max"]) for r in rows]
    bs = [Q(r["B_star_min_lb"]) for r in rows]
    assert eps[0] == Q(1, 100) and eps == sorted(eps, reverse=True) and eps[-1] == Q(1, 2 ** 140)
    assert bs == sorted(bs)
    for r in rows:
        assert Q(r["B_star_min_lb"]) <= min(Q(str(v)) for v in r["per_witness"].values()) * Q(1000001, 1000000)


def test_c2_nogo_witnesses_beyond_corridor():
    c2 = load("c2_finite_ir.json")
    rows = load("c2_corridor_table.json")["entries"]
    named = {Q(1, 100): Q(c2["corridor_min_over_witnesses"]["gate_upper"]),
             Q(1, 1000): Q(c2["corridor_min_over_witnesses"]["x26_1_counterexample"])}
    assert len(c2["nogo_witnesses"]) == 8
    for w in c2["nogo_witnesses"]:
        eps = Q(w["eps"])
        best = max([Q(r["B_star_min_lb"]) for r in rows if Q(r["eps_max"]) >= eps] + [named[eps]])
        assert w["mps_negative"] and w["zero_cut_positive"] and float(w["mps_value"]) < 0
        assert Q(w["B"]) > best


def test_c2_mps_moments_exact():
    import mps as MP
    phi = _phi_univ()
    eps = Q(1, 100)
    d = MP.moment_defects(phi, eps, MP.eta(phi, eps), extra=1)
    assert d[:3] == [0, 0, 0] and d[3] != 0


def test_c2_theorem_document():
    text = read_text("c2_nogo_theorem.md")
    for marker in ("Theorem (no uniform finite-IR positivity)", "dominated convergence", "Mehler-Heine",
                   "2102.08951", "2203.08164v2", "2201.06602"):
        assert marker in text


# ------------------------------------------------------------------ M1

def test_m1_results():
    m = load("m1_gate.json")
    gate = V.load_strict_json(LANE / "design_gate.json")["gate_fuzz"]
    assert all(m["checks"].values())
    assert m["fuzz_in_process"]["cases"] >= gate["min_in_process_cases"] and m["fuzz_in_process"]["mismatch_count"] == 0
    assert m["fuzz_isolated"]["cases"] >= gate["min_isolated_subprocess_cases"] and m["fuzz_isolated"]["mismatch_count"] == 0
    assert m["probe"]["pinned_refuted_gate"]["passed"] == 18 and m["oracle_sensitivity"]["all_detected"] is True


def test_m1_probe_live_21_of_21():
    import probe_gate as P
    res = P.probe(P.THIS_GATE, require_corridor=True)
    assert res["passed"] == res["total"] == 21 and P.expected_statuses_match_frozen_gate()


def test_m1_subnormal_finite_log_live():
    import uv_eft_gate as G
    base = dict(M_s=10 ** 4, M_KK=10 ** 5, g_2=0, f_2=0, g_3=0, beta=0, c_R2=0, c_hpsi=0, units="dimensionless_M")
    resp = G.evaluate_uv_vacuum(base | {"m_IR_over_M": 5e-324})
    assert resp["status"] == "ADMISSIBLE"
    assert abs(resp["log_M_over_m_IR"] - 744.4281322176367) < 1e-9
    assert "statement" in resp["finite_ir_corridor"]
    bad = G.evaluate_uv_vacuum(base | {"g_2": 10 ** 400})
    assert bad["status"] == "FAIL_CLOSED_INVALID" and any("magnitude_guard" in e for e in bad["validation_errors"])


def test_m1_bounds_pinned():
    import uv_eft_gate as G
    assert hashlib.sha256((RESULTS / "gate_bounds.json").read_bytes()).hexdigest() == G.BOUNDS_SHA256


# ------------------------------------------------------------------ M2

def test_m2_results():
    m = load("m2_seams.json")
    assert all(m["checks"].values()) and m["n_seam_points"] == 127 and m["precision_bits"] == 512
    pts = m["seam_points"]
    assert all(v["ok"] and float(v["min_pivot"]) > 0 for p in pts for v in p["witnesses"].values())
    assert sum("angular gap" in p["label"] for p in pts) == 21


def test_m2_angular_gap_point_live():
    import m2_seams as S
    m = load("m2_seams.json")
    cells = load("w2r_cells.json")
    p = next(p for p in m["seam_points"] if p["label"] == "J=201 B=20 angular gap")
    J, x = p["J"], Q(p["x"])
    assert (2 * J + 1) ** 2 * x < 400
    specs = tuple(sorted({w["gg_spec"] for w in cells["witnesses"].values()}))
    vals = S.point_values(J, x, specs)
    for wid in WITNESSES:
        got = S.witness_at_point(J, x, vals, cells["witnesses"][wid])
        assert got["ok"] and got["min_pivot"] == p["witnesses"][wid]["min_pivot"]


# ------------------------------------------------------------------ m1, m2, REG

def test_m1_outward_decimal():
    lo, hi = (Q(v) for v in load("exact_checks.json")["m1"]["I3_at_eps_refute_ub_interval_exact"])
    assert lo <= hi <= Q(-270129, 10 ** 26) and Q(-27013, 10 ** 25) < lo


def test_m1_labels_exact():
    phi30 = [Q(0)] * 7
    for i, c in ((1, Q(30)), (2, Q(285, 4)), (3, Q(-945, 4))):
        for j in range(4):
            from math import comb
            phi30[i + j] += c * comb(3, j) * (-1) ** j
    jac = [Q(1), Q(-18), Q(45)]                      # P^(0,6)_2(1 - 2y) in powers of y
    i3 = sum((c * a / (j + 2 * k + 1) for j, c in enumerate(phi30) for k, a in enumerate(jac)), Q(0))
    k3 = i3 - sum((c * a / (j + 2 * k + 3) for j, c in enumerate(phi30) for k, a in enumerate(jac)), Q(0))
    assert (i3, k3) == (Q(-43, 77), Q(-61, 572))


def test_m2_citations():
    import m2_literature as ML
    cc = ML.citation_checks(read_text("report.md"), read_text("c2_nogo_theorem.md"))
    assert all(cc.values()) and load("m2_literature.json")["citation_checks"] == cc


def test_reg_scripts_adapted():
    assert load("exact_checks.json")["checks"]["REG.exact_checks_adapted"] is True
    assert load("sample_blocks.json")["checks"]["REG.sample_blocks_adapted"] is True
    assert load("m1_gate.json")["checks"]["REG.probe_gate_adapted"] is True
    assert "wave26_audit_x26_1" in load("exact_checks.json")["adapted_from"]
    assert all(load("exact_checks.json")["checks"].values())


# ------------------------------------------------------------------ Lean

def _lean() -> str:
    import lean_verify as L
    return L.lean_binary()


def test_lean_generator_matches_file():
    import make_lean
    assert make_lean.build() == read_text("lean/W26_1R_Certificate.lean")


def test_lean_builds_clean_live():
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([_lean(), "-j1", "W26_1R_Certificate.lean"], cwd=LANE / "lean", capture_output=True, text=True, env=env)
    assert p.returncode == 0 and (p.stdout + p.stderr).strip() == ""


def test_lean_record():
    rec = load("lean_verify.json")
    assert all(rec["checks"].values()) and rec["theorems"] == 53
    assert set(rec["axioms_used"]) <= {"propext", "Quot.sound"}
    assert rec["mutants_killed"] == len(rec["mutations"]) == 25


def test_lean_source_has_no_escape_hatches():
    import lean_verify as L
    body = L.strip_comments(read_text("lean/W26_1R_Certificate.lean"))
    for word in ("sorry", "admit", "native_decide", "ofReduceBool", "implemented_by", "axiom", "import"):
        assert not re.search(rf"\b{word}\b", body)


@pytest.mark.parametrize("label", ["beta2_per_unit_weight", "positive_denominator_guard"])
def test_lean_mutant_rejected_live(label):
    import lean_verify as L
    src = read_text("lean/W26_1R_Certificate.lean")
    old, new = next((o, n) for lab, o, n in L.mutations(src) if lab == label)
    assert src.count(old) == 1
    env = dict(os.environ, ELAN_OFFLINE="1")
    p = subprocess.run([_lean(), "-j1", "--stdin"], input=src.replace(old, new), cwd=LANE / "lean",
                       capture_output=True, text=True, env=env)
    assert p.returncode != 0 and "error" in (p.stdout + p.stderr).lower()


# ------------------------------------------------------------------ figures

def test_figures_match_generator():
    import make_figures as F
    out = F.build()
    for rel, data in out["files"].items():
        assert (LANE / rel).read_bytes() == data
    assert load("figures.json") == out["record"]


def test_figures_fonts_and_dpi():
    rec = load("figures.json")
    pdfs = [e for r, e in rec["files"].items() if r.endswith(".pdf")]
    pngs = [e for r, e in rec["files"].items() if r.endswith(".png")]
    assert len(pdfs) == len(pngs) == 2
    assert all(set(e["fonts"]) <= {"ArialMT", "Arial-BoldMT"} and e["fonts"] for e in pdfs)
    assert all(e["dpi"] == [300.0, 300.0] for e in pngs)


def test_figures_visually_inspected():
    rec = load("figure_inspection.json")
    assert rec["visually_inspected"] is True
    for rel, entry in rec["files"].items():
        assert hashlib.sha256((LANE / rel).read_bytes()).hexdigest() == entry["sha256"]
    assert set(rec["files"]) == {r for r in load("figures.json")["files"] if r.endswith(".png")}


# ------------------------------------------------------------------ hygiene and records

def test_hygiene_clean():
    found = H.scan(LANE)
    found.pop("bytecode")      # pytest itself may hold bytecode during the run; finalize checks it afterwards
    assert not any(found.values()), found


def test_no_remote_compute_imports():
    assert H.remote_compute_imports(LANE) == []


def test_scope_invariants():
    gate = V.load_strict_json(LANE / "design_gate.json")
    assert all(BVI.scope_invariants(gate).values())


def test_report_file_map_line_counts():
    rows = re.findall(r"^\| (\S+) \| 1-(\d+) \|", read_text("report.md"), flags=re.M)
    assert len(rows) >= 25
    for rel, n in rows:
        with (LANE / rel).open(encoding="utf-8") as fh:
            assert sum(1 for _ in fh) == int(n), rel


def test_decisions_log():
    lines = read_text("decisions.tsv").splitlines()
    rows = [ln.split("\t") for ln in lines]
    assert rows[0] == ["id", "date", "decision", "rationale", "evidence"]
    assert all(len(r) == 5 for r in rows) and len(set(lines)) == len(lines)
    assert len({r[0] for r in rows}) == len(rows)


def test_manifest_matches_results():
    import reproduce as R
    assert R.check_manifest() == {"manifest.present": True, "manifest.matches": True}
