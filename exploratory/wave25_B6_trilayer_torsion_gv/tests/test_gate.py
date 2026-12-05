"""Preflight gate, verdict reachability, hygiene, and SNF/Lean tests for Wave 25 B6."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
from fractions import Fraction

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "lean") not in sys.path:
    sys.path.insert(0, str(ROOT / "lean"))

from lean_verify import verify_lean  # noqa: E402
import run_b6  # noqa: E402
from toric_snf import build_trilayer_mirror_geometry, enumerate_effective_mori_curves, exact_divisor_volumes  # noqa: E402
from verdict import VALID_OVERALL_VERDICTS, compute_verdict  # noqa: E402


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict:
    out: dict = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def test_design_gate_frozen_and_pinned_inputs() -> None:
    gate = _strict_load(ROOT / "design_gate.json")
    assert gate["status"] == "FROZEN_BEFORE_RUN"
    assert gate["lane"] == "wave25_B6_trilayer_torsion_gv"
    for info in gate["pinned_inputs"].values():
        p = ROOT / info["path"]
        assert p.is_file()
        assert hashlib.sha256(p.read_bytes()).hexdigest() == info["sha256"]


def test_verdict_all_five_classes_reachable_and_strict_types() -> None:
    seen = set()
    cases = [
        {"lean_pass": False, "pins_ok": True, "total_pfvs_evaluated": 72, "active_racetrack_count": 10, "all_even_active_racetrack_count": 6, "weak_gs_racetrack_count": 2},
        {"lean_pass": True, "pins_ok": True, "total_pfvs_evaluated": 0, "active_racetrack_count": 0, "all_even_active_racetrack_count": 0, "weak_gs_racetrack_count": 0},
        {"lean_pass": True, "pins_ok": True, "total_pfvs_evaluated": 72, "active_racetrack_count": 0, "all_even_active_racetrack_count": 0, "weak_gs_racetrack_count": 0},
        {"lean_pass": True, "pins_ok": True, "total_pfvs_evaluated": 72, "active_racetrack_count": 50, "all_even_active_racetrack_count": 0, "weak_gs_racetrack_count": 0},
        {"lean_pass": True, "pins_ok": True, "total_pfvs_evaluated": 72, "active_racetrack_count": 72, "all_even_active_racetrack_count": 6, "weak_gs_racetrack_count": 6},
    ]
    for c in cases:
        seen.add(compute_verdict(c)["overall_verdict"])
    assert seen == set(VALID_OVERALL_VERDICTS)

    with pytest.raises(TypeError):
        compute_verdict({**cases[-1], "lean_pass": 1})
    with pytest.raises(ValueError):
        compute_verdict({**cases[-1], "total_pfvs_evaluated": True})


def test_snf_z2_torsion_and_72_witnesses_exact() -> None:
    b1 = _strict_load(ROOT / "inputs" / "b1_to_b2_handoff.json")
    b2 = _strict_load(ROOT / "inputs" / "b1_handoff_evaluated.json")
    b1_map = {c["polytope_id"]: c for c in b1["candidates"]}
    b2_map = {r["polytope_id"]: r for r in b2["results"]}

    total_w = 0
    for pid in ("KS_59_3_02", "KS_75_3_08"):
        ws = b2_map[pid]["all_certified_pfv_witnesses"]
        p_samples = [[Fraction(x) for x in w["p"]] for w in ws]
        g = build_trilayer_mirror_geometry(b1_map[pid]["dual_vertices_M"], require_positive_p_samples=p_samples)
        assert g["mirror_lattice_index"] == 2
        assert g["snf_points"] == [1, 1, 1, 2]
        assert g["all_points_fourth_coord_even"] is True
        eff = enumerate_effective_mori_curves(g["mori_generators"], max_deg=2)
        assert len(eff) >= 15
        for w in ws:
            total_w += 1
            n_calc = [[sum(g["cubic"][a][b][c] * int(w["M"][c]) for c in range(3)) for b in range(3)] for a in range(3)]
            assert n_calc == w["N_matrix"]
        # Smoke-check run_b6 evaluation on witness 0
        rec0 = run_b6.evaluate_pfv_racetrack(pid, 0, ws[0], g, eff, [0.1, 1.0, 10.0], 0.25, 0.01)
        assert rec0["Q_PFV"] == str(ws[0]["Q_PFV"])
        assert len(exact_divisor_volumes(g["cubic"], p_samples[0])) == 3
    assert total_w == 72


def test_lean_pure_init_and_five_mutants() -> None:
    res = verify_lean(None)
    assert res["pass"] is True
    assert res["theorem_count"] == 15
    assert res["mutants_killed"] == 5
    assert res["checks"]["no_classical_choice"] is True


def test_zero_banned_tokens_or_control_bytes() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        assert banned not in path.name.lower(), f"Banned token in filename {path}"
        if path.suffix.lower() in (".png", ".pdf", ".gz", ".pyc"):
            continue
        text = path.read_text(encoding="utf-8")
        assert banned not in text.lower(), f"Banned token in {path}"
        for idx, ch in enumerate(text):
            code = ord(ch)
            if code < 32 and ch not in ("\n", "\r", "\t"):
                raise AssertionError(f"Control byte 0x{code:02x} at {path}:{idx}")
