"""Pillar H verification tests for Schema v5 hardening and read-only GigaLean pin verification."""
from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import gigalean_pin_verifier as glv
import verdict as v


def test_saved_gigalean_12_pins_and_g02_rejection():
    res = glv.verify_saved(glv.OUT, REPO)
    s = res["summary"]
    assert s["verified_records"] == 12
    assert s["pr103_pins"] == 9
    assert s["entropy_pins"] == 3
    assert s["total_declarations"] == 320
    assert all(case["rejected"] for case in res["g02_self_test"].values())


def test_gigalean_cli_rejects_fabricated_g02_payload(tmp_path):
    saved = v.parse(glv.OUT.read_bytes())
    tampered = deepcopy(saved)
    tampered["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    tampered["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    bad_file = tmp_path / "bad_gl.json"
    bad_file.write_text(json.dumps(tampered, indent=2, sort_keys=True) + "\n")
    proc = subprocess.run(
        [sys.executable, "-B", str(LANE / "gigalean_pin_verifier.py"), "--verify-file", str(bad_file)],
        capture_output=True,
        text=True,
        cwd=LANE,
    )
    assert proc.returncode != 0


def test_saved_schema_v5_card_and_hardening_ledger():
    card = v.parse((LANE / "results/toe_parameter_card_v5.json").read_bytes())
    hard = v.parse((LANE / "results/pillar_h_hardening.json").read_bytes())
    assert card["schema"] == 5
    assert card["baseline"] == "5687dc29cd4e69748a14efe7f4fa9e0e227b1315"
    assert len(card["provenance"]) == 11
    assert card["lsoda_attribution"]["no_2to2_fortran_lsoda_warnings"] == 0
    assert card["lsoda_attribution"]["kinetic_fortran_lsoda_warnings"] == 8
    p3 = card["pillars"]["3_Scattering"]
    assert p3["double_Regge_max_local_slope_primary"] < 2.0
    assert p3["double_Regge_max_local_slope_audit"] < 2.0
    assert round(p3["double_Regge_max_local_slope_audit"], 5) == 1.99813
    assert hard["level4_closure"]["rejected_by_verdict_py"] == 10
    assert hard["level4_closure"]["g02_pin_verifier_rejected"] is True
    assert hard["pr103_38_tamper_closure"]["rejected"] == 38
    assert hard["rge_vl_reconciliation"]["passed"] is True
    assert len(hard["amendments_closed"]) == 7
