"""Unit and replay tests for Wave 53 Track 2A (W53-XB3-1LOOP-EIKONAL)."""
from __future__ import annotations

import base64
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import build_evidence  # noqa: E402
import counterfactuals  # noqa: E402
import harvest  # noqa: E402
import indep_kernel as IK  # noqa: E402
import verdict  # noqa: E402


def _load(name: str):
    return json.loads((ROOT / "results" / name).read_text())


def test_harvest_roundtrip_and_corruption_detection():
    payload = b'{"ok":true,"value":42}'
    gz = gzip.compress(payload, compresslevel=9, mtime=0)
    raw_sha = sha256(payload).hexdigest()
    gz_sha = sha256(gz).hexdigest()
    b64 = base64.b64encode(gz).decode("ascii")
    good_log = "\n".join(
        [
            f"PAYLOAD sample 1 {raw_sha} {gz_sha}",
            f"CHUNK sample 0 {gz_sha} {b64}",
            f'COMPLETE {{"digests": {{"sample": "{raw_sha}"}}, "spend_usd": 0}}',
        ]
    ).encode("utf-8")
    decoded, receipt, complete = harvest.decode_stream(good_log)
    assert decoded["sample"] == payload
    assert receipt["sample"]["sha256"] == raw_sha
    assert complete["spend_usd"] == 0

    bad_chunk = good_log.replace(f"CHUNK sample 0 {gz_sha}".encode("utf-8"), f"CHUNK sample 0 {'0' * 64}".encode("utf-8"))
    with pytest.raises(ValueError, match="Corrupt or duplicate chunk"):
        harvest.decode_stream(bad_chunk)

    bad_complete = good_log.replace(f'"sample": "{raw_sha}"'.encode("utf-8"), f'"sample": "{"f" * 64}"'.encode("utf-8"))
    with pytest.raises(ValueError, match="Completion digest mismatch"):
        harvest.decode_stream(bad_complete)


def test_counterfactuals_replay_matches_frozen_f0_through_f123():
    live = counterfactuals.run()
    saved = _load("counterfactuals.json")
    assert live == saved
    for key in ("F0", "F1", "F2", "F3", "F123"):
        assert live["verdict_map"][key] == "BOUNDARY3_PARTIALLY_SCOPED"
    assert live["sensitivity_cases"]["S2_closed_2body_tree_optical_obstruction"]["verdict"] == "BOUNDARY3_OBSTRUCTED"


def test_build_evidence_replay_and_amended_verdict():
    summary, evidence, cls = build_evidence.build()
    assert summary == _load("summary.json")
    assert evidence == _load("evidence.json")
    assert cls == _load("classification.json")
    assert verdict.classify(evidence) == "AMENDED"
    assert len(evidence["material_amendments"]) == 7
    assert all(evidence["probes_completed"].values())


def test_probe1_post_merge_portability_and_tamper_findings():
    p1 = _load("probe1.json")
    assert p1["clone_audit"]["commit_diff_tree_72004ed0"]["strictly_scoped"] is True
    assert p1["clone_audit"]["reproduce_check_at_72004ed0"]["passed"] is False
    assert p1["clone_audit"]["pytest_at_72004ed0"]["passed"] is True
    assert p1["tamper_audit"]["fixture_count"] >= 12
    by_id = {row["id"]: row for row in p1["tamper_audit"]["fixtures"]}
    assert by_id["T06"]["output"] == "BOUNDARY3_RESOLVED"
    assert by_id["T09"]["rejected"] is True
    assert by_id["T10"]["rejected"] is True
    assert by_id["T12"]["rejected"] is True
    assert by_id["T13"]["rejected"] is True
    assert by_id["T16"]["rejected"] is True
    assert by_id["T17"]["local_pin_drifts"]["w46_amp.py"]["matches_pin"] is False


def test_probe2_unresolved_anchors_and_tree_sign_audit():
    summary = _load("summary.json")["probe2"]
    assert summary["resolved_at_1344_5088"] == 212
    assert summary["resolved_at_10176_20352_s64"] == 220
    assert summary["unresolved_8_drift_10176_s64_to_20352_s64"] < 1e-13
    assert summary["unresolved_8_drift_5088_s32_to_10176_s32"] < 1e-13
    assert summary["tree_im_negative_anchors"] == 0
    assert summary["angular_negative_im_aj_blocks"] == 0
    assert summary["angular_deficits"] == 188
    assert summary["conventions"]["planar_s_exponent"]["neg_delays_220_refined"] == 116
    assert summary["conventions"]["symmetric_prefactor"]["neg_delays_220_refined"] == 20


def test_probe3_horner_bug_regression_and_a13_cutoffs():
    import mpmath as mp

    # Direct live regression check of independent Euler reflection vs 50-dps mpmath
    mp.mp.dps = 50
    x_val, eps_val = 21.51, 1e-4
    x_mp, y_mp = mp.mpf(x_val), mp.mpf(-eps_val)
    z_mp = -(x_mp + y_mp)
    exact = (mp.gamma(1 - x_mp) * mp.gamma(1 - y_mp) * mp.gamma(1 - z_mp) / (
        mp.gamma(1 + x_mp) * mp.gamma(1 + y_mp) * mp.gamma(1 + z_mp)
    ) - 1) / (x_mp * y_mp * z_mp)
    indep_val = float(IK.vm1_over_xyz(np.array([x_val]), np.array([eps_val]), np.array([x_val - eps_val]))[0])
    assert abs(indep_val - float(exact)) / abs(float(exact)) < 1e-14

    a13 = _load("probe3_a13.json")
    audit = a13["digamma_shortcut_mpmath_audit"]
    assert audit["probe_count"] == 26
    assert audit["min_rel_err_pr108_buggy_horner"] > 0.9998
    assert audit["max_rel_err_digamma_hurwitz_fixed_horner"] < 1e-11
    assert audit["max_rel_err_indep_reflection"] < 1e-11
    assert a13["c2_mpmath_50dps_max_rel_diff_1_to_176"] < 1e-12
    assert a13["optical_curve_endpoints"]["pinned_1000_5_rel_err"] < 1e-15


def test_probe4_disk_three_contours_and_s1600_decay():
    p4 = _load("summary.json")["probe4"]
    assert p4["energies"] == [64, 100, 250, 625, 1600]
    assert p4["worst_mesh_drift_64_625"] < 1e-10
    assert p4["worst_3contour_diff_64_625"] < 1e-13
    assert p4["integrated_overshoots_64_625"] == 12
    assert p4["s1600_contour_diff_015_vs_020"] == 0.0
    assert p4["s1600_all_below_2"] is True
    for sector, slope in p4["s1600_secants_625_1600"].items():
        assert 1.0 < slope < 2.0, f"Unexpected S=1600 secant on {sector}: {slope}"


def test_probe5_lean_and_readonly_gigalean():
    p5 = _load("probe5.json")
    cert = p5["audit_lean_certificate"]
    assert cert["theorem_count"] == 25
    assert cert["mutations_killed_count"] == 25
    assert cert["axioms"] == 0
    assert cert["imports"] == 0
    assert cert["sorry"] == 0
    assert cert["warnings"] == 0
    assert p5["target_lean_audit"]["theorem_count"] == 36
    assert p5["target_lean_audit"]["mutations_killed_count"] == 36
    assert p5["gigalean_readonly"]["vbm_writes_performed"] == 0
    assert p5["gigalean_readonly"]["all_cross_references_resolved"] is True


def test_hygiene_zero_banned_token_private_paths_and_bytecode():
    ban = bytes((111, 114, 120))
    private_pat = re.compile(
        b"/" + b"(?:" + b"|".join([b"Users/", b"home/[A-Za-z]", b"private/" + b"tmp/", b"Volumes/", b"mnt/[A-Za-z]"]) + b")"
    )
    for path in ROOT.rglob("*"):
        assert "__pycache__" not in path.parts, f"Unexpected bytecode cache: {path}"
        if path.is_file():
            assert path.suffix != ".pyc", f"Unexpected pyc file: {path}"
            blob = path.read_bytes()
            assert ban not in path.relative_to(ROOT).as_posix().lower().encode(), f"Banned token in filename: {path}"
            assert ban not in blob.lower(), f"Banned token in file: {path}"
            assert not private_pat.search(blob), f"Private host path in file: {path}"
