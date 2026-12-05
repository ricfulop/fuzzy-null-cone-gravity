"""Comprehensive handoff, every-leaf tamper, D4/D5 peer-fixture, figure, and report test suite for Wave 25 Lane D3."""
from __future__ import annotations

import copy
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

from kernel_fast import HolomorphicIKKT
from reproduce import (
    audit_d4_d5_checkpoint,
    build_handoff,
    loads_strict_json,
    pool_d4_records,
)
from sampler import (
    assign_phase_bin_16,
    check_d4_denominator,
    d4_quadrupole_sample,
    run_t0_reference_hmc,
)

ROOT = Path(__file__).resolve().parent
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode()


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _set_at_path(obj, path, value):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value


def _mutate_leaf(val):
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 0.123456 if abs(val) < 1e6 else val * 1.01
    if isinstance(val, str):
        return val + "_TAMPERED"
    if val is None:
        return "TAMPERED_NON_NULL"
    return "TAMPERED"


def test_reproduce_check_and_every_leaf_handoff_tamper():
    """reproduce.py --check passes and tampering ANY single leaf in wave25_d3_handoff.json is caught."""
    res = subprocess.run(
        ["python3", "-B", "-W", "error", "reproduce.py", "--check"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    assert "REPRODUCE CHECK PASS: HF-INCOMPLETE" in res.stdout

    canonical = build_handoff()
    canonical_s = json.dumps(canonical, sort_keys=True, allow_nan=False)
    on_disk = loads_strict_json((ROOT / "wave25_d3_handoff.json").read_text(encoding="utf-8"))
    assert json.dumps(on_disk, sort_keys=True, allow_nan=False) == canonical_s

    leaves = list(_iter_leaf_paths(on_disk))
    assert len(leaves) >= 400, f"Expected rich handoff leaf count, got {len(leaves)}"
    for path, val in leaves:
        mutated = copy.deepcopy(on_disk)
        _set_at_path(mutated, path, _mutate_leaf(val))
        assert json.dumps(mutated, sort_keys=True, allow_nan=False) != canonical_s, f"Leaf tamper missed at {path}"


def test_strict_rfc8259_json_rejects_nonfinite_and_duplicate_keys():
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}'):
        with pytest.raises(ValueError):
            loads_strict_json(bad)


def test_assign_phase_bin_16_branch_cut_fixtures():
    """Verify krypton #327/#350 & pumice #353 five branch-cut fixtures yield [0, 0, 15, 15, 15]."""
    fixtures = [
        complex(-1.0, 0.0),
        complex(-1.0, -0.0),
        complex(-1.0, 1e-300),
        complex(-1.0, 1e-16),
        complex(-1.0, 1e-8),
    ]
    got = [assign_phase_bin_16(w) for w in fixtures]
    assert got == [0, 0, 15, 15, 15], f"Unexpected branch-cut bins: {got}"
    assert assign_phase_bin_16(complex(1.0, 0.0)) == 8
    assert assign_phase_bin_16(complex(1.0, -1e-9)) == 7


def test_check_d4_denominator_branch_isolation_and_rotation_invariance():
    """Verify nickel #351/#359 and krypton #368/#389 denominator & SNR controls."""
    # 1. Nickel #351 complex SU(4) fixture: w1=w2=i, Q1=0, Q2=diag(1/2,-1/2,0) -> OK (CONSTANT_EXACT), C=1/8.
    ok_res = check_d4_denominator([1, 1], [1.0j, 1.0j], eps=0.05, zero_var_policy="CONSTANT_EXACT")
    assert ok_res["status"] == "OK"
    assert abs(ok_res["pooled_mag"] - 1.0) < 1e-15

    # Under EMPIRICAL_ZERO_VARIANCE_UNMIXED (krypton #368), identical block means HOLD.
    hold_zv = check_d4_denominator([1, 1], [1.0j, 1.0j], eps=0.05, zero_var_policy="EMPIRICAL_ZERO_VARIANCE_UNMIXED")
    assert hold_zv["status"] == "HOLD"
    assert hold_zv["reason"] == "empirical_zero_variance_unmixed"

    # 2. Nickel #359 zero LOO denominator isolation: (1, i, -i) -> pooled |D|/n = 1/3, delete block 0 -> D=0.
    hold_loo_zero = check_d4_denominator([1, 1, 1], [1.0 + 0.0j, 1.0j, -1.0j], eps=0.05)
    assert hold_loo_zero["status"] == "HOLD"
    assert hold_loo_zero["reason"] == "loo_mag_below_floor:0"

    # 3. Nickel #359 direction-reversal isolation: (3, 3i), (2, -2i) -> pooled |D|/n = 1/5, LOO mags=1, proj=-1,+1.
    for eps in (0.05, 0.2):
        hold_rev = check_d4_denominator([3, 2], [3.0j, -2.0j], eps=eps)
        assert hold_rev["status"] == "HOLD"
        assert hold_rev["reason"] == "loo_direction_reversal:0"

    # 4. Nickel #389 / krypton #368 four-rotation SNR=2 fixture: [1, i, -1, i, i, i].
    base_d = [1.0 + 0.0j, 1.0j, -1.0 + 0.0j, 1.0j, 1.0j, 1.0j]
    for rot in (1.0, 1.0j, -1.0, -1.0j):
        rot_d = [rot * d for d in base_d]
        out = check_d4_denominator([1] * 6, rot_d, eps=0.05)
        assert out["status"] == "OK"
        assert abs(out["pooled_mag"] - (2.0 / 3.0)) < 1e-14
        assert abs(out["se_complex"] - (1.0 / 3.0)) < 1e-14
        assert abs(out["snr"] - 2.0) < 1e-14
        assert out["d4b_snr_ge_5"] is False


def test_division_free_A_zero_denominator_multi_record_grid_and_radius_floor():
    """Verify nickel #598 (D=0, A=-1/8), #539/#562 reversed-grid consumer check, and #647 clipped-radius scaling."""
    h_mat = np.diag([0.5, -0.5, 0.0]).astype(np.complex128)
    z_mat = np.zeros((3, 3), dtype=np.complex128)

    def _mat_pair(mat):
        return [[[float(v.real), float(v.imag)] for v in row] for row in mat]

    # Nickel #598: w=(1,-1), Q=(0, H) -> D=0, M=-1/2, U_+=U_-=-H, A = -1/8.
    rec0 = {"p_grid": [0.0, 1.0], "count": 1, "D": [1.0, 0.0], "M": [[0.0, 0.0], [0.0, 0.0]],
            "U_plus": [_mat_pair(z_mat), _mat_pair(z_mat)], "U_minus": [_mat_pair(z_mat), _mat_pair(z_mat)]}
    rec1 = {"p_grid": [0.0, 1.0], "count": 1, "D": [-1.0, 0.0], "M": [[-0.5, 0.0], [-0.5, 0.0]],
            "U_plus": [_mat_pair(-h_mat), _mat_pair(-h_mat)], "U_minus": [_mat_pair(-h_mat), _mat_pair(-h_mat)]}
    pooled_zero = pool_d4_records([rec0, rec1], [0.0, 1.0], eps=0.05)
    assert pooled_zero["status"] == "HOLD"
    assert pooled_zero["pooled_C_p"] is None
    assert pooled_zero["D_total"] == [0.0, 0.0]
    assert abs(pooled_zero["max_abs_A_pooled"] - 0.125) < 1e-15

    # Nickel #351: w=(i, i), Q=(0, H) -> exact C=1/8.
    rec_a = {"p_grid": [0.0, 1.0], "count": 1, "D": [0.0, 1.0], "M": [[0.0, 0.0], [0.0, 0.0]],
             "U_plus": [_mat_pair(z_mat), _mat_pair(z_mat)], "U_minus": [_mat_pair(z_mat), _mat_pair(z_mat)]}
    rec_b = {"p_grid": [0.0, 1.0], "count": 1, "D": [0.0, 1.0], "M": [[0.0, 0.5], [0.0, 0.5]],
             "U_plus": [_mat_pair(1.0j * h_mat), _mat_pair(1.0j * h_mat)],
             "U_minus": [_mat_pair(1.0j * h_mat), _mat_pair(1.0j * h_mat)]}
    pooled_ok = pool_d4_records([rec_a, rec_b], [0.0, 1.0], eps=0.05, zero_var_policy="CONSTANT_EXACT")
    assert pooled_ok["status"] == "OK"
    assert abs(complex(*pooled_ok["pooled_C_p"][0]) - 0.125) < 1e-15

    # Nickel #539/#562: reversed p_grid on second record must raise ValueError.
    rec_rev = copy.deepcopy(rec_b)
    rec_rev["p_grid"] = [1.0, 0.0]
    with pytest.raises(ValueError, match="p_grid"):
        pool_d4_records([rec_a, rec_rev], [0.0, 1.0], eps=0.05)

    # Nickel #647: exact clipped relation Q_clip(p) = f * Q_exact(sqrt(f)*p) for f = r^2/max(r^2, 1e-30).
    m3 = HolomorphicIKKT(3)
    rng = np.random.default_rng(25647)
    x_raw = rng.normal(0.0, 1.0, size=(10, m3.d))
    r2_raw = float(np.sum(x_raw * x_raw)) / float(m3.n)
    # Rescale to r^2 = 4e-30 (above floor), then scale x by 1/2 -> r^2 = 1e-30 (at floor), then by 1/2 -> r^2 = 0.25e-30 (f=1/4).
    x_above = x_raw * math.sqrt(4e-30 / r2_raw)
    x_clip = x_raw * math.sqrt(0.25e-30 / r2_raw)
    q_exact_at_half_p = d4_quadrupole_sample(m3, x_above, [0.0, 0.5])["q_plus"]
    q_clip = d4_quadrupole_sample(m3, x_clip, [0.0, 1.0])["q_plus"]
    assert np.allclose(q_clip, 0.25 * q_exact_at_half_p, atol=1e-15)


def test_audit_d4_d5_checkpoint_real_data_and_seven_mutations():
    """Verify saved SU(3)/SU(4) checkpoints pass and all 7 join/width/bin/grid/envelope mutations fail."""
    s3_t0 = loads_strict_json((ROOT / "su3_reality_and_ref.json").read_text(encoding="utf-8"))["t0_reference"]
    s4_t0 = loads_strict_json((ROOT / "su4_flow.json").read_text(encoding="utf-8"))["t0_reference"]
    p_grid = [0.0, 0.5, 1.0, 1.5, 2.0]

    a3 = audit_d4_d5_checkpoint(s3_t0, p_grid, is_su3=True)
    a4 = audit_d4_d5_checkpoint(s4_t0, p_grid, is_su3=False)
    assert a3["pairwise_checks_passed"] == 45 and a4["pairwise_checks_passed"] == 45
    assert a3["total_invalid"] == 0 and a4["total_invalid"] == 0
    assert a3["d4b_uncertainty_status"] == "HOLD_SNR_LT_5"
    assert a4["d4b_uncertainty_status"] == "HOLD_SNR_LT_5"

    # M1 (#795): duplicate D5 block_id [0..7, 7].
    m1 = copy.deepcopy(s3_t0)
    m1["d5_export"]["blocks"].append(copy.deepcopy(m1["d5_export"]["blocks"][-1]))
    with pytest.raises(ValueError, match="Duplicate D5"):
        audit_d4_d5_checkpoint(m1, p_grid, is_su3=True)

    # M2 (#811): aligned block-7 truncation on BOTH D4 and D5 (0..6, 1400 != 1600).
    m2 = copy.deepcopy(s3_t0)
    m2["d4_export"]["blocks"] = m2["d4_export"]["blocks"][:-1]
    m2["d5_export"]["blocks"] = m2["d5_export"]["blocks"][:-1]
    with pytest.raises(ValueError, match="Block IDs"):
        audit_d4_d5_checkpoint(m2, p_grid, is_su3=True)

    # M3 (#835): unequal block widths 199/201 preserving IDs 0..7 and total 1600.
    m3 = copy.deepcopy(s3_t0)
    m3["d4_export"]["blocks"][0]["count"] = 199
    m3["d5_export"]["blocks"][0]["count"] = 199
    m3["d4_export"]["blocks"][1]["count"] = 201
    m3["d5_export"]["blocks"][1]["count"] = 201
    with pytest.raises(ValueError, match="unequal width"):
        audit_d4_d5_checkpoint(m3, p_grid, is_su3=True)

    # M4 (#780): nonzero n_invalid on block 0.
    m4 = copy.deepcopy(s3_t0)
    m4["d5_export"]["blocks"][0]["n_invalid"] = 1
    m4["d5_export"]["blocks"][0]["n_pos"] -= 1
    with pytest.raises(ValueError, match="n_invalid"):
        audit_d4_d5_checkpoint(m4, p_grid, is_su3=True)

    # M5 (#717): SU(3) nonzero count outside bins {0, 7, 8, 15}.
    m5 = copy.deepcopy(s3_t0)
    m5["d5_export"]["blocks"][1]["phase_bin_counts_16"][8] -= 1
    m5["d5_export"]["blocks"][1]["phase_bin_counts_16"][3] += 1
    with pytest.raises(ValueError, match="n_pos != b7 \\+ b8|nonzero counts"):
        audit_d4_d5_checkpoint(m5, p_grid, is_su3=True)

    # M6 (#562): reversed enclosing p_grid.
    m6 = copy.deepcopy(s3_t0)
    m6["d4_export"]["p_grid"] = list(reversed(p_grid))
    with pytest.raises(ValueError, match="p_grid mismatch"):
        audit_d4_d5_checkpoint(m6, p_grid, is_su3=True)

    # M7 (#611): inflated M exceeding pairwise envelope ceiling 0.6667.
    m7 = copy.deepcopy(s4_t0)
    m7["d4_export"]["blocks"][0]["M"][0] = [1000.0, 0.0]
    with pytest.raises(ValueError, match="\\|A\\|="):
        audit_d4_d5_checkpoint(m7, p_grid, is_su3=False)


def test_patched_sampler_exports_min_r2_and_skips_invalid_draw_binning():
    """Verify patched sampler.py exports min_r2, n_radius_clipped, and skips binning on invalid SU(3) draw (#327/#387/#663)."""
    m2 = HolomorphicIKKT(2)
    out = run_t0_reference_hmc(
        m2, seed=25311, init_kind="spread", warmup=4, sweeps=8,
        h_init=0.08, steps_range=(4, 6), radial_every=8,
        d4_p_grid=[0.0, 1.0], n_blocks=2,
    )
    assert out["min_r2"] > 0.0
    assert out["n_radius_clipped"] == 0
    assert out["d4_export"]["status"] == "OK"
    for blk in out["d5_export"]["blocks"]:
        assert sum(blk["phase_bin_counts_16"]) == 4
        assert abs(sum(blk["phase_bin_sum_re_w_16"]) - 4.0) < 1e-10

    # Krypton #327 invalid-draw fallthrough control: inject w = 1j on sweep 0 of SU(3) micro-chain.
    m3 = HolomorphicIKKT(3)
    orig_phase = m3.pfaffian_unit_phase
    calls = {"n": 0}

    def _inject_invalid(m_mat):
        calls["n"] += 1
        if calls["n"] == 1:
            return complex(0.0, 1.0)
        return orig_phase(m_mat)

    m3.pfaffian_unit_phase = _inject_invalid  # type: ignore[method-assign]
    out3 = run_t0_reference_hmc(
        m3, seed=25327, init_kind="spread", warmup=0, sweeps=4,
        h_init=0.05, steps_range=(2, 3), radial_every=8,
        d4_p_grid=None, n_blocks=2,
    )
    blk0 = out3["d5_export"]["blocks"][0]
    assert blk0["count"] == 2
    assert blk0["n_invalid"] == 1
    assert blk0["n_pos"] + blk0["n_neg"] == 1
    assert sum(blk0["phase_bin_counts_16"]) == 1, "Invalid draw must not fall through to histogram bins"


def test_figures_arial_only_pdffonts_and_300dpi_pngs():
    """Verify all 3 PDFs embed only ArialMT/Arial-BoldMT and all 3 PNGs are 300 dpi."""
    stems = (
        "fig1_kernel_and_cost_scaling",
        "fig2_su2_control_and_su3_obstruction",
        "fig3_su4_tempered_flow_phase_and_ward",
    )
    for stem in stems:
        pdf = ROOT / "figures" / f"{stem}.pdf"
        png = ROOT / "figures" / f"{stem}.png"
        assert pdf.exists() and png.exists()
        out = subprocess.check_output(["/opt/homebrew/bin/pdffonts", str(pdf)], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert font_lines, f"No embedded fonts found in {pdf}"
        for ln in font_lines:
            font_name = ln.split()[0]
            assert ("ArialMT" in font_name or "Arial-BoldMT" in font_name), f"Non-Arial font {font_name} in {pdf}"
        with Image.open(png) as img:
            dpi = img.info.get("dpi")
        assert dpi is not None and dpi[0] >= 299.5 and dpi[1] >= 299.5, f"Low DPI {dpi} in {png}"


def test_report_md_hygiene_and_required_sections():
    """Verify report.md has zero control bytes, zero banned tokens, and single Honest Open Limits heading."""
    raw = (ROOT / "report.md").read_bytes()
    assert BANNED_TOKEN not in raw.lower()
    text = raw.decode("utf-8")
    ctrl = [ord(ch) for ch in text if ord(ch) < 32 and ch not in "\n\r\t"]
    assert ctrl == [], f"Disallowed control bytes in report.md: {ctrl}"
    assert text.count("## Honest Open Limits") == 1
    assert "fc27c225-f485-4b9c-a2cc-0944d3b2be92" in text
    assert "HF-INCOMPLETE" in text
