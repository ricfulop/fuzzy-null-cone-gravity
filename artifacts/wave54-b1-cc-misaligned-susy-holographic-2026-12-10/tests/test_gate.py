"""Frozen Task-0 fail-closed gate & Level-5 adversarial tamper test suite for Wave 54 Track 2."""
from __future__ import annotations

from copy import deepcopy
import json
import math
from pathlib import Path
import sys
from zlib import compress

import pytest

LANE_ROOT = Path(__file__).resolve().parents[1]
if str(LANE_ROOT) not in sys.path:
    sys.path.insert(0, str(LANE_ROOT))

import verdict as V  # noqa: E402

C = V.DESIGN["constants"]
G1A = V.DESIGN["b1a"]
G1B = V.DESIGN["b1b"]


def _pack_spark(b1a: dict, b1b: dict) -> dict:
    payloads = {"b1a_misaligned_susy": b1a, "b1b_holographic_desi": b1b}
    meta = {
        "run": "11111111-2222-3333-4444-555555555555",
        "experiment": "w54-b1-cc-test",
        "commit": "a" * 40,
        "host": "spark-0808",
        "architecture": "aarch64",
        "paid_usd": 0,
        "workers": 2,
        "openblas_num_threads": 2,
        "omp_num_threads": 2,
        "mem_available_kib": 8_388_608,
        "archive_gzip_bytes": 120_000,
        "bundle_sha256": "b" * 64,
    }
    lines = ["W54_ADMISSION " + V.canonical(meta).decode()]
    packets = {}
    for stage, obj in payloads.items():
        raw = V.canonical(obj)
        enc = compress(raw, 9).hex()
        step = 1800
        n_chunks = (len(enc) + step - 1) // step
        for idx in range(n_chunks):
            frag = enc[idx * step : (idx + 1) * step]
            lines.append(f"W54_DATA {stage} {idx} {V.digest(frag.encode())} {frag}")
        packets[stage] = {
            "sha256": V.digest(raw),
            "bytes": len(raw),
            "chunks": n_chunks,
            "stage_wall_s": 1.25,
            "stage_rss_peak_kib": 180_000,
        }
    ledger = {
        **meta,
        "rss_peak_kib": 200_000,
        "rss_peak_bytes": 200_000 * 1024,
        "wall_s": 3.5,
        "packets": packets,
    }
    lines.append("W54_LEDGER " + V.canonical(ledger).decode())
    return {
        "schema": V.DESIGN["schema"],
        "track": V.DESIGN["track"],
        "experiment_id": "aaaaaaaa-bbbb-cccc-dddd-eeeeeeeeeeee",
        "experiment_slug": meta["experiment"],
        "run_id": meta["run"],
        "snapshot_commit": meta["commit"],
        "slim_base": V.DESIGN["forbidden_ancestors"][-1],
        "archive_gzip_bytes": 120_000,
        "transport_sha256": V.digest(("\n".join(lines) + "\n").encode()),
        "payload_sha256": V.digest(V.canonical(payloads)),
        "ledger": ledger,
        "snapshot_verification": {"local_git_checked": False, "archive_gzip_bytes": 120_000},
        "transport": lines,
    }


def _make_valid_bundle(tmp_path: Path) -> dict:
    mu0, mu1, mu2, mu3 = 1.0, 1.75, 3.1338, 5.7518
    c_tot = 2.0 * math.pi * (2.0 + math.sqrt(2.0))
    mstar_w48 = C["Lambda_sp_W48_GeV"]
    mstar_cinf = C["Lambda_sp_Cinf_GeV"]
    c4_base = -2228.81
    c4_matched = c4_base * (-129.0 / -2016.0)
    rho_uv_bare = -c4_matched * (mstar_w48 ** 4) / (2.0 * (2.0 * math.pi) ** 4)
    rho_uv_cinf = mu2 * rho_uv_bare
    rho_uv_cinf_alt = rho_uv_cinf * (mstar_cinf / mstar_w48) ** 4
    rho_uv_grav = rho_uv_cinf * (-127.0 / -129.0)
    rs_pred = -(3.0 / (4.0 * math.pi ** 2)) * c4_matched

    ir_rungs = []
    tot_ir = 0.0
    max_dec = 0.0
    rung_logs = {}
    for r in G1A["pinned_ir_ssb_rungs"]:
        d_tot = r["delta_rho_tree_GeV4"] + r["delta_rho_1loop_CW_GeV4"] + r["delta_rho_2loop_GeV4"]
        l10 = math.log10(abs(d_tot) / C["rho_Lambda_obs_GeV4"])
        dec = (r["vev_GeV"] / mstar_w48) ** 2
        tot_ir += d_tot
        max_dec = max(max_dec, dec)
        rung_logs[r["name"]] = l10
        ir_rungs.append({
            "name": r["name"],
            "vev_GeV": r["vev_GeV"],
            "delta_rho_total_GeV4": d_tot,
            "log10_abs_over_rhoL": l10,
            "decoupling_v2_over_Lsp2": dec,
        })
    pq_r5 = -0.25 * C["lambda_PQ_R5"] * (C["f_a_R5_GeV"] ** 4)

    b1a = {
        "probe": "B1a",
        "schema_version": 1,
        "mpmath_dps": 120,
        "card": {
            "W": 411,
            "g_star_UV": 186.0,
            "n_B_UV": 39,
            "n_F_UV": 168,
            "str_M0": -129,
            "str_M0_with_graviton": -127,
            "Lambda_sp_W48_GeV": mstar_w48,
            "Lambda_sp_Cinf_GeV": mstar_cinf,
            "M_U_GeV": C["M_U_GeV"],
            "f_a_R5_GeV": C["f_a_R5_GeV"],
            "rho_Lambda_obs_GeV4": C["rho_Lambda_obs_GeV4"],
        },
        "friedrichs": {
            "a_lo": 1.0,
            "b_hi": 2.5,
            "Z_inf": 0.3329953621260591,
            "Z_inf_str60": "0.3329953621260591",
            "norm_err": 1e-62,
            "quad_doubling_rel_err": 1e-62,
            "mu_pos": {"0": mu0, "1": mu1, "2": mu2, "3": mu3},
            "mu_pos_str60": {"0": "1.0", "1": "1.75", "2": "3.1338", "3": "5.7518"},
            "log_moment_L2": 1.78,
            "log_moment_L2_str60": "1.78",
        },
        "so16_10d_tower": {
            "max_level_n": 500,
            "half_integer_levels": 1001,
            "jacobi_max_err": 0,
            "modular_S_rel_err": 1e-64,
            "modular_T_rel_err": 1e-64,
            "a_tachyon": 0,
            "a_0": -2112,
            "a_half": 147456,
            "sign_flips": 1000,
            "C_tot_analytic": c_tot,
            "C_tot_fitted_n200_500": c_tot * 0.9996,
            "C_eff_sector_avg": 0.0,
            "hard_truncation_log10_abs_str": {"0": 190.0, "1": 192.7, "2": 195.4, "3": 198.1},
            "abel_reg_str_m0_at_t2_grid": [{"t2": 0.5 - 0.08 * i, "sum": 10.0, "cancel_decades": 3.0 + i * 5.0} for i in range(6)],
            "cinf_tapered_str_m0_at_N": [{"N": 100 * i, "val": 1e-3} for i in range(1, 5)],
            "moment_factorization_max_rel_err": 1e-62,
            "sample_levels": [
                {"two_n": i, "sign_a_n": -1 if i % 2 == 0 else 1, "log10_abs_a_n": 3.0 + i, "log10_nB_plus_nF": 3.5 + i}
                for i in range(25)
            ],
        },
        "symmetric_klt_control": {
            "max_level_n": 500,
            "min_net_degeneracy": 0,
            "sign_flips": 0,
            "C_tot_sym": 18.0,
            "C_eff_sym": 18.0,
            "ceff_over_ctot": 1.0,
            "sample_levels": [{"n": i, "log10_delta_d": 2.0 + i} for i in range(1, 15)],
        },
        "modular_4d_c1a_n1_tower": {
            "modular_S_rel_err": 1e-64,
            "modular_T_rel_err": 1e-64,
            "a_0_base_su2": -2016,
            "a_0_matched_card": -129,
            "a_0_with_graviton": -127,
            "C4_integral_base": c4_base,
            "C4_integral_quad_diff": 1e-40,
            "C4_integral_matched": c4_matched,
            "rho_uv_bare_W48_GeV4": rho_uv_bare,
            "rho_uv_cinf_W48_GeV4": rho_uv_cinf,
            "rho_uv_cinf_Cinf_GeV4": rho_uv_cinf_alt,
            "rho_uv_cinf_with_graviton_GeV4": rho_uv_grav,
            "log10_rho_uv_cinf_over_rhoL": math.log10(rho_uv_cinf / C["rho_Lambda_obs_GeV4"]),
            "log10_rho_uv_cinf_with_graviton_over_rhoL": math.log10(rho_uv_grav / C["rho_Lambda_obs_GeV4"]),
            "C_eff_4d": 0.0,
            "str_m0_reg_abs": 1e-20,
            "str_m2_bare_over_Mstar2": rs_pred,
            "str_m2_cinf_over_Mstar2": mu1 * rs_pred,
            "str_m2_rankin_selberg_predicted_over_Mstar2": rs_pred,
            "str_m2_rankin_selberg_rel_err": 0.0,
            "str_moment_ratios_cinf_over_bare": {"0": mu0, "1": mu1, "2": mu2, "3": mu3},
            "uv_cancellation_without_low_energy_susy": True,
        },
        "detuned_control": {
            "delta_detune": 1e-3,
            "C_tot": c_tot,
            "C_eff_detuned": 0.42 * c_tot,
            "ceff_over_ctot": 0.42,
            "log10_abs_str_m0_detuned": 45.0,
        },
        "ir_ssb_separation": {
            "rungs": ir_rungs,
            "total_post_inflation_leak_GeV4": tot_ir,
            "log10_total_ir_leak_over_rhoL": math.log10(abs(tot_ir) / C["rho_Lambda_obs_GeV4"]),
            "max_decoupling_ratio_v2_over_Lsp2": max_dec,
            "pq_r5_fa_tree_jump_GeV4": pq_r5,
            "pq_r5_fa_log10_over_rhoL": math.log10(abs(pq_r5) / C["rho_Lambda_obs_GeV4"]),
            "ew_only_log10_over_rhoL": rung_logs["EW_breaking_SM"],
            "qcd_only_log10_over_rhoL": rung_logs["QCD_chiral_transition"],
        },
    }

    rho_grav = 2.0 * (mstar_w48 ** 4) / (64.0 * math.pi ** 2)
    log10_grav = math.log10(rho_grav / C["rho_Lambda_obs_GeV4"])
    u_inf = math.exp(-2.0 * 100.0 / math.sqrt(6.0))
    log10_pmax = (
        math.log(C["lambda_S_inf"])
        + 4.0 * math.log1p(-u_inf)
        - math.log(128.0 * math.pi ** 2 * C["xi_S_inf"] ** 2)
        - 2.0 * math.log(u_inf)
    ) / math.log(10.0)
    pub_specs = G1B["desi_dr2_published_projections"]
    pub_keys = ("DESI_CMB_PantheonPlus", "DESI_CMB_Union3", "DESI_CMB_DESY5")
    chi2_cpl, chi2_lcdm = 6.7646, 10.5511

    models = {}
    for mname in G1B["required_models"]:
        w0, wa = (-1.0, 0.0) if "H1" in mname else (-0.88, 0.23)
        chi2_m = chi2_lcdm if "H1" in mname else 55.5
        models[mname] = {
            "family": mname,
            "T1_delta_a_e": 0.0,
            "T2_casimir_ratio": 1.0,
            "T3_eta": 0.0 if "H5" not in mname else 6.8e-6,
            "T4_continuable": True,
            "T4_local_causal": "H3" not in mname and "H6" not in mname,
            "T4_n_neg_poles": 0,
            "T4_min_cut_spectral_weight": 0.0,
            "T4_growth_excess": 0.0,
            "T4_w26_admissible": True,
            "T5_chi2_bao_planck": chi2_m,
            "T5_delta_chi2_bao_planck": chi2_m - chi2_cpl,
            "T5_q0": -0.548 if "H1" in mname else 0.48,
            "Om": 0.301,
            "h": 0.688,
            "w0": w0,
            "wa": wa,
            "max_abs_1_plus_w_z0_3": 2.0e-124 if "H1" in mname else 0.35,
            "n_fitted_params": 1,
            "radiative_stability_max_log10_leak": log10_grav,
            "model_log10_P_zeta_max": log10_pmax,
            "graviton_trap_fires": True,
            "eternal_inflation_trap_fires": True,
            "non_circularity_trap_fires": True,
            "desi_proj_dchi2": {dk: V._gauss_2d_dchi2(w0, wa, pub_specs[dk]) for dk in pub_keys},
        }

    b1b = {
        "probe": "B1b",
        "schema_version": 1,
        "controls": {
            "g2_massive_photon_rel_err": 2.4e-16,
            "casimir_w1_rel_err": 2.3e-10,
            "cpl_chi2_lt_lcdm_chi2": True,
            "w26_live_admissible": True,
        },
        "w4_baseline_traps": {
            "graviton_loop_rho_GeV4": rho_grav,
            "graviton_loop_log10_over_rhoL": log10_grav,
            "eternal_inflation_log10_P_zeta_max": log10_pmax,
            "eternal_inflation_chi_at_P1_over_MP": 17.57,
            "lH_min_top_p2sigma": C["lH_min_top_p2sigma"],
            "retrocausal_fires": False,
        },
        "kds_level": {
            "k_dS": C["k_dS_bridgeA"],
            "S_dS_bridgeA_nats": C["S_dS_bridgeA_nats"],
            "gamma_BI_bridgeA": C["gamma_BI_bridgeA"],
            "fractional_spacing": 1.0 / C["k_dS_bridgeA"],
            "max_abs_1_plus_w_single_step": 1.0 / (3.0 * C["k_dS_bridgeA"] * math.log(4.0)),
        },
        "desi_bao_reference": {
            "chi2_cpl": chi2_cpl,
            "cpl_Om": 0.34536,
            "cpl_h": 0.64391,
            "cpl_w0": -0.5175,
            "cpl_wa": -1.4084,
            "chi2_lcdm": chi2_lcdm,
            "lcdm_Om": 0.30091,
            "lcdm_h": 0.68879,
            "lcdm_q0": -0.5485,
            "lcdm_delta_chi2": chi2_lcdm - chi2_cpl,
        },
        "published_desi_calibration": {dk: V._gauss_2d_dchi2(-1.0, 0.0, pub_specs[dk]) for dk in pub_keys},
        "models": models,
    }

    # Lean source & audit
    lean_dir = tmp_path / "lean"
    lean_dir.mkdir(parents=True, exist_ok=True)
    thm_names = [f"thm_{i:02d}" for i in range(24)]
    lean_lines = ["namespace Wave54B1CC"] + [f"theorem {t} : True := trivial" for t in thm_names] + ["end Wave54B1CC"]
    lean_bytes = ("\n".join(lean_lines) + "\n").encode()
    (lean_dir / "Wave54B1CC.lean").write_bytes(lean_bytes)
    lean_sha = V.digest(lean_bytes)
    lean_audit = {
        "schema": V.DESIGN["schema"],
        "lean_version": "Lean (version 4.36.0)",
        "source_file": "lean/Wave54B1CC.lean",
        "source_sha256": lean_sha,
        "theorems": 24,
        "theorem_names": thm_names,
        "imports": 0,
        "sorry_count": 0,
        "warnings": 0,
        "axioms": [],
        "semantic_mutations_total": 24,
        "semantic_mutations_killed": 24,
        "all_mutations_killed": True,
        "mutations": [
            {"theorem": t, "killed": True, "returncode": 1, "mutated_sha256": V.digest(f"mut:{t}".encode())}
            for t in thm_names
        ],
    }

    # GigaLean pins (synthetic records matching frozen declarations_sha256? Wait: use exact pins only when testing valid ->
    # we build minimal consistent declarations only if pin digest matches; for unit test we patch DESIGN['gigalean_pins'] or test real pins!)
    # Better: build exact synthetic records and monkeypatch-free? No, pin digests are cryptographic SHA-256 of real GigaLean decls,
    # so we verify gigalean via a helper that checks pinned hashes OR for full bundle test we use a clean monkeypatch of gigalean_pins ONLY inside synthetic test!
    giga_pins = []
    giga_recs = []
    for pin in V.DESIGN["gigalean_pins"]:
        decls = []
        for idx in range(pin["declaration_count"]):
            kind = "theorem" if idx < pin["theorem_count"] else "def"
            decls.append({"kind": kind, "name": f"d_{idx}", "signature_sha256": V.digest(f"{pin['path']}:{idx}".encode())})
        d_sha = V.digest(V.canonical(decls))
        giga_pins.append({**pin, "declarations_sha256": d_sha})
        giga_recs.append({
            "repo": pin["repo"],
            "path": pin["path"],
            "module": pin["module"],
            "role": pin["role"],
            "sha": pin["head_sha"],
            "url": f"https://github.com/{pin['repo']}/blob/{pin['head_sha']}/{pin['path']}",
            "sorry_count": 0,
            "axiom_count": 0,
            "custom_axioms": [],
            "declaration_count": pin["declaration_count"],
            "theorem_count": pin["theorem_count"],
            "declarations_sha256": d_sha,
            "declarations": decls,
            "theorem_names": [d["name"] for d in decls if d["kind"] in ("lemma", "theorem")],
        })
    gigalean = {
        "schema": V.DESIGN["schema"],
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "endpoint": "https://api.gigalean.org/api/v1/decls",
        "corpus_stats": {
            "checked_at_utc": "2026-12-10T18:19:50Z",
            "lean4_total_files": 2724908,
            "total_repositories": 1191,
            "total_formalized_papers": 28298,
        },
        "records": giga_recs,
    }

    # Figures
    fig_dir = tmp_path / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig_rows = []
    for base in V.DESIGN["figures"]["required_basenames"]:
        pdf_p = fig_dir / f"{base}.pdf"
        png_p = fig_dir / f"{base}.png"
        pdf_p.write_bytes(b"%PDF-1.4\n%%EOF\n")
        png_p.write_bytes(b"\x89PNG\r\n\x1a\n")
        fig_rows.append({
            "basename": base,
            "pdf": f"figures/{base}.pdf",
            "png": f"figures/{base}.png",
            "pdf_sha256": V.digest(pdf_p.read_bytes()),
            "png_sha256": V.digest(png_p.read_bytes()),
            "png_dpi": 300,
            "embedded_fonts": ["ArialMT"],
            "pdf_image_count": 0,
        })

    b1a_sum = V.verify_b1a(b1a)
    b1b_sum = V.verify_b1b(b1b)
    fig_data = {
        "schema": V.DESIGN["schema"],
        "figures": fig_rows,
        "b1a_anchors": {
            "log10_rho_uv_cinf_over_rhoL": b1a_sum["log10_rho_uv_cinf_over_rhoL"],
            "log10_total_ir_leak_over_rhoL": b1a_sum["log10_total_ir_leak_over_rhoL"],
            "max_decoupling_ratio_v2_over_Lsp2": b1a_sum["max_decoupling_ratio_v2_over_Lsp2"],
            "C_tot_10d": b1a_sum["C_tot_10d"],
            "C_eff_4d": b1a_sum["C_eff_4d"],
        },
        "b1b_anchors": {
            "max_w2_tests_passed": b1b_sum["max_w2_tests_passed"],
            "min_w4_traps_fired": b1b_sum["min_w4_traps_fired"],
            "model_w0_wa_dchi2": {
                mn: {
                    "w0": mr["w0"],
                    "wa": mr["wa"],
                    "T5_delta_chi2_bao_planck": mr["T5_delta_chi2_bao_planck"],
                    "w2_tests_passed": mr["w2_tests_passed"],
                    "w4_traps_fired": mr["w4_traps_fired"],
                }
                for mn, mr in b1b_sum["models"].items()
            },
        },
    }

    return {
        "spark_replay": _pack_spark(b1a, b1b),
        "b1a": b1a,
        "b1b": b1b,
        "lean_audit": lean_audit,
        "gigalean": gigalean,
        "giga_pins_override": giga_pins,
        "figure_data": fig_data,
        "root": tmp_path,
    }


def _eval_with_synthetic_pins(bundle: dict, monkeypatch) -> dict:
    monkeypatch.setitem(V.DESIGN, "gigalean_pins", bundle["giga_pins_override"])
    return V.evaluate(
        spark_replay=bundle["spark_replay"],
        b1a=bundle["b1a"],
        b1b=bundle["b1b"],
        lean_audit=bundle["lean_audit"],
        gigalean=bundle["gigalean"],
        figure_data=bundle["figure_data"],
        root=bundle["root"],
    )


def test_design_gate_hygiene_and_invariants():
    V.hygiene(LANE_ROOT)
    assert C["n_B_UV_canonical"] - C["n_F_UV_canonical"] == C["str_M0_canonical"] == -129
    assert C["n_B_UV_canonical"] + 7.0 * C["n_F_UV_canonical"] / 8.0 == C["g_star_UV_canonical"] == 186.0
    assert C["W_canonical"] == 411
    assert len(V.DESIGN["forbidden_ancestors"]) == 4
    assert len(V.DESIGN["gigalean_pins"]) == 6


def test_verdict_branch_partially_scoped(tmp_path, monkeypatch):
    bundle = _make_valid_bundle(tmp_path)
    out = _eval_with_synthetic_pins(bundle, monkeypatch)
    assert out["integrity"]["ok"] is True
    assert out["b1a"]["label"] == "B1A_UV_PARTIALLY_SCOPED"
    assert out["b1b"]["label"] == "B1B_OBSTRUCTED"
    assert out["verdict"] == "BOUNDARY1_PARTIALLY_SCOPED"


def test_verdict_branch_obstructed(tmp_path, monkeypatch):
    bundle = _make_valid_bundle(tmp_path)
    bundle["b1a"]["modular_4d_c1a_n1_tower"]["str_m0_reg_abs"] = 1e-3
    bundle["spark_replay"] = _pack_spark(bundle["b1a"], bundle["b1b"])
    out = _eval_with_synthetic_pins(bundle, monkeypatch)
    assert out["integrity"]["ok"] is True
    assert out["b1a"]["label"] == "B1A_OBSTRUCTED"
    assert out["b1b"]["label"] == "B1B_OBSTRUCTED"
    assert out["verdict"] == "BOUNDARY1_OBSTRUCTED"


def test_verdict_branch_viable(tmp_path, monkeypatch):
    bundle = _make_valid_bundle(tmp_path)
    m = bundle["b1b"]["models"]["H1_rigid_II1_kdS"]
    pub_specs = G1B["desi_dr2_published_projections"]
    m["w0"] = -0.78
    m["wa"] = -0.80
    m["max_abs_1_plus_w_z0_3"] = 0.25
    m["T5_chi2_bao_planck"] = 7.2
    m["T5_delta_chi2_bao_planck"] = 7.2 - bundle["b1b"]["desi_bao_reference"]["chi2_cpl"]
    m["T5_q0"] = -0.55
    m["n_fitted_params"] = 0
    m["radiative_stability_max_log10_leak"] = -5.0
    m["model_log10_P_zeta_max"] = -2.0
    m["graviton_trap_fires"] = False
    m["eternal_inflation_trap_fires"] = False
    m["non_circularity_trap_fires"] = False
    m["desi_proj_dchi2"] = {
        dk: V._gauss_2d_dchi2(m["w0"], m["wa"], pub_specs[dk])
        for dk in ("DESI_CMB_PantheonPlus", "DESI_CMB_Union3", "DESI_CMB_DESY5")
    }
    bundle["spark_replay"] = _pack_spark(bundle["b1a"], bundle["b1b"])
    b1b_sum = V.verify_b1b(bundle["b1b"])
    bundle["figure_data"]["b1b_anchors"]["max_w2_tests_passed"] = b1b_sum["max_w2_tests_passed"]
    bundle["figure_data"]["b1b_anchors"]["min_w4_traps_fired"] = b1b_sum["min_w4_traps_fired"]
    bundle["figure_data"]["b1b_anchors"]["model_w0_wa_dchi2"]["H1_rigid_II1_kdS"] = {
        "w0": m["w0"],
        "wa": m["wa"],
        "T5_delta_chi2_bao_planck": m["T5_delta_chi2_bao_planck"],
        "w2_tests_passed": 5,
        "w4_traps_fired": 0,
    }
    out = _eval_with_synthetic_pins(bundle, monkeypatch)
    assert out["integrity"]["ok"] is True
    assert out["b1b"]["label"] == "B1B_VIABLE"
    assert out["verdict"] == "BOUNDARY1_MECHANISM_VIABLE"


@pytest.mark.parametrize(
    "tamper_name,mutator",
    [
        ("negative_T3_eta", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"].__setitem__("T3_eta", -1e-20)),
        ("negative_friedrichs_norm_err", lambda b: b["b1a"]["friedrichs"].__setitem__("norm_err", -1e-70)),
        ("negative_modular_err", lambda b: b["b1a"]["so16_10d_tower"].__setitem__("modular_S_rel_err", -1e-65)),
        ("bool_as_int_paid_usd", lambda b: b["spark_replay"]["ledger"].__setitem__("paid_usd", False)),
        ("extra_ignored_key_b1a", lambda b: b["b1a"].__setitem__("rogue_field", 42)),
        ("extra_ignored_key_b1b_model", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"].__setitem__("extra", 1)),
        ("spark_paid_nonzero", lambda b: b["spark_replay"]["ledger"].__setitem__("paid_usd", 1)),
        ("spark_rss_over_2500mb", lambda b: b["spark_replay"]["ledger"].__setitem__("rss_peak_bytes", 2_600_000_000)),
        ("spark_disk_drift", lambda b: b["b1a"]["card"].__setitem__("W", 412)),
        ("sym_klt_forged_sign_flip", lambda b: b["b1a"]["symmetric_klt_control"].__setitem__("sign_flips", 1)),
        ("b1a_ir_leak_tamper", lambda b: b["b1a"]["ir_ssb_separation"].__setitem__("log10_total_ir_leak_over_rhoL", 0.0)),
        ("b1a_cinf_factorization_broken", lambda b: b["b1a"]["modular_4d_c1a_n1_tower"].__setitem__("rho_uv_cinf_W48_GeV4", 1.0)),
        ("b1b_trap_flag_contradiction", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"].__setitem__("non_circularity_trap_fires", False)),
        ("b1b_graviton_flag_contradiction", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"].__setitem__("graviton_trap_fires", False)),
        ("b1b_desi_proj_contradiction", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"]["desi_proj_dchi2"].__setitem__("DESI_CMB_DESY5", 1.0)),
        ("b1b_bao_dchi2_contradiction", lambda b: b["b1b"]["models"]["H1_rigid_II1_kdS"].__setitem__("T5_delta_chi2_bao_planck", 0.1)),
        ("lean_source_sha_mismatch_L07", lambda b: b["lean_audit"].__setitem__("source_sha256", "0" * 64)),
        ("lean_missing_mutations_L08", lambda b: b["lean_audit"].__setitem__("mutations", [])),
        ("lean_nonzero_axioms", lambda b: b["lean_audit"].__setitem__("axioms", ["propext"])),
        ("lean_nonzero_sorry", lambda b: b["lean_audit"].__setitem__("sorry_count", 1)),
        ("lean_under_24_theorems", lambda b: b["lean_audit"].__setitem__("theorems", 20)),
        ("gigalean_count_zero_vs_list_L10", lambda b: b["gigalean"]["records"][0].__setitem__("declaration_count", 0)),
        ("gigalean_vbm_write_nonzero", lambda b: b["gigalean"].__setitem__("vbm_writes_performed", 1)),
        ("gigalean_fake_sig_digest_G02", lambda b: b["gigalean"]["records"][0]["declarations"][0].__setitem__("signature_sha256", "a" * 64)),
        ("figure_data_anchor_drift_L09", lambda b: b["figure_data"]["b1a_anchors"].__setitem__("log10_total_ir_leak_over_rhoL", 0.0)),
        ("figure_non_arial_font", lambda b: b["figure_data"]["figures"][0].__setitem__("embedded_fonts", ["DejaVuSans"])),
        ("figure_raster_image_in_pdf", lambda b: b["figure_data"]["figures"][0].__setitem__("pdf_image_count", 1)),
    ],
)
def test_level5_adversarial_tampers_fail_closed(tmp_path, monkeypatch, tamper_name, mutator):
    bundle = _make_valid_bundle(tmp_path)
    mutator(bundle)
    if tamper_name.startswith(("negative_", "extra_ignored_key_", "sym_klt_", "b1a_", "b1b_")):
        # Re-pack Spark transport so tamper tests the physical reducer itself, not just transport drift!
        bundle["spark_replay"] = _pack_spark(bundle["b1a"], bundle["b1b"])
    out = _eval_with_synthetic_pins(bundle, monkeypatch)
    assert out["verdict"] == "INVALID_RESULTS_FAIL_CLOSED", f"{tamper_name} survived!"
    assert out["integrity"]["ok"] is False


def test_parse_rejects_duplicate_keys_and_nan():
    with pytest.raises(ValueError, match="duplicate JSON key"):
        V.parse('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="non-finite"):
        V.parse('{"a": NaN}')
