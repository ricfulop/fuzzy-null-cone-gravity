#!/usr/bin/env python3
"""Independent cross-lab audit script for Probes P1, P2, and P3 (Wave 25 X-D1).

Writes zero imports from exploratory/wave25_D_su5_readiness/. Reads the raw
24I inputs directly, verifies git provenance/hygiene of 3adea8e -> d959b63,
recomputes all N=2..5 scaling & pilot/production tables from scratch, and
computes statistical/physics stress envelopes (sd_max = sqrt(1-phi5^2),
propagated 24I phase SE, HMC step-size scaling).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
TARGET_DIR = REPO_ROOT / "exploratory" / "wave25_D_su5_readiness"
BANNED = "".join(map(chr, (111, 114, 120)))


def strict_parse_const(val: str) -> None:
    raise ValueError(f"Non-RFC-8259 constant: {val}")


def load_strict(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=strict_parse_const)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_out(*args: str) -> tuple[int, bytes]:
    res = subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True, check=False)
    return res.returncode, res.stdout


def git_show_bytes(rev: str, rel: str) -> bytes:
    rc, out = git_out("show", f"{rev}:{rel}")
    if rc != 0:
        raise RuntimeError(f"git show {rev}:{rel} failed")
    return out


def run_p1_provenance_and_hygiene(gate: dict) -> dict:
    t_info = gate["target"]
    g_rev = t_info["gate_commit"]
    f_rev = t_info["final_commit"]
    base_rev = gate["git"]["base_commit"]

    # 1. Quarantine checks on base, gate, and final commits
    quarantine_ok = {}
    for label, rev in [("audit_base", base_rev), ("target_gate", g_rev), ("target_final", f_rev)]:
        clean = True
        for q in gate["git"]["quarantined_commits_excluded"]:
            rc, _ = git_out("merge-base", "--is-ancestor", q, rev)
            if rc == 0:
                clean = False
        quarantine_ok[label] = clean

    # 2. Gate immutability 3adea8e -> d959b63
    gate_blob_at_freeze = git_show_bytes(g_rev, f"{t_info['folder']}/design_gate.json")
    gate_blob_at_final = git_show_bytes(f_rev, f"{t_info['folder']}/design_gate.json")
    sha_freeze = sha256_bytes(gate_blob_at_freeze)
    sha_final = sha256_bytes(gate_blob_at_final)
    gate_immutable = (
        sha_freeze == sha_final == t_info["design_gate_sha256"]
    )

    # Confirm no results.json or wave25_handoff.json existed at freeze commit
    rc_res, _ = git_out("cat-file", "-e", f"{g_rev}:{t_info['folder']}/results.json")
    rc_ho, _ = git_out("cat-file", "-e", f"{g_rev}:{t_info['folder']}/wave25_handoff.json")
    no_results_at_freeze = (rc_res != 0) and (rc_ho != 0)

    # 3. Verify 6/6 raw 24I input SHA-256 digests
    input_root = Path(gate["pinned_24i_inputs"]["root"])
    input_checks = {}
    for fname, expected in gate["pinned_24i_inputs"]["files"].items():
        actual = sha256_file(input_root / fname)
        input_checks[fname] = {"expected": expected, "actual": actual, "match": actual == expected}

    # 4. Target file hygiene at d959b63 (RFC-8259, banned token, control bytes)
    rc_ls, ls_out = git_out("ls-tree", "-r", "--name-only", f_rev, t_info["folder"])
    assert rc_ls == 0
    target_files = [ln for ln in ls_out.decode("utf-8").splitlines() if ln.strip()]
    banned_hits = []
    control_byte_hits = []
    bad_json = []
    target_payloads: dict[str, bytes] = {}
    for rel in target_files:
        raw = git_show_bytes(f_rev, rel)
        target_payloads[rel] = raw
        if BANNED.encode() in raw.lower():
            banned_hits.append(rel)
        for idx, b in enumerate(raw):
            if (b < 0x20 and b not in (9, 10, 13)) or b == 0x7F:
                control_byte_hits.append(f"{rel}:byte@{idx}=0x{b:02x}")
                break
        if rel.endswith(".json"):
            try:
                json.loads(raw.decode("utf-8"), parse_constant=strict_parse_const)
            except Exception as exc:
                bad_json.append(f"{rel}: {exc}")

    # 5. Replay target pytest suite cleanly in isolated temp directory (0 writes to target)
    with tempfile.TemporaryDirectory(prefix="xd1_replay_") as tmpdir:
        tmp_path = Path(tmpdir) / "wave25_D_su5_readiness"
        tmp_path.mkdir(parents=True)
        for rel, raw in target_payloads.items():
            sub = Path(rel).relative_to(t_info["folder"])
            dst = tmp_path / sub
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(raw)
        env = dict(os.environ)
        env.update(
            {
                "OMP_NUM_THREADS": "2",
                "OPENBLAS_NUM_THREADS": "2",
                "MKL_NUM_THREADS": "2",
                "PYTHONDONTWRITEBYTECODE": "1",
            }
        )
        pt = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pytest_ok = pt.returncode == 0
        import re as _re
        raw_last = (pt.stdout + "\n" + pt.stderr).strip().splitlines()[-1] if (pt.stdout or pt.stderr) else ""
        pytest_summary = _re.sub(r"\s+in\s+[0-9.]+s\b", "", raw_last).strip("= ")

    # 6. Erratum 51 / Erratum 33 audit on target verdict structure
    dg_target = json.loads(gate_blob_at_final.decode("utf-8"))
    test_src = target_payloads[f"{t_info['folder']}/test_su5_readiness.py"].decode("utf-8")
    has_separate_verdict_py = f"{t_info['folder']}/verdict.py" in target_payloads
    has_overall_grade_flip_test = "pilot_overall" in test_src and ("READY" in test_src or "NOT-READY" in test_src)
    # Check prose ambiguity in 3adea8e design_gate.json decision_rules.pilot_overall
    prose_ready_vs_cond = dg_target["decision_rules"]["pilot_overall"]
    ambiguity_detected = (
        "under the central cost law for the measured SU(4) mixing AND under the dense cubic cost law for the measured SU(4) mixing"
        in prose_ready_vs_cond
        and "stress" not in prose_ready_vs_cond
        and "SU(3)" not in prose_ready_vs_cond
    )

    all_inputs_ok = all(v["match"] for v in input_checks.values())
    hard_pass = (
        all(quarantine_ok.values())
        and gate_immutable
        and no_results_at_freeze
        and all_inputs_ok
        and not banned_hits
        and not control_byte_hits
        and not bad_json
        and pytest_ok
    )
    if not hard_pass:
        grade = "FAIL"
    elif ambiguity_detected or not has_separate_verdict_py or not has_overall_grade_flip_test:
        grade = "AMENDED"
    else:
        grade = "VERIFIED_PASS"

    return {
        "grade": grade,
        "quarantine_clean": quarantine_ok,
        "gate_immutable": gate_immutable,
        "no_results_at_freeze": no_results_at_freeze,
        "input_sha256_checks": input_checks,
        "target_file_count": len(target_files),
        "banned_hits": banned_hits,
        "control_byte_hits": control_byte_hits,
        "bad_json": bad_json,
        "target_pytest_pass": pytest_ok,
        "target_pytest_summary": pytest_summary,
        "erratum51_findings": {
            "has_separate_verdict_py": has_separate_verdict_py,
            "has_overall_grade_flip_test": has_overall_grade_flip_test,
            "design_gate_pilot_overall_prose_omits_stress_and_su3": ambiguity_detected,
        },
    }


def independent_recompute_24i(gate: dict) -> dict:
    """Compute every number in d959b63 results.json independently from raw 24I files."""
    root = Path(gate["pinned_24i_inputs"]["root"])
    dg24 = load_strict(root / "design_gate.json")
    cal = load_strict(root / "calibration.json")
    su4_all = load_strict(root / "su4.json")["chains"]
    res24 = load_strict(root / "results.json")
    su2, su3 = cal["su2"], cal["su3"]
    su4s, su4c = su4_all["su4_spread"], su4_all["su4_commuting"]

    sweep_costs = {
        "su2": su2["cpu_seconds"] / dg24["chains"]["su2"]["target"],
        "su3": su3["cpu_seconds"] / dg24["chains"]["su3"]["target"],
        "su4_spread": su4s["cpu_seconds"] / dg24["chains"]["su4_spread"]["target"],
        "su4_commuting": su4c["cpu_seconds"] / dg24["chains"]["su4_commuting"]["target"],
    }
    dims = {n: 16 * (n * n - 1) for n in (2, 3, 4, 5)}
    q23 = math.log(sweep_costs["su3"] / sweep_costs["su2"]) / math.log(dims[3] / dims[2])
    q34s = math.log(sweep_costs["su4_spread"] / sweep_costs["su3"]) / math.log(dims[4] / dims[3])
    q34c = math.log(sweep_costs["su4_commuting"] / sweep_costs["su3"]) / math.log(dims[4] / dims[3])

    ratio_d = dims[5] / dims[4]
    c5 = {
        "D_law_q23": sweep_costs["su4_spread"] * (ratio_d ** q23),
        "D_law_q34_commuting": sweep_costs["su4_spread"] * (ratio_d ** q34c),
        "D_law_q34_spread_central": sweep_costs["su4_spread"] * (ratio_d ** q34s),
        "D_law_dense_cubic": sweep_costs["su4_spread"] * (ratio_d ** 3),
        "N_law_planning_cubic": sweep_costs["su4_spread"] * ((5.0 / 4.0) ** 3),
    }

    phi3 = su3["nominal"]["phase"][0]
    phi4s = su4s["nominal"]["phase"][0]
    phi4c = su4c["nominal"]["phase"][0]

    def extrap_phi5(p3: float, p4: float) -> tuple[float, float]:
        # Law A: log(phi) linear in d = N^2 - 1 (d3=8, d4=15, d5=24)
        law_a = math.exp(math.log(p4) + (math.log(p4) - math.log(p3)) * (24 - 15) / (15 - 8))
        # Law B: log(phi) linear in N (3 -> 4 -> 5)
        law_b = p4 * (p4 / p3)
        return law_a, law_b

    a_s, b_s = extrap_phi5(phi3, phi4s)
    a_c, b_c = extrap_phi5(phi3, phi4c)
    phi5_min, phi5_max = min(a_s, b_s), max(a_s, b_s)

    tau_su4s = max(su4s["tau"].values())
    tau_su3 = max(su3["tau"].values())
    tau_phase_su4s = su4s["tau"]["phase_real"]
    tau_phase_su3 = su3["tau"]["phase_real"]
    sd_su4s = su4s["nominal"]["phase_se"] * math.sqrt(su4s["measurements"] / (2.0 * tau_phase_su4s))
    sd_su3 = su3["nominal"]["phase_se"] * math.sqrt(su3["measurements"] / (2.0 * tau_phase_su3))
    sd_cons = max(sd_su4s, sd_su3)

    tau_scenarios = {
        "measured_su4_spread": tau_su4s,
        "stress_20": 20.0,
        "measured_su3": tau_su3,
    }
    burn = 600

    def blk(t: float) -> int:
        return max(50, math.ceil(20.0 * t))

    def snr_val(phi: float, n_post: int, t: float, sd: float) -> float:
        return 0.0 if n_post <= 0 else phi * math.sqrt(n_post / (2.0 * t)) / sd

    def grade_row(n_post: int, t: float, s: float) -> str:
        if n_post < 8 * blk(t):
            return "BLOCKED-MIXING"
        if s < 2.0:
            return "NO-GO-SNR"
        if s < 5.0:
            return "MARGINAL"
        return "QUALIFIES"

    pilot_rows = []
    for cname, cv in c5.items():
        for tname, tv in tau_scenarios.items():
            sw = int(math.floor(1200.0 / cv))
            npb = sw - burn
            sv = snr_val(phi5_min, npb, tv, sd_cons)
            pilot_rows.append(
                {
                    "cost_law": cname,
                    "tau_scenario": tname,
                    "c5_s_per_sweep": cv,
                    "sweeps_per_chunk": sw,
                    "n_post_burn": npb,
                    "block_size": blk(tv),
                    "snr": sv,
                    "verdict": grade_row(npb, tv, sv),
                }
            )

    prod_sw = int(math.floor(86400.0 / c5["D_law_dense_cubic"]))
    prod_npb = prod_sw - burn
    prod_rows = []
    for tname, tv in tau_scenarios.items():
        sv = snr_val(phi5_min, prod_npb, tv, sd_cons)
        prod_rows.append(
            {
                "tau_scenario": tname,
                "n_post_burn": prod_npb,
                "snr": sv,
                "verdict": grade_row(prod_npb, tv, sv),
            }
        )

    def max_tau_q(n_post: int) -> float | None:
        return None if (n_post // 8) < 50 else (n_post // 8) / 20.0

    boundaries = {}
    for cname in ("D_law_q34_spread_central", "D_law_dense_cubic"):
        npb = int(math.floor(1200.0 / c5[cname])) - burn
        boundaries[cname] = {
            "n_post_burn_7_15": npb,
            "tau_star_qualify": max_tau_q(npb),
            "tau_star_snr5": npb * phi5_min**2 / (50.0 * sd_cons**2),
        }

    alternatives = {}
    for label, secs, mult in [("pilot_14_30_setting", 1200.0, 2.0), ("pilot_single_setting_40min", 2400.0, 1.0)]:
        alternatives[label] = {}
        for cname in ("D_law_q34_spread_central", "D_law_dense_cubic"):
            cv = c5[cname] * mult
            npb = int(math.floor(secs / cv)) - burn
            alternatives[label][cname] = {
                "c_s_per_sweep": cv,
                "n_post_burn": npb,
                "tau_star_qualify": max_tau_q(npb),
                "tau_star_snr5": npb * phi5_min**2 / (50.0 * sd_cons**2),
            }

    # Compare against target d959b63 results.json
    target_res = json.loads(
        git_show_bytes(gate["target"]["final_commit"], f"{gate['target']['folder']}/results.json").decode("utf-8"),
        parse_constant=strict_parse_const,
    )
    max_rel = 0.0
    mismatches = []

    def cmp(label: str, a: float | None, b: float | None) -> None:
        nonlocal max_rel
        if a is None or b is None:
            if a != b:
                mismatches.append(f"{label}: {a} != {b}")
            return
        rel = abs(a - b) / max(1e-30, abs(b))
        max_rel = max(max_rel, rel)
        if rel > gate["probes"]["P2_independent_ladder_recompute"]["tolerance_rel"]:
            mismatches.append(f"{label}: {a} vs {b} (rel {rel})")

    for k, v in sweep_costs.items():
        cmp(f"cost.{k}", v, target_res["per_sweep_cost_s"][k])
    cmp("q_23", q23, target_res["exponents"]["q_23"])
    cmp("q_34_spread", q34s, target_res["exponents"]["q_34_spread"])
    cmp("q_34_commuting", q34c, target_res["exponents"]["q_34_commuting"])
    for k, v in c5.items():
        cmp(f"c5.{k}", v, target_res["c5_s_per_sweep"][k])
    cmp("phi5_min", phi5_min, target_res["phi"]["phi5_min_spread"])
    cmp("phi5_max", phi5_max, target_res["phi"]["phi5_max_spread"])
    cmp("sd_su4_spread", sd_su4s, target_res["sd"]["sd_su4_spread"])
    cmp("sd_su3", sd_su3, target_res["sd"]["sd_su3"])

    for r_own, r_tgt in zip(pilot_rows, target_res["pilot_rows_7_15"]):
        assert (r_own["cost_law"], r_own["tau_scenario"]) == (r_tgt["cost_law"], r_tgt["tau_scenario"])
        if r_own["verdict"] != r_tgt["verdict"]:
            mismatches.append(f"pilot_row {r_own['cost_law']}/{r_own['tau_scenario']} verdict mismatch")
        cmp(f"pilot.{r_own['cost_law']}.{r_own['tau_scenario']}.snr", r_own["snr"], r_tgt["snr_min_phi_sd_conservative"])
    for r_own, r_tgt in zip(prod_rows, target_res["production_rows"]):
        assert r_own["tau_scenario"] == r_tgt["tau_scenario"]
        if r_own["verdict"] != r_tgt["verdict"]:
            mismatches.append(f"prod_row {r_own['tau_scenario']} verdict mismatch")
        cmp(f"prod.{r_own['tau_scenario']}.snr", r_own["snr"], r_tgt["snr_min_phi_sd_conservative"])
    for cname in ("D_law_q34_spread_central", "D_law_dense_cubic"):
        for fld in ("n_post_burn_7_15", "tau_star_qualify", "tau_star_snr5"):
            cmp(f"boundaries.{cname}.{fld}", boundaries[cname][fld], target_res["boundaries"][cname][fld])
        for alt_k in ("pilot_14_30_setting", "pilot_single_setting_40min"):
            for fld in ("c_s_per_sweep", "n_post_burn", "tau_star_qualify", "tau_star_snr5"):
                cmp(f"alt.{alt_k}.{cname}.{fld}", alternatives[alt_k][cname][fld], target_res["alternatives"][alt_k][cname][fld])

    grade = "VERIFIED_PASS" if not mismatches else "FAIL"
    return {
        "grade": grade,
        "upstream_24i_status": res24["verdict"] + " (UNAUDITED pending X24I)",
        "max_rel_diff": max_rel,
        "mismatches": mismatches,
        "sweep_costs_s": sweep_costs,
        "exponents": {"q23": q23, "q34_spread": q34s, "q34_commuting": q34c},
        "c5_s_per_sweep": c5,
        "phi5": {"law_A_spread": a_s, "law_B_spread": b_s, "law_A_commuting": a_c, "law_B_commuting": b_c},
        "sd": {"sd_su4_spread": sd_su4s, "sd_su3_nominal": sd_su3, "sd_conservative": sd_cons},
        "boundaries": boundaries,
        "alternatives": alternatives,
        "pilot_rows_7_15": pilot_rows,
        "production_rows": prod_rows,
        "raw_24i_stats": {
            "su3_used": su3["nominal"]["used"],
            "su3_measurements": su3["measurements"],
            "su3_double_se": su3["double"]["phase_se"],
            "su3_double_blocks": su3["double"]["count"],
            "su4s_double_se": su4s["double"]["phase_se"],
        },
    }


def run_p3_stress_and_variance(p2: dict, gate: dict) -> dict:
    """Test variance bounds, propagated 24I phase SEs, SU(3) used-rows vs target-rows, and HMC scaling."""
    root = Path(gate["pinned_24i_inputs"]["root"])
    cal = load_strict(root / "calibration.json")
    su4s = load_strict(root / "su4.json")["chains"]["su4_spread"]
    su3 = cal["su3"]

    phi3 = su3["nominal"]["phase"][0]
    phi4 = su4s["nominal"]["phase"][0]
    se3_double = su3["double"]["phase_se"]  # 0.039972 (13 blocks, conservative vs nominal 0.033034)
    se4_nom = su4s["nominal"]["phase_se"]   # 0.016733

    phi5_min = p2["phi5"]["law_A_spread"]  # 0.392013
    sd_assumed = p2["sd"]["sd_conservative"]  # 0.75101
    sd_real_max = math.sqrt(1.0 - phi5_min**2)  # 0.91996 (24I stats.py line 124 formula)
    sd_circle = 1.0 / math.sqrt(2.0)  # 0.707107
    sd_su3_exact_bernoulli = math.sqrt(1.0 - phi3**2)
    sd_su3_used_double = se3_double * math.sqrt(su3["nominal"]["used"] / (2.0 * su3["tau"]["phase_real"]))

    tau4 = max(su4s["tau"].values())
    c5_central = p2["c5_s_per_sweep"]["D_law_q34_spread_central"]
    c5_dense = p2["c5_s_per_sweep"]["D_law_dense_cubic"]

    def snr(phi: float, n_post: int, tau: float, sd: float) -> float:
        return phi * math.sqrt(n_post / (2.0 * tau)) / sd

    n20_central = int(math.floor(1200.0 / c5_central)) - 600  # 1895
    n20_dense = int(math.floor(1200.0 / c5_dense)) - 600      # 1326
    n40_central = int(math.floor(2400.0 / c5_central)) - 600  # 4391
    n40_dense = int(math.floor(2400.0 / c5_dense)) - 600      # 3253
    nprod_dense = int(math.floor(86400.0 / c5_dense)) - 600   # 138132

    snr_20_dense_assumed = snr(phi5_min, n20_dense, tau4, sd_assumed)
    snr_20_dense_sdmax = snr(phi5_min, n20_dense, tau4, sd_real_max)
    tau_star_snr5_20_dense_sdmax = n20_dense * phi5_min**2 / (50.0 * sd_real_max**2)

    snr_20_central_sdmax = snr(phi5_min, n20_central, tau4, sd_real_max)
    tau_star_snr5_20_central_sdmax = n20_central * phi5_min**2 / (50.0 * sd_real_max**2)

    snr_40_central_sdmax = snr(phi5_min, n40_central, tau4, sd_real_max)
    snr_40_dense_sdmax = snr(phi5_min, n40_dense, tau4, sd_real_max)
    tau_star_snr5_40_dense_sdmax = n40_dense * phi5_min**2 / (50.0 * sd_real_max**2)
    snr_prod_su3_sdmax = snr(phi5_min, nprod_dense, max(su3["tau"].values()), sd_real_max)

    # Propagate 24I phase SE uncertainties (-1 sigma and -2 sigma corner) into phi5 Law A
    def law_a(p3: float, p4: float) -> float:
        return math.exp(math.log(p4) + (math.log(p4) - math.log(p3)) * 9.0 / 7.0)

    phi5_1se_adversarial = law_a(phi3 + se3_double, phi4 - se4_nom)
    phi5_2se_adversarial = law_a(phi3 + 2.0 * se3_double, phi4 - 2.0 * se4_nom)
    snr_40_dense_1se_sdmax = snr(
        phi5_1se_adversarial,
        n40_dense,
        tau4,
        math.sqrt(1.0 - phi5_1se_adversarial**2),
    )

    # HMC step-size scaling factor from N=4 (D=240, h=0.055) to N=5 (D=384)
    h4_ref = 0.055
    h5_scaled = h4_ref * ((240.0 / 384.0) ** 0.25)
    h5_24i_next_step = 0.048
    traj_ratio_if_7_15 = h5_24i_next_step / h4_ref

    # Notice dense 20-min chunk flips from QUALIFIES (5.58) to MARGINAL (4.55 < 5) under 24I's own sqrt(1-phi5^2)!
    flips_20min_pilot_overall = snr_20_dense_assumed >= 5.0 and snr_20_dense_sdmax < 5.0
    grade = "AMENDED" if flips_20min_pilot_overall else "VERIFIED_PASS"

    return {
        "grade": grade,
        "flips_20min_dense_to_marginal_under_sdmax": flips_20min_pilot_overall,
        "variance_models": {
            "sd_assumed_by_d959b63": sd_assumed,
            "sd_real_worst_case_sqrt_1_minus_phi5sq": sd_real_max,
            "sd_uniform_circle_1_over_sqrt2": sd_circle,
            "sd_su3_exact_bernoulli": sd_su3_exact_bernoulli,
            "sd_su3_used_double_se": sd_su3_used_double,
        },
        "pilot_20min_under_sdmax": {
            "central_7_15_snr": snr_20_central_sdmax,
            "central_7_15_tau_star_snr5": tau_star_snr5_20_central_sdmax,
            "dense_7_15_snr_assumed_sd": snr_20_dense_assumed,
            "dense_7_15_snr_sdmax": snr_20_dense_sdmax,
            "dense_7_15_tau_star_snr5_sdmax": tau_star_snr5_20_dense_sdmax,
            "dense_7_15_verdict_sdmax": "MARGINAL" if snr_20_dense_sdmax < 5.0 else "QUALIFIES",
        },
        "pilot_40min_single_setting_under_sdmax": {
            "central_7_15_snr": snr_40_central_sdmax,
            "dense_7_15_snr": snr_40_dense_sdmax,
            "dense_7_15_tau_star_snr5": tau_star_snr5_40_dense_sdmax,
            "dense_7_15_verdict_sdmax": "QUALIFIES" if snr_40_dense_sdmax >= 5.0 else "MARGINAL",
        },
        "production_24h_worst_tau_sdmax_snr": snr_prod_su3_sdmax,
        "phi5_se_propagation": {
            "phi5_1se_adversarial": phi5_1se_adversarial,
            "phi5_2se_adversarial": phi5_2se_adversarial,
            "snr_40min_dense_1se_sdmax": snr_40_dense_1se_sdmax,
        },
        "hmc_step_size_scaling": {
            "D4_to_D5_quarter_power": (384.0 / 240.0) ** 0.25,
            "h5_quarter_power_scaled": h5_scaled,
            "h5_24i_next_step": h5_24i_next_step,
            "trajectory_length_ratio_fixed_steps": traj_ratio_if_7_15,
        },
        "downstream_bedd0ae_note": (
            "bedd0ae (SU(5) pilot gate) defines tau_max over 4 observables (phase_real, phase_imag, S_B, R) "
            "vs 24I's 27 observables (which included influence_* and lambda1..10). At SU(4)_spread, tau(4-obs)=5.81 "
            "matches tau(27-obs)=5.81, whereas at SU(3) tau_max=32.64 was phase_real; dropping lambda/influence "
            "taus can under-detect slow eigenvalue/shape modes if SU(5) eigenvalues mix slower than phase_real."
        ),
    }


def main() -> None:
    gate = load_strict(HERE / "design_gate.json")
    p1 = run_p1_provenance_and_hygiene(gate)
    p2 = independent_recompute_24i(gate)
    p3 = run_p3_stress_and_variance(p2, gate)
    out = {"P1": p1, "P2": p2, "P3": p3}
    res_dir = HERE / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    (res_dir / "audit_p1_p3.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "P1": p1["grade"],
                "P2": p2["grade"],
                "P2_max_rel_diff": p2["max_rel_diff"],
                "P3": p3["grade"],
                "snr_20_dense_sdmax": p3["pilot_20min_under_sdmax"]["dense_7_15_snr_sdmax"],
                "snr_40_dense_sdmax": p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_snr"],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
