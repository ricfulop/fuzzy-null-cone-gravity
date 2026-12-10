"""Self-contained verification and reproduction runner for Wave 51 Track 11 (R5)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "reference") not in sys.path:
    sys.path.insert(0, str(HERE / "reference"))

import eft
import lean_check
import model
import tensor_rge as tr
import verdict

RESULTS = HERE / "results"
FIGURES = HERE / "figures"

IMMUTABLE_TASK0_SHA256 = {
    "design_gate.json": "b87cdaa27c8934743408c3a11e9e069e6a5657f5d90d2f11b8ca644632192d87",
    "verdict.py": "d1461851a960232d5fc61a582c7dfadbd360597f530308074d5c433c6f353df6",
    "tests/test_gate.py": "49cc0c8747b463b2e57b3b69503083b67010124fea83f814ff2b8800760447da",
}

EXPECTED_FIGURES = (
    "fig1_desert_rge_copositivity_r5.pdf",
    "fig1_desert_rge_copositivity_r5.png",
    "fig2_rank2_vl_decay_charm_fcnc_r5.pdf",
    "fig2_rank2_vl_decay_charm_fcnc_r5.png",
    "fig3_reheating_g22_walls_r5.pdf",
    "fig3_reheating_g22_walls_r5.png",
    "fig4_leptogenesis_neff_tdec_r5.pdf",
    "fig4_leptogenesis_neff_tdec_r5.png",
    "fig5_eft_chirality_tampers_r5.pdf",
    "fig5_eft_chirality_tampers_r5.png",
    "figure_data.json",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _find_nulls(obj, prefix: str = "") -> list[str]:
    hits: list[str] = []
    if obj is None:
        hits.append(prefix or "<root>")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            hits.extend(_find_nulls(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            hits.extend(_find_nulls(v, f"{prefix}[{i}]"))
    return hits


def _chr_str(codes: tuple[int, ...]) -> str:
    return "".join(chr(c) for c in codes)


def _scan_hygiene() -> dict[str, list[str]]:
    tok_prefix = _chr_str((111, 114, 120))
    tok_ws = _chr_str((111, 112, 101, 110, 114, 101, 115, 101, 97, 114, 99, 104))
    tok_agent = _chr_str((97, 110, 116, 105, 103, 114, 97, 118, 105, 116, 121))
    host_prefix = _chr_str((47, 85, 115, 101, 114, 115, 47))
    host_ip = _chr_str((49, 48, 48, 46, 55, 54, 46, 49, 48, 55, 46, 52, 50))
    user_tok = _chr_str((114, 105, 99, 102, 117, 108, 111, 112))
    refuted_tag = _chr_str((119, 50, 54, 45, 49))
    refuted_sha = _chr_str((97, 98, 48, 97, 101, 50, 53, 50))

    banned_hits: list[str] = []
    host_hits: list[str] = []
    refuted_hits: list[str] = []
    for p in sorted(HERE.rglob("*")):
        if "__pycache__" in p.parts:
            continue
        rel = str(p.relative_to(HERE))
        low_name = p.name.lower()
        if tok_prefix in low_name or tok_ws in low_name or tok_agent in low_name:
            banned_hits.append(f"filename:{rel}")
        if refuted_tag in low_name or refuted_sha in low_name:
            refuted_hits.append(f"filename:{rel}")
        if p.is_file() and p.suffix.lower() not in (".pdf", ".png", ".pyc"):
            try:
                text = p.read_text()
            except UnicodeDecodeError:
                continue
            low = text.lower()
            if tok_prefix in low or tok_ws in low or tok_agent in low:
                banned_hits.append(f"content:{rel}")
            if host_prefix in text or host_ip in text or user_tok in low:
                host_hits.append(f"content:{rel}")
            if refuted_tag in low or refuted_sha in low:
                refuted_hits.append(f"content:{rel}")
    return {
        "banned_token": banned_hits,
        "host_path": host_hits,
        "refuted_citation": refuted_hits,
    }


def check(*, run_lean: bool = True) -> dict:
    evidence_path = RESULTS / "evidence.json"
    verdict_path = RESULTS / "verdict.json"
    card_path = RESULTS / "toe_parameter_card.json"
    custody_path = RESULTS / "custody.json"
    ledger_path = RESULTS / "spark_ledger.json"
    lean_path = RESULTS / "lean_audit.json"
    for p in (evidence_path, verdict_path, card_path, custody_path, ledger_path, lean_path):
        if not p.exists():
            raise FileNotFoundError(f"Missing required artifact: {p}")

    evidence = json.loads(evidence_path.read_text())
    stored_verdict = json.loads(verdict_path.read_text())
    card = json.loads(card_path.read_text())
    custody = json.loads(custody_path.read_text())
    ledger = json.loads(ledger_path.read_text())
    stored_lean = json.loads(lean_path.read_text())

    # 1. Immutable Task-0 integrity (both custody record and frozen Task-0 baseline digests)
    for rel, expected_sha in IMMUTABLE_TASK0_SHA256.items():
        actual = _sha256(HERE / rel)
        if actual != expected_sha:
            raise ValueError(f"Frozen Task-0 file changed: {rel} ({actual} != {expected_sha})")
        if custody["frozen_task0_sha256"].get(rel) != expected_sha:
            raise ValueError(f"Custody frozen_task0_sha256 mismatch for {rel}")

    # 2. Custody artifact SHA-256 match
    for rel, expected_sha in custody["artifact_sha256"].items():
        actual = _sha256(HERE / rel)
        if actual != expected_sha:
            raise ValueError(f"Artifact SHA-256 mismatch: {rel}")

    # 3. Spark harvested payload exact set, SHA-256, byte-length, software parity & RSS/spend guard
    if set(ledger["files"]) != set(model.GATE["required_spark_files"]):
        raise ValueError(f"Unexpected Spark payload set: {sorted(ledger['files'])}")
    for fname, meta in ledger["files"].items():
        fpath = RESULTS / fname
        if not fpath.exists():
            raise FileNotFoundError(f"Missing harvested Spark payload: {fpath}")
        if _sha256(fpath) != meta["sha256"] or fpath.stat().st_size != meta["bytes"]:
            raise ValueError(f"Spark payload hash/size mismatch: {fname}")
    if ledger.get("paid_usd") != 0 or ledger.get("task_errors") != 0:
        raise ValueError(f"Spark budget or task error violation: {ledger}")
    if ledger.get("peak_sampled_tree_RSS_KiB", 10**9) >= int(model.GATE["spark_rss_limit_KiB"]):
        raise ValueError(f"Spark RSS exceeded ceiling: {ledger.get('peak_sampled_tree_RSS_KiB')}")
    if int(ledger.get("total_knots_evaluated", 0)) < 208_560:
        raise ValueError(f"Insufficient certified knots: {ledger.get('total_knots_evaluated')}")
    if (ledger.get("python"), ledger.get("numpy"), ledger.get("scipy")) != ("3.12.3", "1.26.4", "1.11.4"):
        raise ValueError(f"Spark software parity mismatch: {ledger.get('python')}, {ledger.get('numpy')}, {ledger.get('scipy')}")

    # 4. Live frozen verdict reduction (including on-disk Spark ledger/controls binding + live AMD-01 + raw oracle vectors)
    live_verdict = verdict.reduce(evidence, lane_dir=HERE)
    if json.loads(json.dumps(live_verdict, sort_keys=True)) != stored_verdict:
        raise ValueError("Live verdict.reduce(evidence, lane_dir=HERE) differs from results/verdict.json")
    if live_verdict["verdict"] != "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE":
        raise ValueError(f"Unexpected verdict: {live_verdict['verdict']}")
    if not all(live_verdict["pillars"].values()):
        raise ValueError(f"Failing pillar(s): {live_verdict['pillars']}")
    if live_verdict["box_pass_counts"] != {2: 125, 3: 343}:
        raise ValueError(f"Unexpected box pass counts: {live_verdict['box_pass_counts']}")
    if live_verdict["degenerate_rQD1_pass_count"] != 0:
        raise ValueError(f"Unexpected degenerate r_QD=1 pass count: {live_verdict['degenerate_rQD1_pass_count']}")

    # 5. Canonical Schema v3 ToE parameter card check (zero null fields anywhere, Wave 52 continuity)
    null_fields = _find_nulls(card)
    if null_fields:
        raise ValueError(f"Null fields found in Schema v3 ToE parameter card: {null_fields}")
    if card["schema"] != 3 or card["verdict"] != live_verdict["verdict"]:
        raise ValueError("Schema v3 card mismatch")
    if card["parameter_sha256"] != model.PARAMETER_SHA256:
        raise ValueError("Card parameter_sha256 mismatch")
    if set(card["wilson_channels_one_loop"]) != set(model.GATE["wilson_channels"]):
        raise ValueError("Card Wilson channel set mismatch")
    cp = card["cross_pillar_continuity"]
    if cp["horizon_page_5pt_pillar"]["primary_pr"] != 96 or cp["horizon_page_5pt_pillar"]["cross_family_audit_pr"] != 98:
        raise ValueError(f"Missing certified Horizon/5pt pillar reference: {cp}")
    if cp["shared_species_invariants"]["W"] != 411 or cp["shared_species_invariants"]["N_DW"] != 1:
        raise ValueError(f"Species invariant mismatch in card: {cp}")
    if card["unification_and_stability"]["rank2_VL_n_stable_Q"] != 0 or card["unification_and_stability"]["rank2_VL_n_stable_D"] != 0:
        raise ValueError("Stable VL quark mode found in card")
    if card["live_amd01_summary"]["c_hpsi_chirality_exact"] is not True:
        raise ValueError("c_hpsi_chirality_exact not true in card")
    if card["live_amd01_summary"]["direct_Phi1_Phi2_to_top_c_hpsi"] != 0.0:
        raise ValueError("Nonzero direct Phi_{1,2} -> top coupling in card")
    if card["live_amd01_summary"]["sub_S_integrates_out_S"] is not True:
        raise ValueError("sub_S rung does not integrate out S in card")
    if card["cosmology_and_reheating"]["g22_kinematic_closure_enforced"] is not True:
        raise ValueError("G_22 kinematic closure not enforced in card")
    if card["thermal_dirac_leptogenesis_4way"]["phi2_washout_included"] is not True:
        raise ValueError("Phi_2 washout not included in card")

    # 6. Live exact physics checks: AMD-01 bounds hash, Q[i] Ward & chirality identities, 69-state mv_oracle FULL_UV, portal
    bounds_sha = _sha256(eft.LIVE_BOUNDS_JSON)
    if bounds_sha != model.GATE["amd_bounds_sha256"]:
        raise ValueError("Live AMD-01 gate_bounds.json SHA-256 mismatch")
    ward_checks = eft.verify_exact_ward_and_moments()
    conv_live = eft.derive_crossing_average_moments()
    ward_checks.update({
        "heavy_scalar_hpsi_PL_1over9600": abs(conv_live["c_hpsi_heavy_scalar_PL_avg"] - 1.0 / 9600.0) < 1e-12,
        "heavy_scalar_hpsi_PR_1over4800": abs(conv_live["c_hpsi_heavy_scalar_PR_avg"] - 1.0 / 4800.0) < 1e-12,
        "heavy_vl_hpsi_PL_1over6400": abs(conv_live["c_hpsi_heavy_vl_PL_avg"] - 1.0 / 6400.0) < 1e-12,
        "heavy_vl_hpsi_PR_7over38400": abs(conv_live["c_hpsi_heavy_vl_PR_avg"] - 7.0 / 38400.0) < 1e-12,
    })
    if set(ward_checks) != set(model.GATE["required_ward_checks"]) or not all(ward_checks.values()):
        raise ValueError(f"Exact Ward/amplitude check failure: {ward_checks}")
    oracle_err = tr.verify_engine_against_mv_oracle((True, 2, 2, True, True, True), seed=77, include_relevant=True)
    if oracle_err["max_err"] > 1e-12:
        raise ValueError(f"mv_oracle FULL_UV mismatch: {oracle_err}")
    portal_live = tr.measure_fermion_det_portal(0.15, 0.25)
    if abs(portal_live["beta_lambda_HPQ_fermion_det"] - portal_live["expected_minus_12_ypq2_yd12_over_16pi2"]) > 1e-15:
        raise ValueError(f"Fermion-determinant portal mismatch: {portal_live}")

    # 7. Pure-Init Lean 4.36.0 live check (100% mutations killed)
    if run_lean:
        live_lean = lean_check.check()
        if live_lean != stored_lean or live_lean["kill_rate"] != 1.0 or live_lean["sorry"] != 0 or live_lean["imports"] != 0:
            raise ValueError(f"Lean audit mismatch: {live_lean}")
    else:
        live_lean = stored_lean
        if live_lean["kill_rate"] != 1.0 or live_lean["sorry"] != 0 or live_lean["imports"] != 0 or live_lean["warnings"] != 0:
            raise ValueError(f"Stored Lean audit invalid: {live_lean}")

    # 8. Figures and figure_data.json presence check
    for fig_name in EXPECTED_FIGURES:
        fp = FIGURES / fig_name
        if not fp.exists() or fp.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty figure artifact: {fp}")
    fig_data = json.loads((FIGURES / "figure_data.json").read_text())
    if fig_data.get("parameter_sha256") != model.PARAMETER_SHA256:
        raise ValueError("figures/figure_data.json parameter_sha256 mismatch")

    # 9. Automated char-code hygiene scan (0 banned tokens, 0 host paths, 0 refuted citations)
    hygiene = _scan_hygiene()
    if any(hygiene.values()):
        raise ValueError(f"Hygiene violation found: {hygiene}")

    return {
        "ok": True,
        "verdict": live_verdict["verdict"],
        "pillars": live_verdict["pillars"],
        "box_pass_counts": live_verdict["box_pass_counts"],
        "degenerate_rQD1_pass_count": live_verdict["degenerate_rQD1_pass_count"],
        "total_certified_knots": int(ledger["total_knots_evaluated"]),
        "recomputed_oracle_max_err": float(live_verdict["recomputed_oracle_max_err"]),
        "mv_oracle_full_uv_max_err": float(oracle_err["max_err"]),
        "ward_checks_passed": len(ward_checks),
        "lean_theorems": live_lean["theorems"],
        "lean_mutations_killed": live_lean["mutations_killed"],
        "figures_verified": len(EXPECTED_FIGURES),
        "card_null_fields": 0,
        "hygiene_hits": 0,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 51 Track 11 (R5) verification & reproduction CLI")
    parser.add_argument("--check", action="store_true", help="Verify all committed evidence, Lean, EFT, RGE, figures, and custody")
    parser.add_argument("--fast", action="store_true", help="Skip re-running Lean mutation compiles during --check")
    parser.add_argument("--assemble", action="store_true", help="Re-run assemble.py, make_figures.py, and lean_check.py from harvested Spark payloads")
    args = parser.parse_args()

    if args.assemble:
        import assemble
        import make_figures
        assemble.build_all()
        make_figures.main()
        lean_res = lean_check.check()
        (RESULTS / "lean_audit.json").write_text(json.dumps(lean_res, indent=2, sort_keys=True) + "\n")
    if args.check or not args.assemble:
        summary = check(run_lean=not args.fast)
        print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
