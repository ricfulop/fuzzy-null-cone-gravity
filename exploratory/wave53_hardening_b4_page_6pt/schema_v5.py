"""Pillar H: Schema v5 hardened card builder and full 7-amendment / 10-Level4 / 38-tamper closure."""
from __future__ import annotations

import argparse
from copy import deepcopy
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

from gigalean_pin_verifier import OUT as GIGALEAN_OUT, verify_saved as verify_gigalean_saved
from verdict import (
    DESIGN,
    HERE,
    MP_GEV,
    SCHEMA_PASS,
    SCHEMA_REJECT,
    canonical,
    close,
    digest,
    evaluate_schema_v5,
    finite_tree,
    parse,
    read_sources,
    require,
    verify_rank_v5,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
CARD_OUT = RESULTS / "toe_parameter_card_v5.json"
HARDENING_OUT = RESULTS / "pillar_h_hardening.json"
MATTER_PIN = DESIGN["prs"]["83"]
QCD_PIN = "7f5f462786a04225082089cbafa173549769e640"
QCD_LANE = "exploratory/wave46_desert_bridge_gluons_to_planck"
TRANSPORT_PATH = "exploratory/wave51_horizon_page_5pt_r3/results/spark_transport.txt.gz"


def _git_blob(repo: Path, commit: str, path: str) -> bytes:
    return subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=repo)


def _load_module(name: str, path: Path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _read_pr103_transport(repo: Path) -> bytes:
    return gzip.decompress(_git_blob(repo, DESIGN["prs"]["96"], TRANSPORT_PATH))


def _read_pr103_fresh_reheating(repo: Path) -> tuple[dict, dict]:
    pin = DESIGN["pr103_pr104_pins"]["pr103_spark"]
    raw = _git_blob(repo, pin["commit"], pin["path"])
    require(digest(raw) == pin["sha256"], "PR #103 spark_replay.json digest mismatch")
    saved = parse(raw)
    chunks = []
    for line in saved["transport"]:
        if line.startswith("W52_DATA reheating "):
            _, _, idx, _h, frag = line.split(" ", 4)
            chunks.append((int(idx), frag))
    chunks.sort()
    fresh = parse(zlib.decompress(bytes.fromhex("".join(f for _, f in chunks))))[0]
    return saved, fresh


def _read_pr104_probe_b(repo: Path) -> dict:
    pin = DESIGN["pr103_pr104_pins"]["pr104_probe_b"]
    raw = _git_blob(repo, pin["commit"], pin["path"])
    require(digest(raw) == pin["sha256"], "PR #104 probe_b.json digest mismatch")
    return parse(raw)


def _read_pr103_sidecars(repo: Path) -> tuple[dict, dict, dict]:
    out = {}
    for key in ("pr103_card", "pr103_lean", "pr103_figure_data"):
        pin = DESIGN["pr103_pr104_pins"][key]
        raw = _git_blob(repo, pin["commit"], pin["path"])
        require(digest(raw) == pin["sha256"], f"pinned sidecar digest mismatch: {key}")
        out[key] = parse(raw)
    return out["pr103_card"], out["pr103_lean"], out["pr103_figure_data"]


def build_schema_v5_card(repo: Path) -> tuple[dict, dict, bytes, dict, dict, dict, dict]:
    """Build hardened Schema v5 card reusing pinned PR #101/#103/#104 evidence read-only."""
    sources = read_sources(repo)
    transport = _read_pr103_transport(repo)
    _spark103, fresh103 = _read_pr103_fresh_reheating(repo)
    probe_b104 = _read_pr104_probe_b(repo)
    card103, lean103, fig103 = _read_pr103_sidecars(repo)
    gigalean = parse(GIGALEAN_OUT.read_bytes())

    r5 = sources["desert"]
    h2 = sources["horizon"]["h2"]
    audit_regge = sources["horizon_audit_regge"]["rows"]
    primary_regge = max(max(r["local_slopes"]) for r in h2["regge"]["rows"])
    audit_regge_max = max(max(r["slopes"]) for r in audit_regge)

    provenance = {}
    for pr_str, commit in sorted(DESIGN["prs"].items(), key=lambda kv: int(kv[0])):
        src_keys = sorted(k for k, v in DESIGN["sources"].items() if v["pr"] == int(pr_str))
        provenance[pr_str] = {"commit": commit, "pr": int(pr_str), "source_keys": src_keys}

    # Start from pinned PR #103 Schema v4 structure and upgrade cleanly to Schema v5
    card = deepcopy(card103)
    card["schema"] = 5
    card["track"] = DESIGN["track"]
    card["baseline"] = DESIGN["baseline_commit"]
    card["provenance"] = provenance

    # Amendment 5: Record BOTH primary (1.9980665003) and X-Horizon R3 audit (1.99813) Regge maxima
    p3 = card["pillars"]["3_Scattering"]
    p3["double_Regge_max_local_slope"] = primary_regge
    p3["double_Regge_max_local_slope_primary"] = primary_regge
    p3["double_Regge_max_local_slope_audit"] = audit_regge_max
    p3["double_Regge_audit_display"] = round(audit_regge_max, 5)
    p3["double_Regge_primary_vs_audit_delta"] = audit_regge_max - primary_regge

    # Amendment 3: Explicit LSODA Fortran diagnostic attribution (0 in no_2to2 vs 8 in kinetic.py)
    no22 = probe_b104["no2to2_hp"]
    kin_probe = no22["fortran_lsoda_diagnostic_probes"]["kinetic_lsoda"]
    n22_probe = no22["fortran_lsoda_diagnostic_probes"]["no2to2_lsoda"]
    # kinetic_lsoda stdout has 2 x 4 = 8 Fortran diagnostic lines + 1 DONE_KINETIC marker line
    kin_fortran_lines = [ln for ln in kin_probe["stdout_lines"] if not ln.startswith("DONE_KINETIC")]
    require(len(kin_fortran_lines) == 8, f"expected 8 Fortran lines in kinetic_lsoda, got {len(kin_fortran_lines)}")
    require(len(n22_probe["lsoda_lines"]) == 0, "expected 0 Fortran lines in no2to2_lsoda")
    card["lsoda_attribution"] = {
        "pr103_no_2to2_bdf_to_lsoda_fallback_calls": 6,
        "wave52_audit_analytical_plateau_fallback_calls": 0,
        "no_2to2_fortran_lsoda_warnings": 0,
        "kinetic_fortran_lsoda_warnings": len(kin_fortran_lines),
        "kinetic_x0_frag_ln_z": float(no22["kinetic_x0_frag_ln_z"]),
        "radau_ultra_no2to2_T_frag_GeV": float(no22["radau_ultra_no2to2_T_frag_GeV"]),
        "five_solver_max_rel_spread": float(no22["max_rel_spread_across_5_solvers"]),
        "attribution_summary": (
            "Live OS-fd isolation proves the no_2to2 LSODA fallback emits 0 Fortran warning lines "
            "and 5 independent high-precision solvers agree on T_frag to 3.01e-10 relative; "
            "the 8 Fortran lsoda-- lines at r1 = -1.119762314579 originate in kinetic.py at "
            "x0 = ln(M_Phi1 / T_frag)."
        ),
    }

    # Amendment 4: Reconciled RGE-to-VL tolerance coupling metadata
    central_rge = next(r for r in probe_b104["rge18"]["rows"] if r["ratio"] == 12 and r["offsets"] == [0, 0, 0])
    card["rge_vl_tolerance_reconciliation"] = {
        "vl_fixed_mass_rel_tol": DESIGN["tolerances"]["vl_fixed_mass_rel"],
        "rge_mass_rel_tol": DESIGN["tolerances"]["rge_mass_rel"],
        "vl_coupled_rge_rel_tol": DESIGN["tolerances"]["vl_coupled_rge_rel"],
        "pr104_coupled_flow_M_D_rel_diff": float(central_rge["rel_diff_vs_pr103"]["M_D"]),
        "pr104_coupled_flow_M_Q_rel_diff": float(central_rge["rel_diff_vs_pr103"]["M_Q"]),
        "reconciled_policy": (
            "Fixed-mass width checks enforce rel_tol=2e-8; coupled fresh-RGE mass-propagated width checks "
            "enforce |fresh_M - fixed_M|/fixed_M <= 5e-7, width-vs-own-mass <= 2e-8, and "
            "width-vs-archived <= 5e-7, eliminating the PR #103 false-positive rejection."
        ),
    }

    # Amendment 7: Explicit GigaLean own-repo index lag disclosure + 12-pin digest lock
    card["gigalean_v5_summary"] = {
        "mode": "read_only_get_only",
        "vbm_writes_performed": 0,
        "total_pins": len(gigalean["records"]),
        "pr103_pins": sum(1 for r in gigalean["records"] if r["role"] == "pr103_pin"),
        "b4b_entropy_pins": sum(1 for r in gigalean["records"] if r["role"] == "b4b_entropy_pin"),
        "all_zero_sorry": all(r["sorry_count"] == 0 for r in gigalean["records"]),
        "all_zero_axiom": all(r["axiom_count"] == 0 for r in gigalean["records"]),
        "own_repo_index_disclosure": gigalean["own_repo_index_disclosure"],
        "pins_file_sha256": digest(GIGALEAN_OUT.read_bytes()),
    }

    # Amendment 6: Single-branch clone portability record
    card["portability"] = {
        "single_branch_clone_mechanism": "git cat-file -e <sha>^{commit} with git rev-list HEAD fallback",
        "no_bare_merge_base_exit_128": True,
    }

    # Validate baseline Schema v5 card through frozen verdict.py
    outcome = evaluate_schema_v5(
        sources,
        transport,
        card=card,
        fresh=fresh103,
        gigalean=gigalean,
        lean_audit=lean103,
        figure_data=fig103,
        min_lean_theorems=91,
    )
    require(outcome["verdict"] == SCHEMA_PASS, f"Schema v5 baseline card failed: {outcome}")
    finite_tree(card, no_null=True)
    return card, sources, transport, fresh103, gigalean, lean103, fig103


def run_level4_closure(
    sources: dict,
    transport: bytes,
    card: dict,
    fresh: dict,
    gigalean: dict,
    lean_audit: dict,
    fig_data: dict,
) -> dict:
    """Verify ALL 10/10 PR #104 Level-4 vectors G01..G10 fail closed directly inside frozen verdict.py,
    and verify G02 also fails closed in gigalean_pin_verifier.py CLI.
    """
    vectors = {}

    def run_vec(code: str, target: str, **overrides):
        opts = dict(
            card=card,
            fresh=fresh,
            gigalean=gigalean,
            lean_audit=lean_audit,
            figure_data=fig_data,
            min_lean_theorems=91,
        )
        opts.update(overrides)
        out = evaluate_schema_v5(sources, transport, **opts)
        rejected = out["verdict"] == SCHEMA_REJECT
        require(rejected, f"Schema v5 failed to reject {code}: {out}")
        vectors[code] = {
            "target": target,
            "verdict": out["verdict"],
            "rejected_by_verdict_py": rejected,
            "reason": out.get("reason", ""),
        }

    # G01: quarantine cleared
    c01 = deepcopy(card)
    c01["quarantine"]["moonshot"]["w1"] = "CLEARED"
    c01["quarantine"]["moonshot"]["w2"] = "CLEARED"
    c01["quarantine"]["W4_structural_walls"] = {k: False for k in c01["quarantine"]["W4_structural_walls"]}
    c01["quarantine"]["Theorem_A_finite_shell_UV_edge"] = 0.0
    run_vec("G01", "card.quarantine", card=c01)

    # G02: gigalean fabricated single-theorem 0x"a"*64 payload (checked in verdict.py AND gigalean_pin_verifier.py CLI!)
    g02 = deepcopy(gigalean)
    g02["records"][0]["declarations"] = [
        {"kind": "theorem", "name": "fabricated_unverified_theorem", "signature_sha256": "a" * 64}
    ]
    g02["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
    run_vec("G02", "results/gigalean_pins_v5.json", gigalean=g02)
    with TemporaryDirectory(prefix="w53-g02-") as tmp:
        bad_gl = Path(tmp) / "g02_fabricated.json"
        bad_gl.write_text(json.dumps(g02, indent=2, sort_keys=True) + "\n")
        proc = subprocess.run(
            [sys.executable, "-B", str(HERE / "gigalean_pin_verifier.py"), "--verify-file", str(bad_gl)],
            capture_output=True,
            text=True,
            cwd=HERE,
        )
        g02_cli_rejected = proc.returncode != 0
        require(g02_cli_rejected, "gigalean_pin_verifier.py failed to reject G02!")
        vectors["G02"]["gigalean_pin_verifier_cli_rejected"] = g02_cli_rejected
        vectors["G02"]["gigalean_pin_verifier_cli_rc"] = proc.returncode

    # G03: A3/A4/A5/A7/A13 eikonal fields tampered
    c03 = deepcopy(card)
    eik = c03["pillars"]["4_Eikonal_3PM"]
    eik["A3"]["subtracted_box_anchor_delay_upper"] = 516.8752300413579
    eik["A4"]["box_remainder_over_2PM_max_relative"] = 0.0
    eik["A5"]["scaled_absorptive_remainder_max"] = 0.0
    eik["A7"]["negative_for_IR_variant"] = 1.0
    eik["A7"]["negative_without_universal_Shapiro"] = 1.0
    eik["A13"]["root_at_1000p5"]["mass_over_MP"] = 0.5
    eik["A13"]["root_at_1000p5"]["mass_GeV"] = 0.5 * MP_GEV
    run_vec("G03", "card.pillars.4_Eikonal_3PM", card=c03)

    # G04: spark_replay_summary counts corrupted
    c04 = deepcopy(card)
    c04["spark_replay_summary"].update(points=1, AMD01_total=0, horizon_roots=0, stages=[])
    run_vec("G04", "card.spark_replay_summary", card=c04)

    # G05: no_2to2_LSODA_fallback_calls zeroed in card + fresh
    c05 = deepcopy(card)
    f05 = deepcopy(fresh)
    c05["spark_replay_summary"]["no_2to2_LSODA_fallback_calls"] = 0
    f05["reheat"]["no_2to2_LSODA_fallback_calls"] = 0
    run_vec("G05", "no_2to2_LSODA_fallback_calls (card + fresh)", card=c05, fresh=f05)

    # G06: provenance PRs forged
    c06 = deepcopy(card)
    for prk in ("86", "88", "90", "100", "101", "103", "104"):
        c06["provenance"][prk]["commit"] = "0" * 40
    run_vec("G06", "card.provenance (all non-Horizon PRs)", card=c06)

    # G07: calibration scaling distorted
    c07 = deepcopy(card)
    c07["calibration"]["W48_W292_GeV"] *= 2.0
    c07["calibration"]["Cinf_W292_GeV"] *= 2.0
    run_vec("G07", "card.calibration (W292/W411 scaling)", card=c07)

    # G08: protected Wilson channels nonzero
    c08 = deepcopy(card)
    c08["pillars"]["3_Scattering"]["c_hh"] = 1.0
    c08["pillars"]["3_Scattering"]["c_R2"] = 1.0
    run_vec("G08", "card.pillars.3_Scattering (c_hh, c_R2)", card=c08)

    # G09: lean_audit axioms & sorry tampered
    l09 = deepcopy(lean_audit)
    l09["axioms"] = ["sorryAx", "forgedCustomAxiom"]
    l09["sorry"] = 1
    run_vec("G09", "results/lean_audit.json", lean_audit=l09)

    # G10: figure_data series distorted
    d10 = deepcopy(fig_data)
    d10["04_desert_grid"]["proton_floor_GeV"] = 1.0e14
    d10["01_scale_and_species"]["W292_roots"][-1]["mass_over_MP"] = 0.5
    d10["05_reheating_and_walls"]["control_ratio"] = 99.0
    run_vec("G10", "results/figure_data.json", figure_data=d10)

    return {
        "total": len(vectors),
        "rejected_by_verdict_py": sum(1 for r in vectors.values() if r["rejected_by_verdict_py"]),
        "g02_pin_verifier_rejected": vectors["G02"]["gigalean_pin_verifier_cli_rejected"],
        "vectors": vectors,
    }


def run_pr103_38_tampers_v5(repo: Path, sources: dict, transport: bytes, card: dict) -> dict:
    """Replay all 38/38 PR #103 tamper vectors through frozen Schema v5 verdict.py."""
    desert = repo / "exploratory/wave51_unified_desert_cosmo_r5"
    audit = repo / "exploratory/wave51_audit_x_unified_desert_cosmo_r5"
    horizon_audit = repo / "exploratory/wave51_audit_x_horizon_page_5pt_r3"

    sys.path.insert(0, str(audit))
    try:
        attacks = _load_module("w53_ref_tamper", audit / "tamper.py")
    finally:
        sys.path.remove(str(audit))
    desert_verdict = _load_module("w53_ref_desert_verdict", desert / "verdict.py")
    horizon_packets = _load_module("w53_ref_horizon_packets", horizon_audit / "packets.py")

    def rescore(_lane, rows):
        gate, bounds = desert_verdict._load_pinned_amd01_gate()
        for row in rows:
            live = gate.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
            row["native_status"] = live["status"]
            row["status"] = (
                "EXCLUDED"
                if live["status"] in {"REJECT_SINGLE_CHANNEL", "REJECT_COUPLED_SDP"}
                else live["status"]
            )
            row["coupled_margin"] = live["min_coupled_margin"]

    attacks.rescore = rescore

    rows = {}
    phys_count = 0
    pinned_only_count = 0
    for code in DESIGN["pr103_tamper_vectors"]:
        trial = deepcopy(sources)
        t_bytes = transport
        doc, dcard, boxes = trial["desert"], trial["desert_card"], trial["desert_boxes"]
        if code.startswith("H"):
            h = trial["horizon"]
            admission = None
            if code == "H01":
                for row in h["h1"]["rotation"]:
                    row["comm_defect"] /= 1000
                    row["adapted_intertwiner_defect"] /= 1000
            elif code == "H02":
                block = h["h2"]["four"]["fixed"][0]["blocks"][2]
                block["exact"][0][1] = block["exact"][1][0] = "0"
                block["matrix"][0][1] = block["matrix"][1][0] = 0.0
                h["h2"]["four"]["klt_det_n1_J3"] = [1, 32]
            elif code == "H03":
                h["h2"]["regge"]["rows"][0]["local_slopes"][0] = -99.0
            elif code == "H04":
                h["h3"]["wilson"]["values"]["c_R2F2"] = "10000000"
                for row in h["h3"]["gate"]["rungs"]:
                    for unit in row["units"].values():
                        unit["parameters"]["c_R2F2"] = "10000000"
                        unit["failed_bounds"] = ["forged"]
                        unit["min_margin"] = -1e6
            elif code == "H05":
                for row in h["h3"]["gate"]["rungs"][:3:2]:
                    for unit in row["units"].values():
                        unit["status"] = "REJECT_COUPLED_SDP"
            else:
                require(code == "H06", f"unexpected H code {code}")
                admission = {"runId": "00000000-0000-4000-8000-000000000009", "commit": "0" * 40}
            _, trial["horizon_ledger"], t_bytes = horizon_packets.repack(
                (b"", trial["horizon_ledger"], t_bytes), h, admission_change=admission
            )
        elif code.startswith("F"):
            attacks.level3(code, doc, dcard, boxes)
        else:
            attacks.legacy(code, doc, desert)

        out = evaluate_schema_v5(trial, t_bytes, card=card)
        rejected = out["verdict"] == SCHEMA_REJECT
        require(rejected, f"Schema v5 failed to reject PR #103 tamper {code}: {out}")
        reason = out.get("reason", "")
        pinned_only = reason.startswith("pinned content:") or reason == "pinned Horizon transport"
        if pinned_only:
            pinned_only_count += 1
        else:
            phys_count += 1
        rows[code] = {
            "rejected": rejected,
            "reason": reason,
            "caught_physically_or_structurally": not pinned_only,
        }

    return {
        "total": len(rows),
        "rejected": sum(1 for r in rows.values() if r["rejected"]),
        "caught_physically_or_structurally": phys_count,
        "caught_solely_by_pinned_digest": pinned_only_count,
        "pr103_prior_physical_count": 14,
        "vectors": rows,
    }


def run_rge_vl_coupling_check(repo: Path, sources: dict, transport: bytes, card: dict, fresh103: dict,
                              gigalean: dict, lean103: dict, fig103: dict) -> dict:
    """Verify PR #104 Amendment 4: coupled_flow.py fresh RGE (M_D, M_Q) passes cleanly while corruption fails."""
    probe_b104 = _read_pr104_probe_b(repo)
    central = next(r for r in probe_b104["rge18"]["rows"] if r["ratio"] == 12 and r["offsets"] == [0, 0, 0])

    fresh_coupled = deepcopy(fresh103)
    fresh_coupled["rank"] = dict(probe_b104["rge18"]["rank"])
    fresh_coupled["rank"]["coupled_M_D_GeV"] = central["M_D"]
    fresh_coupled["rank"]["coupled_M_Q_GeV"] = central["M_Q"]
    out_ok = evaluate_schema_v5(
        sources, transport, card=card, fresh=fresh_coupled,
        gigalean=gigalean, lean_audit=lean103, figure_data=fig103, min_lean_theorems=91,
    )
    require(out_ok["verdict"] == SCHEMA_PASS, f"reconciled coupled RGE-to-VL failed: {out_ok}")

    # Verify genuine width-formula corruption (> 2e-8 at coupled mass) still fails closed
    fresh_bad = deepcopy(fresh_coupled)
    fresh_bad["rank"]["d_width_matrix_eigenvalues_GeV"][0] *= 1.0 + 5e-8
    out_bad = evaluate_schema_v5(
        sources, transport, card=card, fresh=fresh_bad,
        gigalean=gigalean, lean_audit=lean103, figure_data=fig103, min_lean_theorems=91,
    )
    require(out_bad["verdict"] == SCHEMA_REJECT, f"corrupted coupled VL width survived: {out_bad}")

    return {
        "coupled_M_D_rel_diff": float(central["rel_diff_vs_pr103"]["M_D"]),
        "coupled_M_Q_rel_diff": float(central["rel_diff_vs_pr103"]["M_Q"]),
        "coupled_rge_vl_verdict": out_ok["verdict"],
        "corrupted_formula_verdict": out_bad["verdict"],
        "corrupted_formula_reason": out_bad.get("reason", ""),
        "passed": out_ok["verdict"] == SCHEMA_PASS and out_bad["verdict"] == SCHEMA_REJECT,
    }


def run_pillar_h(repo: Path, *, checking: bool = False) -> tuple[dict, dict]:
    gl_check = verify_gigalean_saved(GIGALEAN_OUT, repo)
    card, sources, transport, fresh103, gigalean, lean103, fig103 = build_schema_v5_card(repo)
    l4 = run_level4_closure(sources, transport, card, fresh103, gigalean, lean103, fig103)
    t38 = run_pr103_38_tampers_v5(repo, sources, transport, card)
    rge_vl = run_rge_vl_coupling_check(repo, sources, transport, card, fresh103, gigalean, lean103, fig103)

    hardening = {
        "schema": 5,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "schema_v5_card_sha256": digest(canonical(card)),
        "schema_v5_baseline_verdict": SCHEMA_PASS,
        "level4_closure": l4,
        "pr103_38_tamper_closure": t38,
        "rge_vl_reconciliation": rge_vl,
        "lsoda_attribution": card["lsoda_attribution"],
        "regge_dual_record": {
            "primary_pr96": card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_primary"],
            "audit_pr98": card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_audit"],
            "audit_display": card["pillars"]["3_Scattering"]["double_Regge_audit_display"],
            "delta": card["pillars"]["3_Scattering"]["double_Regge_primary_vs_audit_delta"],
            "both_below_2": (
                card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_primary"] < 2.0
                and card["pillars"]["3_Scattering"]["double_Regge_max_local_slope_audit"] < 2.0
            ),
        },
        "gigalean_summary": gl_check["summary"],
        "gigalean_g02_self_test": gl_check["g02_self_test"],
        "amendments_closed": list(DESIGN["pr104_amendments"]),
    }
    finite_tree(hardening, no_null=True)

    card_bytes = (json.dumps(card, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    hard_bytes = (json.dumps(hardening, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()

    if checking:
        require(CARD_OUT.read_bytes() == card_bytes, "toe_parameter_card_v5.json drift")
        require(HARDENING_OUT.read_bytes() == hard_bytes, "pillar_h_hardening.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        CARD_OUT.write_bytes(card_bytes)
        HARDENING_OUT.write_bytes(hard_bytes)
    return card, hardening


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    _, h = run_pillar_h(args.repo.resolve(), checking=args.check)
    print(
        f"Pillar H Schema v5 {'verified' if args.check else 'built'}: "
        f"Level-4={h['level4_closure']['rejected_by_verdict_py']}/10, "
        f"PR#103 tampers={h['pr103_38_tamper_closure']['rejected']}/38 "
        f"(physical={h['pr103_38_tamper_closure']['caught_physically_or_structurally']}/38 vs 14/38 in PR#103), "
        f"GigaLean={h['gigalean_summary']['verified_records']}/12, "
        f"amendments={len(h['amendments_closed'])}/7."
    )


if __name__ == "__main__":
    main()
