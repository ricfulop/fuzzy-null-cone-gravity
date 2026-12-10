"""Probe A: isolated fresh-clone replays of PR #103 and PR #102, cross-consistency,
38/38 PR #103 tamper replay, and Level-4 adversarial tamper suite G01..G10.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from verdict import GATE, HERE, TARGET_PASS, TARGET_REJECT, canonical, digest, finite_tree, parse, require

REPO = HERE.parents[1]
RESULTS = HERE / "results"
PR103_LANE = GATE["target_lane"]
PR102_LANE = GATE["companion_lane"]
PR103_MIRROR = "artifacts/wave52-toe-unified-verifier-2026-12-10"
PR102_MIRROR = "artifacts/wave52-paper5-and-map-v16-2026-12-10"
BASE_ENV = {
    "PYTHONDONTWRITEBYTECODE": "1",
    "PYTEST_DISABLE_PLUGIN_AUTOLOAD": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
}


def _env():
    return dict(os.environ, **BASE_ENV)


def _run(cmd, cwd, *, check=True, timeout=600):
    return subprocess.run(
        cmd,
        cwd=cwd,
        env=_env(),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=timeout,
        check=check,
    )


def _dir_digests(root: Path) -> dict[str, str]:
    return {
        str(p.relative_to(root)): digest(p.read_bytes())
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def _create_isolated_clone(repo: Path, target_commit: str, dest: Path) -> None:
    """Create a fresh isolated single-branch full-history clone of target_commit."""
    _run(["git", "init", "-q", str(dest)], cwd=repo)
    _run(["git", "fetch", "-q", "--no-tags", str(repo), target_commit], cwd=dest)
    _run(["git", "checkout", "-q", "-b", "main", "FETCH_HEAD"], cwd=dest)
    head = _run(["git", "rev-parse", "HEAD"], cwd=dest).stdout.strip()
    require(head == target_commit, f"isolated clone HEAD mismatch: {head} != {target_commit}")
    shallow = _run(["git", "rev-parse", "--is-shallow-repository"], cwd=dest).stdout.strip()
    require(shallow == "false", "isolated clone must not be shallow")


def _parse_pytest_passed(output: str) -> int:
    match = re.search(r"(\d+)\s+passed", output)
    require(match is not None, f"could not parse pytest passed count:\n{output[-800:]}")
    return int(match.group(1))


def replay_isolated(repo: Path) -> dict:
    """Replay both PR #103 and PR #102 inside a fresh isolated single-branch clone."""
    target_commit = GATE["baseline_commit"]
    with TemporaryDirectory(prefix="w52-xtoe-isolated-") as tmp:
        clone = Path(tmp) / "repo"
        _create_isolated_clone(repo, target_commit, clone)

        # Verify PR #103 frozen files and mirror parity
        p103 = clone / PR103_LANE
        m103 = clone / PR103_MIRROR
        d_p103 = _dir_digests(p103)
        d_m103 = _dir_digests(m103)
        require(d_p103 == d_m103, "PR #103 mirror drift in isolated clone")
        frozen_ok = {}
        for rel, expected_sha in GATE["target_frozen_sha256"].items():
            actual_sha = digest((p103 / rel).read_bytes())
            require(actual_sha == expected_sha, f"PR #103 frozen drift: {rel}")
            frozen_ok[rel] = actual_sha

        r103_pytest = _run(
            [sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q"],
            cwd=p103,
        )
        p103_passed = _parse_pytest_passed(r103_pytest.stdout)
        require(p103_passed == 44, f"PR #103 pytest expected 44, got {p103_passed}")

        r103_repro = _run([sys.executable, "-B", "reproduce.py", "--check"], cwd=p103)
        lean103 = parse((p103 / "results/lean_audit.json").read_bytes())
        require(
            lean103["theorems"] == 91
            and lean103["semantic_mutations_killed"] == 91
            and lean103["axioms"] == []
            and lean103["sorry"] == 0
            and lean103["external_imports"] == 0,
            "PR #103 Lean audit summary mismatch",
        )

        # Verify PR #102 mirror parity, pytest, reproduce --check
        p102 = clone / PR102_LANE
        m102 = clone / PR102_MIRROR
        d_p102 = _dir_digests(p102)
        d_m102 = _dir_digests(m102)
        require(d_p102 == d_m102, "PR #102 mirror drift in isolated clone")

        r102_pytest = _run(
            [sys.executable, "-B", "-m", "pytest", "-W", "error", "-p", "no:cacheprovider", "-q"],
            cwd=p102,
        )
        p102_passed = _parse_pytest_passed(r102_pytest.stdout)
        require(p102_passed == 22, f"PR #102 pytest expected 22, got {p102_passed}")

        # Single-branch clone check for PR #102: record exact behavior when unreachable forbidden SHAs are absent
        r102_single = _run(
            [sys.executable, "-B", "-W", "error", "reproduce.py", "--check"],
            cwd=p102,
            check=False,
        )
        single_branch_missing_object_rc128 = (
            r102_single.returncode != 0
            and "excluded ancestry c3c4dca468a3024c2850e16d0cb2809dc2bc34e9: 128" in r102_single.stdout
        )
        # Fetch the 4 forbidden commit objects into detached audit refs (NOT merged into HEAD)
        # inside the same isolated temp clone to replay the full PR #102 reproduce.py --check cleanly.
        for idx, sha in enumerate(GATE["forbidden_ancestors"]):
            _run(
                ["git", "fetch", "-q", "--no-tags", str(repo), f"{sha}:refs/audit_forbidden/f{idx}"],
                cwd=clone,
            )
        head_after = _run(["git", "rev-parse", "HEAD"], cwd=clone).stdout.strip()
        require(head_after == target_commit, "HEAD altered after fetching unmerged forbidden refs")
        r102_repro = _run([sys.executable, "-B", "-W", "error", "reproduce.py", "--check"], cwd=p102)
        require(
            "Ledger 20/20 theorems, 20/20 semantic mutations rejected. PDF and browser replay passed."
            in r102_repro.stdout,
            f"PR #102 reproduce output unexpected:\n{r102_repro.stdout}",
        )

        return {
            "isolated_commit": target_commit,
            "temp_clone_removed": True,
            "pr103": {
                "lane_file_count": len(d_p103),
                "mirror_identical": d_p103 == d_m103,
                "frozen_sha256": frozen_ok,
                "pytest_passed": p103_passed,
                "reproduce_returncode": r103_repro.returncode,
                "reproduce_stdout_lines": r103_repro.stdout.strip().splitlines(),
                "lean_theorems": lean103["theorems"],
                "lean_mutations_killed": lean103["semantic_mutations_killed"],
                "lean_axioms": lean103["axioms"],
            },
            "pr102": {
                "lane_file_count": len(d_p102),
                "mirror_identical": d_p102 == d_m102,
                "pytest_passed": p102_passed,
                "single_branch_reproduce_returncode": r102_single.returncode,
                "single_branch_missing_object_rc128": single_branch_missing_object_rc128,
                "single_branch_error_tail": r102_single.stdout.strip().splitlines()[-3:],
                "full_object_reproduce_returncode": r102_repro.returncode,
                "reproduce_stdout_lines": r102_repro.stdout.strip().splitlines(),
                "lean_theorems": 20,
                "lean_mutations_killed": 20,
            },
        }


def cross_check_pr102_pr103(repo: Path) -> dict:
    """Cross-check PR #103 Schema v4 card against PR #102 Paper V / Synthesis / Map v16."""
    p103 = repo / PR103_LANE
    p102 = repo / PR102_LANE

    card = parse((p103 / "results/toe_parameter_card.json").read_bytes())
    ev103 = parse((p103 / "results/evidence.json").read_bytes())
    lean103 = parse((p103 / "results/lean_audit.json").read_bytes())

    # Load PR #102 verify_facts in an isolated subprocess to get exact facts()
    facts_raw = _run(
        [sys.executable, "-B", "-c", "import json, verify_facts as v; print(json.dumps(v.facts(), sort_keys=True))"],
        cwd=p102,
    ).stdout
    f102 = parse(facts_raw.encode())

    tex = (p102 / "paper5/paper5_preprint.tex").read_text()
    synth = (p102 / "toe-master-synthesis-waves1-51-2026-12-10.md").read_text()
    v16 = (p102 / "campaign_visual_map_v16.html").read_text()
    rep103 = (p103 / "report.md").read_text()

    checks = []

    def cmp_exact(name: str, v103, v102):
        ok = v103 == v102
        checks.append({"field": name, "pr103": v103, "pr102": v102, "exact_match": ok})
        return ok

    def cmp_fmt(name: str, num103: float, str102: str, rel_tol: float = 1e-4):
        num102 = float(str102)
        rel = abs(num103 - num102) / max(abs(num102), 1e-300)
        ok = rel <= rel_tol
        checks.append({
            "field": name,
            "pr103": num103,
            "pr102": num102,
            "pr102_display": str102,
            "rel_diff": rel,
            "within_rounding": ok,
        })
        return ok

    cmp_exact("baseline_pr101_commit", card["baseline"], f102["base"])
    cmp_exact("parameter_sha256", card["parameter_sha256"], f102["card"])
    cmp_exact("amd_bounds_sha256", card["pillars"]["3_Scattering"]["AMD01_bounds_sha256"], f102["gate"])
    cmp_exact("uv_species_W", str(card["uv_spectrum"]["W"]), f102["species"])
    cmp_exact("uv_gstar", str(int(card["uv_spectrum"]["gstar_UV"])), f102["gstar"])
    cmp_exact("uv_supertrace", str(card["uv_spectrum"]["supertrace_UV"]), f102["str"])
    cmp_exact("klt_exact_psd_blocks", str(card["pillars"]["3_Scattering"]["exact_PSD_blocks"]), f102["blocks"])
    cmp_exact("klt_determinant", "+" + card["pillars"]["3_Scattering"]["KLT_det"], f102["klt"])
    cmp_exact("desert_3sigma_grid", f"{card['pillars']['5_Desert_Cosmo']['grids']['3']['passes']}/{card['pillars']['5_Desert_Cosmo']['grids']['3']['total']}", f102["box3"])
    cmp_exact("desert_2sigma_grid", f"{card['pillars']['5_Desert_Cosmo']['grids']['2']['passes']}/{card['pillars']['5_Desert_Cosmo']['grids']['2']['total']}", f102["box2"])
    cmp_exact("desert_degenerate", f"{card['pillars']['5_Desert_Cosmo']['degenerate']['passes']}/{card['pillars']['5_Desert_Cosmo']['degenerate']['total']}", f102["degenerate"])
    cmp_exact("amd01_admitted", f"{card['pillars']['5_Desert_Cosmo']['AMD01_admitted']}/72", f102["amd"])
    cmp_exact("amd01_controls", f"{card['pillars']['5_Desert_Cosmo']['AMD01_negative_rejected']}/8", f102["controls"])
    cmp_exact("page_rotations", str(card["pillars"]["2_Horizon_Page"]["rotated_Page_signal_count"]), f102["page_rotations"])

    cmp_fmt("M_U_GeV", card["pillars"]["5_Desert_Cosmo"]["M_U_GeV"], f102["unification"], 1e-6)
    cmp_fmt("Lambda_sp_W48_GeV", card["calibration"]["W48_W411_GeV"], f102["canon_mass"], 1e-6)
    cmp_fmt("Lambda_sp_Cinf_GeV", card["calibration"]["Cinf_W411_GeV"], f102["prior_mass"], 1e-6)
    cmp_fmt("A_min_W48_ellP2", card["pillars"]["2_Horizon_Page"]["recalibrated_W48_A_min_ellP2"], f102["canon_area"], 1e-3)
    cmp_fmt("A_min_Cinf_ellP2", float(card["pillars"]["2_Horizon_Page"]["inherited_A_min_ellP2"]), f102["prior_area"], 1e-3)
    cmp_fmt("A13_root_at_1000p5_MP", card["pillars"]["4_Eikonal_3PM"]["A13"]["root_at_1000p5"]["mass_over_MP"], f102["a13_mp"], 2e-3)
    cmp_fmt("Theorem_A_UV_edge", card["quarantine"]["Theorem_A_finite_shell_UV_edge"], f102["edge"], 1e-4)
    cmp_fmt("sin_delta_F123", card["pillars"]["6_Coupled_Audit"]["CP_normalized_off_shell_Phi2"]["sin_delta"], f102["phase"], 1e-6)
    cmp_fmt("Delta_N_eff_F123", card["pillars"]["6_Coupled_Audit"]["CP_normalized_off_shell_Phi2"]["Delta_N_eff_FD"], f102["neff"], 1e-5)
    cmp_fmt("T_dec_F123_GeV", card["pillars"]["6_Coupled_Audit"]["CP_normalized_off_shell_Phi2"]["T_dec_GeV"], f102["dec"], 1e-3)
    cmp_fmt("inflation_n_s", card["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["n_s"], f102["ns"], 1e-6)
    cmp_fmt("inflation_r", card["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["r"], f102["r"], 5e-4)
    cmp_fmt("inflation_A_s", card["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["A_s"], f102["as"], 1e-5)
    cmp_fmt("axion_f_a_GeV", card["pillars"]["5_Desert_Cosmo"]["PQ_A"]["f_a_GeV"], f102["fa"], 1e-4)
    cmp_fmt("axion_m_a_microeV", card["pillars"]["5_Desert_Cosmo"]["PQ_A"]["m_a_microeV"], f102["ax"], 5e-4)
    cmp_fmt("axion_Omega_h2", card["pillars"]["5_Desert_Cosmo"]["PQ_A"]["Omega_a_h2"], f102["axomega"], 1e-5)
    cmp_fmt("spurion_relative_M_U_shift", card["pillars"]["6_Coupled_Audit"]["spurion_relative_M_U_shift"], f102["shift"], 5e-3)

    # Specifically analyze the Regge production max distinction between PR #103 and PR #102
    regge_103 = float(card["pillars"]["3_Scattering"]["double_Regge_max_local_slope"])
    regge_102 = float(f102["regge"])
    regge_diff = regge_102 - regge_103
    regge_distinction = {
        "pr103_value": regge_103,
        "pr103_source": "exploratory/wave51_horizon_page_5pt_r3/results/spark_payload.json (24 primary production rows)",
        "pr102_value": regge_102,
        "pr102_source": "exploratory/wave51_audit_x_horizon_page_5pt_r3/results/regge.json (cross-family audit production rows)",
        "difference": regge_diff,
        "both_below_2": regge_103 < 2.0 and regge_102 < 2.0,
        "pr103_report_mentions_1p9980665003": "1.9980665003" in rep103,
        "pr102_docs_mention_1p99813": ("1.99813" in tex and "1.99813" in synth and "1.99813" in v16),
    }

    # Regulator separation checks across both PR #102 and PR #103
    reg_checks = {
        "pr103_card_regulators_present": set(card["regulators"]) == {
            "Paper I", "Paper II", "RG k", "cavity k(A)", "relation"
        },
        "pr103_card_no_identification": "no regulator identification" in card["regulators"]["relation"],
        "pr102_tex_explicit_separation": "Paper I and Paper II nonlinear regulators are independent" in tex,
        "pr102_synth_explicit_separation": "Paper I and Paper II retain independent nonlinear regulators" in synth,
        "pr102_v16_contains_baseline_sha": card["baseline"] in v16,
    }
    require(all(reg_checks.values()), f"regulator separation check failed: {reg_checks}")

    # Lean campaign tally reconciliation
    archived_pr101_lean = int(f102["lean_total"].replace(",", ""))
    lean_reconciliation = {
        "pr102_archived_through_pr101": archived_pr101_lean,
        "pr102_local_docs_ledger": 20,
        "pr103_zero_axiom_master": lean103["theorems"],
        "combined_pr1_to_pr103_including_w52_tracks_1_2": archived_pr101_lean + 20 + lean103["theorems"],
    }

    all_standard_ok = all(
        c.get("exact_match", c.get("within_rounding")) for c in checks
    )
    require(all_standard_ok, f"PR #102 vs PR #103 mismatch: {[c for c in checks if not c.get('exact_match', c.get('within_rounding'))]}")

    return {
        "all_shared_quantities_consistent": all_standard_ok,
        "checked_count": len(checks),
        "checks": checks,
        "regge_source_distinction": regge_distinction,
        "regulator_separation": reg_checks,
        "lean_reconciliation": lean_reconciliation,
        "pr103_verdict": ev103["verdict"],
    }


def _eval_pr103_child(repo: Path, payload_path: Path) -> dict:
    """Invoke PR #103's UNCHANGED verdict.py in an isolated child process."""
    p103 = repo / PR103_LANE
    driver = (
        "import json, sys, hashlib; from pathlib import Path; "
        "import verdict as v; "
        "v_sha = hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest(); "
        "pkt = json.loads(Path(sys.argv[1]).read_bytes()); "
        "out = v.evaluate(pkt['sources'], pkt['transport'].encode('latin1'), "
        "fresh=pkt.get('fresh'), card=pkt.get('card')); "
        "print(json.dumps({'reducer_sha256': v_sha, 'outcome': out}, sort_keys=True))"
    )
    res = _run([sys.executable, "-B", "-c", driver, str(payload_path)], cwd=p103)
    data = parse(res.stdout.encode())
    require(
        data["reducer_sha256"] == GATE["target_frozen_sha256"]["verdict.py"],
        "PR #103 verdict.py SHA mismatch during child call",
    )
    return data


def _load_module(name: str, path: Path):
    spec = spec_from_file_location(name, path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _load_pr103_baseline_bundle(repo: Path) -> tuple[dict, bytes, dict, dict]:
    """Decode PR #103 sources, Horizon transport, Spark reheating payload, and card in a clean child."""
    p103 = repo / PR103_LANE
    helper = (
        "import gzip, json; from pathlib import Path; "
        "import verdict as v, harvest as h, toe_unified_verify as tv; "
        "repo = Path.cwd().parents[1]; "
        "sources = v.read_sources(repo); "
        "transport = tv.read_transport().decode('latin1'); "
        "saved = v.parse((Path('results/spark_replay.json')).read_bytes()); "
        "fresh = h.validate_saved(saved, sources, repo)['payload']['reheating'][0]; "
        "card = v.parse((Path('results/toe_parameter_card.json')).read_bytes()); "
        "print(json.dumps({'sources': sources, 'transport': transport, 'fresh': fresh, 'card': card}, sort_keys=True))"
    )
    out = _run([sys.executable, "-B", "-c", helper], cwd=p103).stdout
    data = parse(out.encode())
    return data["sources"], data["transport"].encode("latin1"), data["fresh"], data["card"]


def replay_38_tampers(repo: Path) -> dict:
    """Independently verify all 38/38 claimed PR #103 tamper vectors in child processes."""
    p103 = repo / PR103_LANE
    desert = repo / "exploratory/wave51_unified_desert_cosmo_r5"
    audit = repo / "exploratory/wave51_audit_x_unified_desert_cosmo_r5"
    horizon_audit = repo / "exploratory/wave51_audit_x_horizon_page_5pt_r3"

    sources, transport, fresh_reheat, card = _load_pr103_baseline_bundle(repo)
    design103 = parse((p103 / "design_gate.json").read_bytes())

    sys.path.insert(0, str(audit))
    try:
        attacks = _load_module("w51_tamper_ref", audit / "tamper.py")
    finally:
        sys.path.remove(str(audit))
    desert_verdict = _load_module("w51_desert_verdict_ref", desert / "verdict.py")
    horizon_packets = _load_module("w51_horizon_packets_ref", horizon_audit / "packets.py")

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

    vectors = list(design103["tamper_vectors"])
    require(len(vectors) == 38, f"expected 38 tamper vectors, got {len(vectors)}")

    with TemporaryDirectory(prefix="w52-tamper38-") as tmp:
        tmp_path = Path(tmp)

        # Control check in isolated child
        ctrl_file = tmp_path / "control.json"
        ctrl_file.write_text(json.dumps({
            "sources": sources,
            "transport": transport.decode("latin1"),
            "fresh": fresh_reheat,
            "card": card,
        }))
        ctrl = _eval_pr103_child(repo, ctrl_file)
        require(ctrl["outcome"]["verdict"] == TARGET_PASS, f"baseline control failed: {ctrl}")

        rows = {}
        physical_count = 0
        pinned_only_count = 0
        for code in vectors:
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

            require(trial != sources or t_bytes != transport, f"tamper {code} produced no change")
            pkt_file = tmp_path / f"{code}.json"
            # Note: F09 injects NaN into trial, so allow_nan=True in scratch JSON transport
            # and verify PR #103's strict parse/finite_tree rejects it.
            pkt_file.write_text(json.dumps({
                "sources": trial,
                "transport": t_bytes.decode("latin1"),
            }, allow_nan=True))
            res = _eval_pr103_child(repo, pkt_file)
            outcome = res["outcome"]
            rejected = outcome["verdict"] == TARGET_REJECT
            reason = outcome.get("reason", "")
            pinned_only = reason.startswith("pinned content:") or reason == "pinned Horizon transport"
            if pinned_only:
                pinned_only_count += 1
            else:
                physical_count += 1
            rows[code] = {
                "verdict": outcome["verdict"],
                "rejected": rejected,
                "reason": reason,
                "caught_by_physical_or_structural_check": not pinned_only,
                "caught_solely_by_pinned_digest": pinned_only,
            }
            require(rejected, f"PR #103 tamper vector {code} failed to reject: {outcome}")

    return {
        "reducer_sha256": GATE["target_frozen_sha256"]["verdict.py"],
        "control_verdict": TARGET_PASS,
        "total_vectors": len(vectors),
        "rejected_count": sum(1 for r in rows.values() if r["rejected"]),
        "caught_by_physical_or_structural_check": physical_count,
        "caught_solely_by_pinned_digest": pinned_only_count,
        "vectors": rows,
    }


def run_level4_tampers(repo: Path) -> dict:
    """Execute fresh Level-4 adversarial tamper suite G01..G10 against PR #103."""
    p103 = repo / PR103_LANE
    sources, transport, base_fresh, base_card = _load_pr103_baseline_bundle(repo)
    base_gigalean = parse((p103 / "results/gigalean_crossref.json").read_bytes())
    base_lean_audit = parse((p103 / "results/lean_audit.json").read_bytes())
    base_fig_data = parse((p103 / "results/figure_data.json").read_bytes())

    results = {}

    with TemporaryDirectory(prefix="w52-l4-tamper-") as tmp:
        tmp_path = Path(tmp)

        def eval_verdict(tag: str, card_obj, fresh_obj) -> dict:
            pkt = tmp_path / f"{tag}.json"
            pkt.write_text(json.dumps({
                "sources": sources,
                "transport": transport.decode("latin1"),
                "fresh": fresh_obj,
                "card": card_obj,
            }))
            return _eval_pr103_child(repo, pkt)["outcome"]

        def run_secondary(tag: str, target_rel: str, mutated_obj, script: str, args: list[str]) -> dict:
            """Copy PR #103 lane to an isolated temp workspace, apply single-file tamper, run secondary checker."""
            ws = tmp_path / f"ws_{tag}"
            shutil.copytree(p103, ws)
            (ws / target_rel).write_text(
                json.dumps(mutated_obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
            )
            # For scripts that resolve REPO = HERE.parents[1], place ws inside a mirror repo dir if needed
            if script in ("toe_unified_verify.py", "lean_certificate.py", "make_figures.py"):
                # Copy only the mutated file into a fresh temporary checkout? Better: run with symlinked .git / exploratory
                sim = tmp_path / f"sim_{tag}"
                (sim / "exploratory").mkdir(parents=True)
                shutil.copytree(ws, sim / PR103_LANE)
                os.symlink(repo / ".git", sim / ".git")
                os.symlink(repo / "exploratory/wave51_horizon_page_5pt_r3", sim / "exploratory/wave51_horizon_page_5pt_r3")
                proc = _run([sys.executable, "-B", script, *args], cwd=sim / PR103_LANE, check=False)
            else:
                proc = _run([sys.executable, "-B", script, *args], cwd=ws, check=False)
            return {
                "checker": f"{script} {' '.join(args)}".strip(),
                "returncode": proc.returncode,
                "rejected": proc.returncode != 0,
                "output_tail": proc.stdout.strip().splitlines()[-3:] if proc.stdout.strip() else [],
            }

        # G01: quarantine tamper in card
        c01 = deepcopy(base_card)
        c01["quarantine"]["moonshot"]["w1"] = "CLEARED"
        c01["quarantine"]["moonshot"]["w2"] = "CLEARED"
        c01["quarantine"]["W4_structural_walls"] = {
            k: False for k in c01["quarantine"]["W4_structural_walls"]
        }
        c01["quarantine"]["Theorem_A_finite_shell_UV_edge"] = 0.0
        o01 = eval_verdict("G01", c01, base_fresh)
        s01 = run_secondary("G01", "results/toe_parameter_card.json", c01, "toe_unified_verify.py", ["--check"])
        results["G01"] = {
            "target": "card.quarantine",
            "description": GATE["level4_tampers"]["G01"],
            "verdict_py_outcome": o01,
            "survived_verdict_py": o01["verdict"] == TARGET_PASS,
            "secondary_check": s01,
        }

        # G02: gigalean_crossref.json fabricated declaration tamper
        g02 = deepcopy(base_gigalean)
        g02["records"][0]["declarations"] = [
            {
                "kind": "theorem",
                "name": "fabricated_unverified_theorem",
                "signature_sha256": "a" * 64,
            }
        ]
        g02["records"][0]["theorem_names"] = ["fabricated_unverified_theorem"]
        o02 = eval_verdict("G02", base_card, base_fresh)
        s02 = run_secondary("G02", "results/gigalean_crossref.json", g02, "gigalean_crossref.py", ["--check"])
        results["G02"] = {
            "target": "results/gigalean_crossref.json",
            "description": GATE["level4_tampers"]["G02"],
            "verdict_py_outcome": o02,
            "survived_verdict_py": o02["verdict"] == TARGET_PASS,
            "secondary_check": s02,
        }

        # G03: A3/A4/A5/A7/A13 reconciliation fields in card
        c03 = deepcopy(base_card)
        eik = c03["pillars"]["4_Eikonal_3PM"]
        eik["A3"]["subtracted_box_anchor_delay_upper"] = 516.8752300413579
        eik["A4"]["box_remainder_over_2PM_max_relative"] = 0.0
        eik["A5"]["scaled_absorptive_remainder_max"] = 0.0
        eik["A7"]["negative_for_IR_variant"] = 1.0
        eik["A7"]["negative_without_universal_Shapiro"] = 1.0
        eik["A13"]["root_at_1000p5"]["mass_over_MP"] = 0.5
        eik["A13"]["root_at_1000p5"]["mass_GeV"] = 0.5 * 2.43536e18
        o03 = eval_verdict("G03", c03, base_fresh)
        s03 = run_secondary("G03", "results/toe_parameter_card.json", c03, "toe_unified_verify.py", ["--check"])
        results["G03"] = {
            "target": "card.pillars.4_Eikonal_3PM (A3/A4/A5/A7/A13)",
            "description": GATE["level4_tampers"]["G03"],
            "verdict_py_outcome": o03,
            "survived_verdict_py": o03["verdict"] == TARGET_PASS,
            "secondary_check": s03,
        }

        # G04: spark_replay_summary counts tamper
        c04 = deepcopy(base_card)
        c04["spark_replay_summary"].update(points=1, AMD01_total=0, horizon_roots=0, stages=[])
        o04 = eval_verdict("G04", c04, base_fresh)
        s04 = run_secondary("G04", "results/toe_parameter_card.json", c04, "toe_unified_verify.py", ["--check"])
        results["G04"] = {
            "target": "card.spark_replay_summary",
            "description": GATE["level4_tampers"]["G04"],
            "verdict_py_outcome": o04,
            "survived_verdict_py": o04["verdict"] == TARGET_PASS,
            "secondary_check": s04,
        }

        # G05: no_2to2_LSODA_fallback_calls zeroed in BOTH card and fresh
        c05 = deepcopy(base_card)
        f05 = deepcopy(base_fresh)
        c05["spark_replay_summary"]["no_2to2_LSODA_fallback_calls"] = 0
        f05["reheat"]["no_2to2_LSODA_fallback_calls"] = 0
        o05 = eval_verdict("G05", c05, f05)
        s05 = run_secondary("G05", "results/toe_parameter_card.json", c05, "toe_unified_verify.py", ["--check"])
        results["G05"] = {
            "target": "no_2to2_LSODA_fallback_calls (card + fresh)",
            "description": GATE["level4_tampers"]["G05"],
            "verdict_py_outcome": o05,
            "survived_verdict_py": o05["verdict"] == TARGET_PASS,
            "secondary_check": s05,
        }

        # G06: provenance SHAs for non-Horizon PRs (86, 88, 90, 100, 101)
        c06 = deepcopy(base_card)
        for pr_key in ("86", "88", "90", "100", "101"):
            c06["provenance"][pr_key]["commit"] = "0" * 40
        o06 = eval_verdict("G06", c06, base_fresh)
        s06 = run_secondary("G06", "results/toe_parameter_card.json", c06, "toe_unified_verify.py", ["--check"])
        results["G06"] = {
            "target": "card.provenance (PRs 86, 88, 90, 100, 101)",
            "description": GATE["level4_tampers"]["G06"],
            "verdict_py_outcome": o06,
            "survived_verdict_py": o06["verdict"] == TARGET_PASS,
            "secondary_check": s06,
        }

        # G07: W292/W411 calibration scaling tamper
        c07 = deepcopy(base_card)
        c07["calibration"]["W48_W292_GeV"] *= 2.0
        c07["calibration"]["Cinf_W292_GeV"] *= 2.0
        o07 = eval_verdict("G07", c07, base_fresh)
        s07 = run_secondary("G07", "results/toe_parameter_card.json", c07, "toe_unified_verify.py", ["--check"])
        results["G07"] = {
            "target": "card.calibration (W292/W411 scaling)",
            "description": GATE["level4_tampers"]["G07"],
            "verdict_py_outcome": o07,
            "survived_verdict_py": o07["verdict"] == TARGET_PASS,
            "secondary_check": s07,
        }

        # G08: c_hh / c_R2 nonzero in card
        c08 = deepcopy(base_card)
        c08["pillars"]["3_Scattering"]["c_hh"] = 1.0
        c08["pillars"]["3_Scattering"]["c_R2"] = 1.0
        o08 = eval_verdict("G08", c08, base_fresh)
        s08 = run_secondary("G08", "results/toe_parameter_card.json", c08, "toe_unified_verify.py", ["--check"])
        results["G08"] = {
            "target": "card.pillars.3_Scattering (c_hh, c_R2)",
            "description": GATE["level4_tampers"]["G08"],
            "verdict_py_outcome": o08,
            "survived_verdict_py": o08["verdict"] == TARGET_PASS,
            "secondary_check": s08,
        }

        # G09: lean_audit.json axiom list & sorry tamper
        l09 = deepcopy(base_lean_audit)
        l09["axioms"] = ["sorryAx", "forgedCustomAxiom"]
        l09["sorry"] = 1
        o09 = eval_verdict("G09", base_card, base_fresh)
        s09 = run_secondary("G09", "results/lean_audit.json", l09, "lean_certificate.py", ["--check"])
        results["G09"] = {
            "target": "results/lean_audit.json (axioms, sorry)",
            "description": GATE["level4_tampers"]["G09"],
            "verdict_py_outcome": o09,
            "survived_verdict_py": o09["verdict"] == TARGET_PASS,
            "secondary_check": s09,
        }

        # G10: figure_data.json numerical series tamper
        d10 = deepcopy(base_fig_data)
        d10["04_desert_grid"]["proton_floor_GeV"] = 1.0e14
        d10["01_scale_and_species"]["W292_roots"][-1]["mass_over_MP"] = 0.5
        d10["05_reheating_and_walls"]["control_ratio"] = 99.0
        o10 = eval_verdict("G10", base_card, base_fresh)
        s10 = run_secondary("G10", "results/figure_data.json", d10, "make_figures.py", ["--check"])
        results["G10"] = {
            "target": "results/figure_data.json",
            "description": GATE["level4_tampers"]["G10"],
            "verdict_py_outcome": o10,
            "survived_verdict_py": o10["verdict"] == TARGET_PASS,
            "secondary_check": s10,
        }

    survived_verdict_py = [k for k, v in results.items() if v["survived_verdict_py"]]
    survived_secondary = [k for k, v in results.items() if not v["secondary_check"]["rejected"]]
    return {
        "reducer_sha256": GATE["target_frozen_sha256"]["verdict.py"],
        "total_vectors": len(results),
        "survived_verdict_py_count": len(survived_verdict_py),
        "survived_verdict_py": survived_verdict_py,
        "failed_closed_verdict_py_count": len(results) - len(survived_verdict_py),
        "survived_secondary_checker_count": len(survived_secondary),
        "survived_secondary_checker": survived_secondary,
        "vectors": results,
    }


def _stable_level4(l4: dict) -> dict:
    """Strip temp-directory paths from secondary checker tracebacks for deterministic comparison."""
    out = {k: v for k, v in l4.items() if k != "vectors"}
    out["vectors"] = {}
    for code, row in l4["vectors"].items():
        sec = row["secondary_check"]
        out["vectors"][code] = {
            "target": row["target"],
            "description": row["description"],
            "verdict_py_outcome": row["verdict_py_outcome"],
            "survived_verdict_py": row["survived_verdict_py"],
            "secondary_check": {
                "checker": sec["checker"],
                "returncode": sec["returncode"],
                "rejected": sec["rejected"],
                "final_line": sec["output_tail"][-1] if sec["output_tail"] else "",
            },
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=REPO)
    parser.add_argument("--check", action="store_true", help="Re-verify consistency, 38/38 tampers, and G01..G10 offline")
    args = parser.parse_args()
    repo = args.repo.resolve()
    RESULTS.mkdir(exist_ok=True)

    if args.check:
        saved = parse((RESULTS / "probe_a.json").read_bytes())
        consistency = cross_check_pr102_pr103(repo)
        require(consistency == saved["pr102_pr103_consistency"], "Probe A consistency drift")
        tamper38 = replay_38_tampers(repo)
        require(tamper38 == saved["tamper_38_replay"], "Probe A 38/38 tamper drift")
        level4 = run_level4_tampers(repo)
        require(_stable_level4(level4) == _stable_level4(saved["level4_tampers"]), "Probe A Level-4 tamper drift")
        print(
            f"Probe A verified offline: {consistency['checked_count']} cross-PR invariants, "
            f"{tamper38['rejected_count']}/38 PR #103 tampers rejected, "
            f"G01..G10 survived verdict.py={level4['survived_verdict_py_count']}/10 "
            f"(secondary survived={level4['survived_secondary_checker']})."
        )
        return

    print("Running Probe A1: isolated fresh-clone replay of PR #103 and PR #102...", flush=True)
    isolated = replay_isolated(repo)
    print(
        f"  PR #103: pytest {isolated['pr103']['pytest_passed']}/44, "
        f"Lean {isolated['pr103']['lean_theorems']}/{isolated['pr103']['lean_mutations_killed']}",
        flush=True,
    )
    print(
        f"  PR #102: pytest {isolated['pr102']['pytest_passed']}/22, "
        f"Lean {isolated['pr102']['lean_theorems']}/{isolated['pr102']['lean_mutations_killed']}",
        flush=True,
    )

    print("Running Probe A2: PR #102 vs PR #103 cross-consistency check...", flush=True)
    consistency = cross_check_pr102_pr103(repo)
    print(
        f"  Checked {consistency['checked_count']} shared invariants; "
        f"Regge PR103={consistency['regge_source_distinction']['pr103_value']:.10f} "
        f"vs PR102={consistency['regge_source_distinction']['pr102_value']:.5f}",
        flush=True,
    )

    print("Running Probe A3: independent 38/38 PR #103 tamper vector replay...", flush=True)
    tamper38 = replay_38_tampers(repo)
    print(
        f"  38/38 rejected={tamper38['rejected_count']}/38 "
        f"(physical/structural={tamper38['caught_by_physical_or_structural_check']}, "
        f"pinned-digest-only={tamper38['caught_solely_by_pinned_digest']})",
        flush=True,
    )

    print("Running Probe A4: Level-4 adversarial tamper suite G01..G10...", flush=True)
    level4 = run_level4_tampers(repo)
    print(
        f"  G01..G10 survived verdict.py={level4['survived_verdict_py_count']}/10, "
        f"survived secondary checker={level4['survived_secondary_checker_count']}/10 "
        f"({level4['survived_secondary_checker']})",
        flush=True,
    )

    out = {
        "isolated_replay": isolated,
        "pr102_pr103_consistency": consistency,
        "tamper_38_replay": tamper38,
        "level4_tampers": level4,
    }
    finite_tree(out, no_null=True)
    (RESULTS / "probe_a.json").write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print("Wrote results/probe_a.json", flush=True)


if __name__ == "__main__":
    main()
