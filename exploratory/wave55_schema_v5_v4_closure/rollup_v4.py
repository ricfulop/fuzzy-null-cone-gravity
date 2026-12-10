"""Reconcile all 20 merged PRs (PR #103 through PR #122) programmatically from Git blobs."""
from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess

from verdict import (
    DESIGN,
    HERE,
    ROLLUP_PASS,
    SCHEMA_PASS,
    canonical,
    digest,
    dump_json,
    finite_tree,
    parse,
    reduce_master_rollup_v4,
    require,
    to_decimal,
    verify_gigalean_payload_v4,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"
BASE = DESIGN["rollup"]["base"]
PRS = {int(k): (v["commit"], v["lane"]) for k, v in DESIGN["rollup"]["prs"].items()}
EXCLUDED = tuple(DESIGN["forbidden_ancestors"])


def git(*args: str, repo: Path = REPO) -> bytes:
    return subprocess.check_output(["git", *args], cwd=repo)


def git_has_commit(sha: str, repo: Path = REPO) -> bool:
    return subprocess.run(
        ["git", "cat-file", "-e", f"{sha}^{{commit}}"],
        cwd=repo,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    ).returncode == 0


def archive(pr: int, rel: str, repo: Path = REPO) -> bytes:
    sha, lane = PRS[pr]
    return git("show", f"{sha}:exploratory/{lane}/{rel}", repo=repo)


def doc(pr: int, rel: str, repo: Path = REPO):
    return json.loads(archive(pr, rel, repo=repo))


def result(pr: int, name: str, repo: Path = REPO):
    return doc(pr, f"results/{name}.json", repo=repo)


def selected_paths(pr: int, repo: Path = REPO):
    sha, lane = PRS[pr]
    prefix = f"exploratory/{lane}/"
    touched = git("diff-tree", "--no-commit-id", "--name-only", "-r", sha, "--", prefix, repo=repo)
    for path in touched.decode().splitlines():
        rel = path.removeprefix(prefix)
        if (
            rel.startswith(("results/", "data/"))
            or rel in ("report.md", "design_gate.json", "review_sha256.json", "source_register.json")
            or rel.endswith(".lean")
            or (pr == 109 and rel == "amplitude.py")
            or (pr in (110, 111, 114, 121) and rel.endswith((".tex", ".md", ".pdf", ".json")))
        ):
            yield rel


def artifact_manifest(repo: Path = REPO) -> dict[str, dict[str, str]]:
    return {
        str(pr): {rel: sha256(archive(pr, rel, repo=repo)).hexdigest() for rel in sorted(selected_paths(pr, repo=repo))}
        for pr in sorted(PRS)
    }


def reconciled_lean_ledger(new_count: int, repo: Path = REPO) -> dict:
    """First-parent Lean source declaration census across PR #103..#122, excluding artifacts/."""
    old = git("rev-parse", f"{PRS[103][0]}^", repo=repo).decode().strip()
    checkpoints = [("before_103", old)] + [(str(pr), PRS[pr][0]) for pr in sorted(PRS)]
    theorem_re = re.compile(rb"^\s*(?:(?:private|protected|noncomputable)\s+)?(?:theorem|lemma)\s", re.M)
    per_pr = {}
    previous = 0
    for label, sha in checkpoints:
        hits = subprocess.run(
            [
                "git", "grep", "-I", "-c", "-E",
                "^[[:space:]]*((private|protected|noncomputable)[[:space:]]+)?(theorem|lemma)[[:space:]]",
                sha, "--", "*.lean", ":!artifacts/**",
            ],
            cwd=repo,
            capture_output=True,
            check=True,
            text=True,
        )
        count = sum(int(line.rsplit(":", 1)[1]) for line in hits.stdout.splitlines())
        per_pr[label] = {
            "sha": sha,
            "source_theorems": count,
            "delta": (count - previous) if previous else 0,
        }
        previous = count

    own_lean_sources = {
        str(pr): sum(
            len(theorem_re.findall(archive(pr, rel, repo=repo)))
            for rel in selected_paths(pr, repo=repo)
            if rel.endswith(".lean")
        )
        for pr in sorted(PRS)
    }
    before_103 = per_pr["before_103"]["source_theorems"]
    at_120 = per_pr["120"]["source_theorems"]
    delta_103_to_120 = at_120 - before_103
    delta_121 = per_pr["121"]["delta"]
    delta_122 = per_pr["122"]["delta"]
    base = per_pr["122"]["source_theorems"]
    hist_delta = DESIGN["rollup"]["lean_census_contract"]["historical_unmerged_entry_delta"]
    hist_tally = base + hist_delta
    return {
        "method": "Anchored theorem/lemma declaration census at first-parent commits (PR #103..#122), excluding artifacts/.",
        "before_103": before_103,
        "delta_103_to_120": delta_103_to_120,
        "at_120": at_120,
        "delta_121": delta_121,
        "delta_122": delta_122,
        "base": base,
        "historical_unmerged_entry_delta": hist_delta,
        "historical_ledger_tally": hist_tally,
        "new": new_count,
        "total": base + new_count,
        "historical_ledger_tally_plus_new": hist_tally + new_count,
        "checkpoint_totals": per_pr,
        "owned_added_source_counts": own_lean_sources,
        "pr_delta_reconciles": all(per_pr[str(pr)]["delta"] == own_lean_sources[str(pr)] for pr in sorted(PRS)),
    }


def build_master_rollup(repo: Path = REPO, *, pin_manifest: bool = False) -> dict:
    audit_v4 = parse((RESULTS / "schema_v5_v4_audit.json").read_bytes())
    lean_v4 = parse((RESULTS / "lean_audit.json").read_bytes())
    gl_raw = (RESULTS / "gigalean_pins_v5.json").read_bytes()
    gl_doc = parse(gl_raw)
    gl_summary = verify_gigalean_payload_v4(gl_doc)

    fresh_manifest = artifact_manifest(repo=repo)
    manifest_path = RESULTS / "artifact_pins.json"
    if pin_manifest:
        RESULTS.mkdir(exist_ok=True)
        manifest_path.write_bytes(dump_json(fresh_manifest))
    committed_manifest = json.loads(manifest_path.read_bytes())

    first_parent = set(git("rev-list", "--first-parent", BASE, repo=repo).decode().splitlines())
    all_ancestors = set(git("rev-list", BASE, repo=repo).decode().splitlines())

    verified_prs = [
        pr for pr, (sha, _) in sorted(PRS.items())
        if git_has_commit(sha, repo=repo)
        and sha in first_parent
        and git("show", "-s", "--format=%s", sha, repo=repo).decode().strip().endswith(f"(#{pr})")
        and fresh_manifest[str(pr)]
        and fresh_manifest[str(pr)] == committed_manifest.get(str(pr))
    ]

    def pin_matches(item):
        raw = git("show", f"{item['commit']}:{item['path']}", repo=repo)
        return sha256(raw).hexdigest() == item["sha256"]

    nested_pins = result(103, "evidence", repo=repo)["sources"]
    artifacts_ok = fresh_manifest == committed_manifest and all(map(pin_matches, nested_pins.values()))

    forbidden_checks = {}
    for sha in EXCLUDED:
        if git_has_commit(sha, repo=repo):
            res = subprocess.run(["git", "merge-base", "--is-ancestor", sha, BASE], cwd=repo)
            require(res.returncode in (0, 1), f"ancestry probe failed for {sha}")
            unreachable = (res.returncode == 1) and (sha not in all_ancestors)
        else:
            require(
                git("rev-parse", "--is-shallow-repository", repo=repo).strip() == b"false",
                "cannot verify unavailable ancestor in a shallow repository",
            )
            unreachable = sha not in all_ancestors
        forbidden_checks[sha] = {
            "unreachable_from_base": unreachable,
            "unreachable_from_first_parent": sha not in first_parent,
        }
    custody = all(
        row["unreachable_from_base"] and row["unreachable_from_first_parent"]
        for row in forbidden_checks.values()
    )

    groups: dict[str, bool] = {"git_custody": custody, "artifact_digests": artifacts_ok}
    claims: dict[str, dict] = {}

    def register(name: str, values: dict, checks: dict[str, bool]):
        groups[name] = all(checks.values())
        claims[name] = {"invariants": values, "checks": checks}

    # 1. Finish Line A (#103, #104)
    a = result(103, "toe_parameter_card", repo=repo)
    u = a["uv_spectrum"]
    h = a["pillars"]["2_Horizon_Page"]
    finish = {
        "W": u["W"], "gstar": u["gstar_UV"], "supertrace": u["supertrace_UV"], "ndw": u["N_DW"],
        "inherited_area": h["inherited_A_min_ellP2"], "recalibrated_area": h["recalibrated_W48_A_min_ellP2"],
    }
    register("finish_a", finish, {
        "spectrum": (u["W"], u["gstar_UV"], u["supertrace_UV"], u["N_DW"]) == (411, 186, -129, 1),
        "calibrations_rounded": tuple(round(x / 1e6, 3) for x in (finish["inherited_area"], finish["recalibrated_area"])) == (1.164, 1.177),
        "pinned_finish_line": result(103, "evidence", repo=repo)["verdict"] == "PINNED_FINISH_LINE_A_VERIFIED",
        "parameter_digest_cross_reference": a["parameter_sha256"] == result(103, "evidence", repo=repo)["parameter_sha256"],
        "audit": result(104, "verdict", repo=repo)["verdict"] == "AMENDED",
    })

    # 2. Boundary 5 (#105, #106)
    b5 = result(105, "regulator_dictionary_packet", repo=repo)
    names = b5["regulators"]["definitions"]
    gaunt = result(106, "independent", repo=repo)["A"]["counterexamples"]["L2_quartic_P2"]
    amendments5 = result(106, "classification", repo=repo)["material_amendments"]
    register("boundary_5", {"definitions": names, "L2_quartic": gaunt, "amendments": amendments5}, {
        "dictionary": (
            list(names) == ["R1", "R2", "R3", "R4"] and not b5["regulators"]["equated_pairs"]
            and "Galerkin" in names["R1"]["role"] and "Gaunt" in names["R2"]["role"]
            and [d["flow_sign_dlog_dlogE"] for d in names.values()] == [0, 0, 1, -2]
        ),
        "projection_defect": Fraction(gaunt["missing"]) == Fraction(36, 1225),
        "parenthesization": any("Balanced half-products and iterated binary products" in x for x in amendments5),
        "audit": "**Verdict: AMENDED.**" in archive(106, "report.md", repo=repo).decode(),
    })

    # 3. Boundary 4 (#107, #109, #113, #115, #120, #122, plus v4) — exact wording & full-precision Decimal bounds
    d120 = doc(120, "design_gate.json", repo=repo)
    anchors = d120["b4_pinned_anchors"]
    primary = anchors["pr107"]
    independent = anchors["pr109"]
    level6 = result(115, "level6", repo=repo)
    a4_dec = max(Decimal(repr(x["pillar_B4a"]["unified_max_evr_vs_evd"])) for x in anchors.values())
    a4mp_dec = max(Decimal(repr(x["pillar_B4a"]["unified_max_rel_vs_mp60"])) for x in anchors.values())
    page = max(max(x["pillar_B4b"]["max_spreads"].values()) for x in anchors.values())
    b4 = result(109, "spark_supplement", repo=repo)["data"]
    regge = [s for row in b4["regge"]["rows"] for s in row["dressed_slopes"]]
    core_amplitudes = result(109, "spark_core", repo=repo)["data"]["amplitudes"]
    ward = core_amplitudes["ward_diffeo_max"]
    amplitude_source = archive(109, "amplitude.py", repo=repo).decode()
    leg_match = re.search(r"word = tuple\(range\((\d+)\)\)", amplitude_source)
    legs = int(leg_match[1]) if leg_match else None
    report109 = archive(109, "report.md", repo=repo).decode()
    revisions = [result(pr, "toe_parameter_card_v5", repo=repo).get("schema_revision", 1) for pr in (107, 113, 120)] + [4]
    core109 = result(109, "spark_core", repo=repo)["data"]
    b4_payloads = {
        "pr107": [result(107, name, repo=repo) for name in ("b4a_blas_svd", "b4b_page_invariants", "b4c_klt_6pt")],
        "pr109": [core109["horizon"], core109["page"], result(109, "counterfactuals", repo=repo)["substituted_b4c"]],
    }
    b4_invariants = {
        "amplitude_external_legs": legs,
        "amplitude_kinematic_points": core_amplitudes["kinematic_points"],
        "blas_max_abs": float(a4_dec),
        "blas_max_abs_exact_decimal": str(a4_dec),
        "blas_max_abs_bound": "1.15e-23",
        "dressed_regge_count": len(regge),
        "max_dressed_regge": max(regge),
        "open_scope_boundaries": ["eight_external_legs_mhv_nmhv"],
        "page_max_spread": page,
        "reference_max_rel": float(a4mp_dec),
        "reference_max_rel_exact_decimal": str(a4mp_dec),
        "reference_max_rel_bound": "3.81e-16",
        "rotations_per_family": primary["pillar_B4b"]["total_rotated_pairs"],
        "schema_revisions": revisions,
        "ward_max": ward,
    }
    b4_checks = {
        "pinned_b4a_b4b_b4c": all(
            digest(canonical(x)) == anchors[family][f"b4{part}_semantic_sha256"]
            for family, data in b4_payloads.items() for part, x in zip("abc", data)
        ),
        "full_precision_blas_bounds": (
            a4_dec == Decimal("1.1431894559424265e-23")
            and a4_dec <= Decimal("1.15e-23")
            and a4mp_dec == Decimal("3.8044853542151907e-16")
            and a4mp_dec <= Decimal("3.81e-16")
            and all(
                x["pillar_B4a"]["max_svd_unitarity_defect"] < 1e-14
                and x["pillar_B4a"]["mpmath_dps"] == 60
                for x in anchors.values()
            )
        ),
        "page": page <= 7.42e-14 and all(x["pillar_B4b"]["total_rotated_pairs"] == 512 for x in anchors.values()),
        "hamiltonian_protocol_control": "I reversed the first two emission swaps at fixed Hamiltonian" in report109,
        "six_point_ward": legs == 6 and ward <= 1e-20 and independent["pillar_B4c"]["ward_u1_max"] <= 1e-20,
        "six_external_legs_eight_kinematic_configs": (
            legs == 6 and core_amplitudes["kinematic_points"] == 8 and "in MHV and NMHV" in report109
        ),
        "eight_external_legs_mhv_nmhv": legs == 8,
        "regge": (
            len(regge) == b4["regge"]["multi_regge_slopes"] == 192
            and max(regge) == b4["regge"]["multi_regge_max_slope"] < 2
            and round(max(regge), 9) == 1.999090205
        ),
        "lineage_v1_to_v4": revisions == [1, 2, 3, 4] and len(level6["rows"]) == 39,
    }
    # Note: eight_external_legs_mhv_nmhv is explicitly kept open (False), NOT required to be True for boundary_4 reconciliation.
    b4_required_checks = {k: v for k, v in b4_checks.items() if k != "eight_external_legs_mhv_nmhv"}
    groups["boundary_4"] = all(b4_required_checks.values()) and (b4_checks["eight_external_legs_mhv_nmhv"] is False)
    claims["boundary_4"] = {"invariants": b4_invariants, "checks": b4_checks}

    # 4. Boundary 3 (#108, #118)
    conv = result(118, "probe2_unresolved", repo=repo)["comparisons"]["10176_s64_to_20352_s64"]
    a13 = result(118, "probe3_a13", repo=repo)
    horner = a13["digamma_shortcut_mpmath_audit"]
    disk = {x["energy"]: x for x in result(118, "probe4_disk", repo=repo)}
    logs = {e: disk[e]["contours"]["displaced_015"]["log_abs"] for e in (625, 1600)}
    secants = {k: (logs[1600][k] - v) / math.log(1600 / 625) for k, v in logs[625].items()}
    b3_target = result(108, "verdict", repo=repo)
    loop = b3_target["evidence"]["loop"]
    register("boundary_3", {
        "max_anchor_error": conv["max_resolution"], "resolved_anchors": conv["resolved_count_1e6"],
        "S1600_dps": disk[1600]["dps"], "disk_secants": secants,
        "a13_rows": len(a13["audit_alpha_rows"]), "horner": {k: v for k, v in horner.items() if k != "probes"},
    }, {
        "open_cut_scope": (
            b3_target["verdict"] == "BOUNDARY3_PARTIALLY_SCOPED"
            and all(loop[key] is False for key in (
                "s_cut", "crossed_u_cut", "complete_two_body_projectors",
                "fixed_dispersive_subtractions", "triangle_matching",
            ))
        ),
        "horner": (
            horner["probe_count"] == 26 and horner["min_rel_err_pr108_buggy_horner"] > 0.999
            and horner["max_rel_err_digamma_hurwitz_fixed_horner"] < 7.42e-12
        ),
        "anchors": conv["resolved_count_1e6"] == len(conv["anchors"]) == 8 and conv["max_resolution"] <= 1.68e-14,
        "disk": (
            disk[1600]["dps"] == 160 and len(secants) == 5
            and round(min(secants.values()), 4) == 1.1567 and round(max(secants.values()), 4) == 1.8262
        ),
        "a13": len(a13["audit_alpha_rows"]) == 6 and any(x["alpha"] == 1000.5 for x in a13["audit_alpha_rows"]),
        "audit": result(118, "classification", repo=repo)["verdict"] == "AMENDED",
    })

    # 5. Boundary 2 (#112, #117)
    b2 = result(117, "probe2_analysis", repo=repo)
    landmark = b2["base_grid_100_cell_comparison"]["landmarks_n24"]
    interior = landmark["g_cross_growing_interior_A23_N24_sharp"]["target"]
    top = landmark["g_cross_spectral_band_A23_N24_sharp"]["independent"]
    stress = b2["stress_test_n32"]
    slope = stress["profiles"]["sharp"]["slopes"]["gf_edge_secant_2p18_to_2p23"]
    amplification = stress["coarse_area_conditioning_diagnostic"]["N32_A1024_sharp_gf"]["noise_amplification_factor"]
    slab = result(117, "probe4_inv1_deformation", repo=repo)["inv1_slab"]["dimension"]
    report117 = archive(117, "report.md", repo=repo).decode()
    register("boundary_2", {
        "interior": interior, "top_shell": top, "n32_slope": slope,
        "conditioning_factor": amplification, "inv1_matter_dimension": slab,
        "complement_bound_ratio": "D_G / (D_G - D_int)", "growing_interior_asymptotic": "N/6",
    }, {
        "interior_split": float(f"{interior:.1e}") == 1.4e-12 and round(top, 2) == 164.95,
        "perturbative_and_coarse": round(slope, 2) == -2 and float(f"{amplification:.2e}") == 2.77e19,
        "trace_obstruction": (
            slab == 480 and "D_G - D_{\\text{int}}" in report117
            and "exact global minimum" in report117 and r"\sim \frac{N}{6}" in report117
        ),
        "scoped": (
            result(112, "summary", repo=repo)["verdict"] == "BOUNDARY2_PARTIALLY_SCOPED"
            and "**Frozen Task-0 Verdict: `AMENDED`.**" in report117
        ),
    })

    # 6. Boundary 1 (#116, #119)
    historical_b1 = result(116, "verdict", repo=repo)
    compact = result(119, "spark_results", repo=repo)["payload"]["spectrum"]["compact"]
    extended = result(119, "spark_results_supplement", repo=repo)["payload"]["supplement"]["extended_schwinger"]
    cancellation = {str(x["tau2"]): x["cancellation_dex"] for x in extended if x["n"] == 1400}
    match = Fraction(-129, compact["a0_base"]) * compact["a_half_base"]
    scope = result(119, "scope", repo=repo)
    barrow = scope["barrow"]["in_original_delta_interval"]
    wa = barrow["w0_wa"][1]
    models = historical_b1["b1b"]["models"]
    fit_count = len(models)
    passed = sum(x["desi_proj_dchi2"]["DESI_CMB_DESY5"] <= 6.18 for x in models.values())
    ir = historical_b1["b1a"]["log10_total_ir_leak_over_rhoL"]
    register("boundary_1", {
        "status": "GENUINELY_OPEN", "base_integral": compact["integral_x_first"],
        "cancellation_dex_at_level_1400": cancellation, "rescaled_half_level": str(match),
        "barrow_wa": wa, "ir_leak_dex_primary_benchmark": ir, "desy5_pass": passed, "desy5_tested": fit_count,
        "audit_outstanding": result(119, "verdict", repo=repo)["outstanding"],
    }, {
        "uv": (
            historical_b1["b1a"]["uv_div_cancelled"] and round(compact["integral_x_first"], 5) == -2228.75392
            and {k: round(v, 2) for k, v in cancellation.items()} == {"0.05": 61.35, "0.08": 33.98}
        ),
        "integrality_refutation": match == Fraction(-132096, 7) == Fraction(compact["rescaled_half"]),
        "barrow_refutation": round(wa, 5) == -0.01283 and 0 < barrow["delta"] < 1 and barrow["secant_wa"] < 0,
        "ir_and_fits": historical_b1["b1a"]["ir_decoupled"] and round(ir, 2) == 92.94 and passed == 0 and fit_count == 9,
        "scope": historical_b1["verdict"] == "BOUNDARY1_PARTIALLY_SCOPED" and result(119, "verdict", repo=repo)["verdict"] == "REFUTED",
    })

    # 7. Phase 2 (#110, #111, #114)
    prov = doc(114, "data/provenance_manifest.json", repo=repo)
    stage_files = {pr: [rel for rel in fresh_manifest[str(pr)] if rel.endswith("_ncqg_v2.tex")] for pr in (110, 111)}
    phase_figs = doc(114, "figures/figure_captions.json", repo=repo)
    staged = sorted(Path(rel).name for paths in stage_files.values() for rel in paths)
    blueprint = archive(110, "NCQG_SERIES_BLUEPRINT.md", repo=repo).decode()
    register("phase_2", {
        "dataset_count": len(prov["datasets"]), "figures": len(phase_figs),
        "staged_papers": staged, "storyboard_artifact": "NCQG_SERIES_BLUEPRINT.md",
    }, {
        "datasets": prov["dataset_count"] == len(prov["datasets"]) == 40,
        "generated_data_digests": all(
            sha256(archive(114, "data/" + Path(path).name, repo=repo)).hexdigest() == dgst
            for path, dgst in prov["generated_data_files_sha256"].items()
        ),
        "six_figures": len(phase_figs) == 6,
        "storyboard": "## The five papers" in blueprint and "## Figure allocation" in blueprint,
        "four_papers": staged == [f"paper{i}_ncqg_v2.tex" for i in range(1, 5)],
    })

    # 8. Paper V Staging (PR #121)
    rev121 = doc(121, "review_sha256.json", repo=repo)
    be121 = doc(121, "paper5_v2/figures/boundary_evidence.json", repo=repo)
    pr121_digests_ok = all(
        sha256(archive(121, rel, repo=repo)).hexdigest() == expected_sha
        for rel, expected_sha in rev121.items()
    )
    register("paper5_staging_pr121", {
        "commit": PRS[121][0],
        "review_sha256_entries": len(rev121),
        "staged_paper": "paper5_ncqg_v2.tex",
        "audited_tree_multiplicity": be121["finite"]["audited_tree_multiplicity"],
        "regulators": be121["regulators"],
        "lean_delta": 0,
    }, {
        "review_sha256_all_match": pr121_digests_ok and len(rev121) == 35,
        "paper5_tex_and_pdf_present": (
            "paper5_v2/paper5_ncqg_v2.tex" in rev121 and "paper5_v2/paper5_ncqg_v2.pdf" in rev121
        ),
        "boundary_evidence_consistent": (
            be121["finite"]["audited_tree_multiplicity"] == 6
            and be121["regulators"] == 4
            and be121["vacuum"]["fractional_count"] == "-132096/7"
            and be121["lorentz"]["matter_dimension"] == 480
        ),
    })

    # 9. Wave 55 Track 3 Cross-Family Level-7 Audit (PR #122)
    card122 = result(122, "toe_master_card_waves1_55", repo=repo)
    l7_122 = result(122, "schema_l7", repo=repo)
    lean122 = result(122, "lean_audit", repo=repo)
    register("wave55_track3_audit_pr122", {
        "commit": PRS[122][0],
        "prior_schema_verdict": card122["schema_verdict"],
        "prior_rollup_verdict": card122["rollup_verdict"],
        "prior_l7_outcomes": card122["schema_l7_outcomes"],
        "prior_lean_theorems_added": lean122["theorems"],
        "prior_lean_base_at_120": card122["lean_ledger"]["base"],
        "prior_lean_total_at_122": card122["lean_ledger"]["total"],
    }, {
        "pr122_verdicts_recorded": (
            card122["schema_verdict"] == "REFUTED"
            and card122["rollup_verdict"] == "MASTER_ROLLUP_NOT_VERIFIED"
            and card122["schema_l7_outcomes"] == {"holds": 23, "binding_gap": 2, "wrong_acceptance": 4}
        ),
        "pr122_lean_24_verified": (
            lean122["theorems"] == 24 and lean122["mutations_killed"] == 24 and lean122["axioms"] == []
        ),
        "pr122_wrong_acceptances_identified": sorted(
            r["id"] for r in l7_122["fixtures"] if r["outcome"] == "wrong_acceptance"
        ) == ["L7-14", "L7-16", "L7-17", "L7-29"],
        "pr122_decimal_gaps_identified": sorted(
            r["id"] for r in l7_122["fixtures"] if r["outcome"] == "binding_gap"
        ) == ["L7-05", "L7-18"],
    })

    # 10. Amendments & Refutations disclosure (all 8 cross-family audits PR #104..#122)
    disclosure = {
        "104": "AMENDED", "106": "AMENDED", "109": "REFUTED", "115": "REFUTED",
        "117": "AMENDED", "118": "AMENDED", "119": "REFUTED", "122": "REFUTED",
    }
    groups["amendments_and_refutations"] = all(
        label in archive(int(pr), "report.md", repo=repo).decode().splitlines()[2]
        for pr, label in disclosure.items()
    )
    claims["amendments_and_refutations"] = disclosure

    # 11. Reconciled Lean Source Census (PR #103..#122 + new Wave 55 Track 4 theorems)
    ledger = reconciled_lean_ledger(lean_v4["theorems"], repo=repo)
    groups["lean_ledger"] = (
        ledger["before_103"] == 8792
        and ledger["delta_103_to_120"] == 509
        and ledger["at_120"] == 9301
        and ledger["delta_121"] == 0
        and ledger["delta_122"] == 24
        and ledger["base"] == 9325
        and ledger["historical_unmerged_entry_delta"] == 18
        and ledger["historical_ledger_tally"] == 9343
        and ledger["new"] >= 24
        and ledger["total"] == ledger["base"] + ledger["new"]
        and ledger["pr_delta_reconciles"] is True
    )

    # 12. New Pure-Init Lean 4.36.0 Certificate
    groups["new_lean_certificates"] = (
        lean_v4["theorems"] >= 24
        and lean_v4["semantic_mutations_killed"] == lean_v4["theorems"]
        and lean_v4["axioms"] == []
        and lean_v4["external_imports"] == 0
        and lean_v4["sorry"] == 0
        and lean_v4["warnings"] == 0
    )

    # 13. Live Read-Only GigaLean Pins (12/12, 320 declarations, 0 VBM writes)
    groups["live_gigalean_pins"] = (
        gl_summary["verified_records"] == 12
        and gl_summary["total_declarations"] == 320
        and gl_summary["exact_head_count"] == 7
        and gl_summary["advanced_signature_preserved_count"] == 5
        and gl_summary["vbm_writes_performed"] == 0
    )

    # 14. Schema v5 v4 Closure
    rm = audit_v4["rejection_matrix"]
    cp = audit_v4["clean_physics_verification"]
    l7_out = audit_v4["level7_closure"]["outcomes"]
    groups["schema_v5_v4_closure"] = (
        audit_v4["schema_v5_baseline_verdict"] == SCHEMA_PASS
        and rm["legacy_total_rejected"] == 108
        and rm["level6_spelling_contracts_verified"] == 3
        and rm["combined_fortress_total"] == 137
        and l7_out == {"total": 29, "holds": 29, "wrong_acceptance": 0, "wrong_rejection": 0, "binding_gap": 0}
        and cp["pr107_b4_verdict"] == SCHEMA_PASS
        and cp["pr109_b4_verdict"] == SCHEMA_PASS
        and cp["pr107_cli_verdict"] == SCHEMA_PASS
        and cp["pr109_cli_verdict"] == SCHEMA_PASS
    )

    v1_audit = result(107, "pillar_h_hardening", repo=repo)
    v1_count = (
        v1_audit["level4_closure"]["rejected_by_verdict_py"]
        + v1_audit["pr103_38_tamper_closure"]["rejected"]
        + sum(x["rejected"] for x in v1_audit["gigalean_g02_self_test"].values())
    )
    v2_count = result(113, "schema_v5_r2_audit", repo=repo)["rejection_matrix"]["total_rejected"]
    v3_count = result(120, "schema_v5_r3_audit", repo=repo)["rejection_matrix"]["total_rejected"]

    rollup_v = reduce_master_rollup_v4(
        groups,
        verified_prs,
        ledger,
        boundary_4_invariants=b4_invariants,
        boundary_4_checks=b4_checks,
        schema_v4_verdict=audit_v4["schema_v5_baseline_verdict"],
        level7_outcomes=l7_out,
    )

    card = {
        "scope": "Waves 1-55 reconciled Master Rollup across all 20 merged PRs (PR #103..#122) and Schema v5 v4 closure",
        "track": DESIGN["track"],
        "base": BASE,
        "pinned_prs": {str(pr): PRS[pr][0] for pr in sorted(PRS)},
        "verified_prs": verified_prs,
        "artifact_pin_count": sum(len(v) for v in fresh_manifest.values()),
        "nested_finish_line_source_pin_count": len(nested_pins),
        "forbidden_ancestor_custody": forbidden_checks,
        "schema_v4_verdict": audit_v4["schema_v5_baseline_verdict"],
        "schema_fortress_progression": {"v1": v1_count, "v2": v2_count, "v3": v3_count, "v4": rm["combined_fortress_total"]},
        "schema_v4_rejection_matrix": rm,
        "schema_l7_v4_outcomes": l7_out,
        "rollup_verdict": rollup_v,
        "rollup_groups": groups,
        "claims": claims,
        "lean_ledger": ledger,
        "gigalean_summary": gl_summary,
        "gigalean_pins_file_sha256": digest(gl_raw),
    }
    finite_tree(card, no_null=True)
    return card


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo = args.repo.resolve()

    card = build_master_rollup(repo=repo, pin_manifest=not args.check)
    require(card["rollup_verdict"] == ROLLUP_PASS, f"Master Rollup failed: {card['rollup_groups']}")
    out_path = RESULTS / "toe_master_card_waves1_55_v4.json"
    encoded = dump_json(card)
    if args.check:
        require(out_path.read_bytes() == encoded, "toe_master_card_waves1_55_v4.json drift")
    else:
        out_path.write_bytes(encoded)

    ld = card["lean_ledger"]
    print(
        f"Waves 1-55 Master Rollup {'verified' if args.check else 'built'}: "
        f"verdict={card['rollup_verdict']} | PRs={len(card['verified_prs'])}/20 (#103..#122) | "
        f"artifacts={card['artifact_pin_count']} (+{card['nested_finish_line_source_pin_count']} nested) | "
        f"Lean census={ld['before_103']}->{ld['at_120']}->{ld['base']}->{ld['total']} "
        f"(+{ld['historical_unmerged_entry_delta']} historical={ld['historical_ledger_tally']}) | "
        f"GigaLean={card['gigalean_summary']['verified_records']}/12 ({card['gigalean_summary']['total_declarations']} decls)."
    )


if __name__ == "__main__":
    main()
