"""Reconcile pinned scientific records. Measurements are read at their owning commits."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess

from verdict import DESIGN, rollup_verdict, schema_verdict

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BASE = DESIGN["base"]
RESULTS = HERE / "results"
PRS = {
    103: ("d72982ad3dec5f288629544fb86376539a8b541c", "wave52_toe_unified_verifier"),
    104: ("5687dc29cd4e69748a14efe7f4fa9e0e227b1315", "wave52_audit_x_toe_unified_verifier"),
    105: ("340f2f6bc5169b1c2772afa4fdf1d73e40c970ea", "wave53_b5_regulator_dictionary"),
    106: ("af3a873cf942618a11eb3af8f24d527ebe325524", "wave53_audit_x_b5_regulator_dictionary"),
    107: ("09fb05bf13a8d0df4755512c61eb9338217d6476", "wave53_hardening_b4_page_6pt"),
    108: ("72004ed032c1f4650d3fb2b5a3520958078a9c41", "wave53_b3_1loop_eikonal_a13"),
    109: ("b50525048a8bd52d5964c599cd2cb1967f596fcb", "wave53_audit_x_hardening_b4"),
    110: ("8ec90309740384d82a0f73a9f27a85a760d7531b", "ncqg_papers_v2_staging"),
    111: ("7284cc605671905147bbcaaadc7afc7b3217aa9f", "ncqg_papers_p2_p3_v2_staging"),
    112: ("1332281186733613d9d852473f21dc4da3b4ca6f", "wave54_b2_sl2cq_decoupling_dynamical"),
    113: ("51f78b2a6f21baada570cc2f931871cc032a177d", "wave53_hardening_schema_v5_r2"),
    114: ("f14e01ee8650f42d2f0251fecfeee6c11cba86bc", "ncqg_experimental_data_figures"),
    115: ("41d9149f01f08568e2121e3861969948736ed4a0", "wave53_audit_x_schema_v5_r2"),
    116: ("cf04139566261d6428af2814a7c61aab6569cca3", "wave54_b1_cc_misaligned_susy_holographic"),
    117: ("0b4912b7e4ef6b7aa7d93e007bd01581c8c14467", "wave55_audit_x_b2_sl2cq_decoupling"),
    118: ("76cb22017e64d93146c35a66430c9d9f5bee13e0", "wave53_audit_x_b3_1loop_eikonal"),
    119: ("9201c26043e247d96916b5d8c95e69321a62597d", "wave55_audit_x_b1_cc_misaligned_susy"),
    120: (BASE, "wave53_hardening_schema_v5_r3"),
}
EXCLUDED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9", "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945", "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def git_has_commit(sha):
    return subprocess.run(["git", "cat-file", "-e", f"{sha}^{{commit}}"], cwd=REPO,
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0


def archive(pr, rel):
    sha, lane = PRS[pr]
    return git("show", f"{sha}:exploratory/{lane}/{rel}")


def doc(pr, rel):
    return json.loads(archive(pr, rel))


def result(pr, name):
    return doc(pr, f"results/{name}.json")


def dump(value):
    return json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"


def selected_paths(pr):
    sha, lane = PRS[pr]
    prefix = f"exploratory/{lane}/"
    touched = git("diff-tree", "--no-commit-id", "--name-only", "-r", sha, "--", prefix)
    for path in touched.decode().splitlines():
        rel = path.removeprefix(prefix)
        if (
            rel.startswith(("results/", "data/"))
            or rel in ("report.md", "design_gate.json")
            or rel.endswith(".lean")
            or (pr == 109 and rel == "amplitude.py")
            or (pr in (110, 111, 114) and rel.endswith((".tex", ".md", ".pdf", ".json")))
        ):
            yield rel


def artifact_manifest():
    return {
        str(pr): {rel: sha256(archive(pr, rel)).hexdigest() for rel in selected_paths(pr)}
        for pr in PRS
    }



def semantic_digest(data):
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(canonical.encode()).hexdigest()


def verify_live_snapshot(snapshot, design):
    expected = {(x["repo"], x["path"]): x for x in design["gigalean_pins"]}
    records = {(x["repo"], x["path"]): x for x in snapshot["records"]}
    if set(records) != set(expected) or not len(snapshot["records"]) == len(expected) == 12:
        return False
    heads = Counter()
    for key, record in records.items():
        pin = expected[key]
        declarations = record["declarations"]
        current = record["sha"]
        status = "exact" if current == pin["head_sha"] else "advanced_signature_preserved"
        if not (
            record["head_status"] == status and record["pinned_head_sha"] == pin["head_sha"]
            and current in [pin["head_sha"], *pin["allowed_advanced_head_shas"]]
            and record["url"] == f"https://github.com/{key[0]}/blob/{current}/{key[1]}"
            and record["role"] == pin["role"] and record["module"] == pin["module"]
            and semantic_digest(declarations) == pin["declarations_sha256"] == record["declarations_sha256"]
            and len(declarations) == pin["declaration_count"] == record["declaration_count"]
            and record["axiom_count"] == record["sorry_count"] == 0 and not record["custom_axioms"]
            and record["theorem_names"] == [x["name"] for x in declarations if x["kind"] in ("theorem", "lemma")]
        ):
            return False
        heads[status] += 1
        if key[0] == "ricfulop/fuzzy-null-cone-gravity":
            refs = {current, pin["head_sha"], design["baseline_commit"]}
            blobs = {git("show", f"{ref}:{key[1]}") for ref in refs}
            if len(blobs) != 1:
                return False
    return (
        sum(x["declaration_count"] for x in records.values()) == 320
        and heads == {"exact": 7, "advanced_signature_preserved": 5}
        and snapshot["mode"] == "read_only_get_only" and snapshot["vbm_writes_performed"] == 0
    )

def historical_ledger(new_count):
    # Count source theorem declarations per first-parent checkpoint, excluding artifact copies.
    # This is a source census. Archived certificates are separately traced to each added file.
    old = git("rev-parse", f"{PRS[103][0]}^").decode().strip()
    checkpoints = [("before_103", old)] + [(str(pr), item[0]) for pr, item in PRS.items()]
    theorem = re.compile(rb"^\s*(?:(?:private|protected|noncomputable)\s+)?(?:theorem|lemma)\s", re.M)
    per_pr, previous = {}, 0
    for label, sha in checkpoints:
        hits = subprocess.run(["git", "grep", "-I", "-c", "-E",
                               "^[[:space:]]*((private|protected|noncomputable)[[:space:]]+)?(theorem|lemma)[[:space:]]",
                               sha, "--", "*.lean", ":!artifacts/**"], cwd=REPO,
                              capture_output=True, check=True, text=True)
        count = sum(int(line.rsplit(":", 1)[1]) for line in hits.stdout.splitlines())
        per_pr[label] = {"sha": sha, "source_theorems": count,
                         "delta": count - previous if previous else None}
        previous = count
    own_lean_sources = {
        str(pr): sum(len(theorem.findall(archive(pr, rel))) for rel in selected_paths(pr)
                     if rel.endswith(".lean"))
        for pr in PRS
    }
    claimed_base = DESIGN["rollup"]["expected_base_main_theorems"]
    return {
        "method": "Anchored theorem/lemma declaration census at first-parent commits, excluding artifacts/.",
        "claimed_base": claimed_base, "base": previous, "new": new_count, "total": previous + new_count,
        "claimed_base_plus_new": claimed_base + new_count, "base_discrepancy": previous - claimed_base,
        "checkpoint_totals": per_pr, "owned_added_source_counts": own_lean_sources,
        "pr_delta_reconciles": all(per_pr[str(pr)]["delta"] == own_lean_sources[str(pr)] for pr in PRS),
    }


def build_card():
    schema = json.loads((RESULTS / "schema_l7.json").read_bytes())
    cert = json.loads((RESULTS / "lean_audit.json").read_bytes())
    committed_manifest = json.loads((RESULTS / "artifact_pins.json").read_bytes())
    fresh_manifest = artifact_manifest()
    first_parent = set(git("rev-list", "--first-parent", BASE).decode().splitlines())
    verified_prs = [
        pr for pr, (sha, _) in PRS.items()
        if git_has_commit(sha) and sha in first_parent
        and git("show", "-s", "--format=%s", sha).decode().strip().endswith(f"(#{pr})")
        and fresh_manifest[str(pr)] and fresh_manifest[str(pr)] == committed_manifest.get(str(pr))
    ]
    def pin_matches(item):
        raw = git("show", f"{item['commit']}:{item['path']}")
        return sha256(raw).hexdigest() == item["sha256"]

    nested_pins = result(103, "evidence")["sources"]
    artifacts_ok = fresh_manifest == committed_manifest and all(map(pin_matches, nested_pins.values()))
    custody = not set(EXCLUDED) & first_parent and all(
        all(check.values()) for check in schema["clean_clone_custody"].values()
    ) and set(EXCLUDED) <= set(schema["clean_clone_custody"])
    custody = custody and not set(EXCLUDED) & set(git("rev-list", BASE).decode().splitlines())
    groups = {"git_custody": custody, "artifact_digests": artifacts_ok}
    claims = {}
    upstream = result(120, "schema_v5_r3_audit")
    v1 = result(107, "pillar_h_hardening")

    def register(name, values, checks):
        groups[name] = all(checks.values())
        claims[name] = {"invariants": values, "checks": checks}

    a = result(103, "toe_parameter_card")
    u = a["uv_spectrum"]
    h = a["pillars"]["2_Horizon_Page"]
    finish = dict(W=u["W"], gstar=u["gstar_UV"], supertrace=u["supertrace_UV"], ndw=u["N_DW"],
                  inherited_area=h["inherited_A_min_ellP2"], recalibrated_area=h["recalibrated_W48_A_min_ellP2"])
    register("finish_a", finish, {
        "spectrum": (u["W"], u["gstar_UV"], u["supertrace_UV"], u["N_DW"]) == (411, 186, -129, 1),
        "calibrations_rounded": tuple(round(x / 1e6, 3) for x in
                                      (finish["inherited_area"], finish["recalibrated_area"])) == (1.164, 1.177),
        "pinned_finish_line": result(103, "evidence")["verdict"] == "PINNED_FINISH_LINE_A_VERIFIED",
        "parameter_digest_cross_reference": a["parameter_sha256"] == result(103, "evidence")["parameter_sha256"],
        "audit": result(104, "verdict")["verdict"] == "AMENDED",
    })

    b5 = result(105, "regulator_dictionary_packet")
    names = b5["regulators"]["definitions"]
    gaunt = result(106, "independent")["A"]["counterexamples"]["L2_quartic_P2"]
    amendments5 = result(106, "classification")["material_amendments"]
    register("boundary_5", {"definitions": names, "L2_quartic": gaunt, "amendments": amendments5}, {
        "dictionary": list(names) == ["R1", "R2", "R3", "R4"] and not b5["regulators"]["equated_pairs"]
        and "Galerkin" in names["R1"]["role"] and "Gaunt" in names["R2"]["role"]
        and [d["flow_sign_dlog_dlogE"] for d in names.values()] == [0, 0, 1, -2],
        "projection_defect": Fraction(gaunt["missing"]) == Fraction(36, 1225),
        "parenthesization": any("Balanced half-products and iterated binary products" in x for x in amendments5),
        "audit": "**Verdict: AMENDED.**" in archive(106, "report.md").decode(),
    })

    d120 = doc(120, "design_gate.json")
    anchors = d120["b4_pinned_anchors"]
    primary = anchors["pr107"]
    level6 = result(115, "level6")
    independent = anchors["pr109"]
    a4 = max(float(x["pillar_B4a"]["unified_max_evr_vs_evd"]) for x in anchors.values())
    a4mp = max(float(x["pillar_B4a"]["unified_max_rel_vs_mp60"]) for x in anchors.values())
    page = max(max(x["pillar_B4b"]["max_spreads"].values()) for x in anchors.values())
    b4 = result(109, "spark_supplement")["data"]
    regge = [s for row in b4["regge"]["rows"] for s in row["dressed_slopes"]]
    core_amplitudes = result(109, "spark_core")["data"]["amplitudes"]
    ward = core_amplitudes["ward_diffeo_max"]
    amplitude_source = archive(109, "amplitude.py").decode()
    leg_match = re.search(r"word = tuple\(range\((\d+)\)\)", amplitude_source)
    legs = int(leg_match[1]) if leg_match else None
    report109 = archive(109, "report.md").decode()
    revisions = [result(pr, "toe_parameter_card_v5").get("schema_revision", 1) for pr in (107, 113, 120)]
    core109 = result(109, "spark_core")["data"]
    b4_payloads = {
        "pr107": [result(107, name) for name in ("b4a_blas_svd", "b4b_page_invariants", "b4c_klt_6pt")],
        "pr109": [core109["horizon"], core109["page"], result(109, "counterfactuals")["substituted_b4c"]],
    }
    register("boundary_4", {"blas_max_abs": a4, "reference_max_rel": a4mp, "page_max_spread": page,
                            "rotations_per_family": primary["pillar_B4b"]["total_rotated_pairs"],
                            "ward_max": ward, "dressed_regge_count": len(regge), "max_dressed_regge": max(regge),
                            "schema_revisions": revisions, "amplitude_external_legs": legs,
                            "amplitude_kinematic_points": core_amplitudes["kinematic_points"]}, {
        "pinned_b4a_b4b_b4c": all(semantic_digest(x) == anchors[family][f"b4{part}_semantic_sha256"]
                                  for family, data in b4_payloads.items() for part, x in zip("abc", data)),
        "rounded_blas_and_svd": float(f"{a4:.2e}") <= 1.14e-23 and float(f"{a4mp:.2e}") <= 3.80e-16
        and all(x["pillar_B4a"]["max_svd_unitarity_defect"] < 1e-14
                and x["pillar_B4a"]["mpmath_dps"] == 60 for x in anchors.values()),
        "literal_blas_bounds": a4 <= 1.14e-23 and a4mp <= 3.80e-16,
        "page": page <= 7.42e-14 and all(x["pillar_B4b"]["total_rotated_pairs"] == 512 for x in anchors.values()),
        "hamiltonian_protocol_control": "I reversed the first two emission swaps at fixed Hamiltonian" in report109,
        "six_point_ward": legs == 6 and ward <= 1e-20 and independent["pillar_B4c"]["ward_u1_max"] <= 1e-20,
        "eight_kinematic_points_mhv_nmhv": core_amplitudes["kinematic_points"] == 8 and "in MHV and NMHV" in report109,
        "eight_external_legs_mhv_nmhv": legs == 8,
        "regge": len(regge) == b4["regge"]["multi_regge_slopes"] == 192
        and max(regge) == b4["regge"]["multi_regge_max_slope"] < 2
        and round(max(regge), 9) == 1.999090205,
        "lineage": revisions == [1, 2, 3] and len(level6["rows"]) == 39,
    })

    conv = result(118, "probe2_unresolved")["comparisons"]["10176_s64_to_20352_s64"]
    a13 = result(118, "probe3_a13")
    horner = a13["digamma_shortcut_mpmath_audit"]
    disk = {x["energy"]: x for x in result(118, "probe4_disk")}
    logs = {e: disk[e]["contours"]["displaced_015"]["log_abs"] for e in (625, 1600)}
    secants = {k: (logs[1600][k] - v) / math.log(1600 / 625) for k, v in logs[625].items()}
    b3_target = result(108, "verdict")
    loop = b3_target["evidence"]["loop"]
    register("boundary_3", {"max_anchor_error": conv["max_resolution"], "resolved_anchors": conv["resolved_count_1e6"],
                            "S1600_dps": disk[1600]["dps"], "disk_secants": secants,
                            "a13_rows": len(a13["audit_alpha_rows"]), "horner": {
                                k: v for k, v in horner.items() if k != "probes"}}, {
        "open_cut_scope": b3_target["verdict"] == "BOUNDARY3_PARTIALLY_SCOPED"
        and all(loop[key] is False for key in ("s_cut", "crossed_u_cut", "complete_two_body_projectors",
                                               "fixed_dispersive_subtractions", "triangle_matching")),
        "horner": horner["probe_count"] == 26 and horner["min_rel_err_pr108_buggy_horner"] > 0.999
        and horner["max_rel_err_digamma_hurwitz_fixed_horner"] < 7.42e-12,
        "anchors": conv["resolved_count_1e6"] == len(conv["anchors"]) == 8 and conv["max_resolution"] <= 1.68e-14,
        "disk": disk[1600]["dps"] == 160 and len(secants) == 5
        and round(min(secants.values()), 4) == 1.1567 and round(max(secants.values()), 4) == 1.8262,
        "a13": len(a13["audit_alpha_rows"]) == 6 and any(x["alpha"] == 1000.5 for x in a13["audit_alpha_rows"]),
        "audit": result(118, "classification")["verdict"] == "AMENDED",
    })

    b2 = result(117, "probe2_analysis")
    landmark = b2["base_grid_100_cell_comparison"]["landmarks_n24"]
    interior = landmark["g_cross_growing_interior_A23_N24_sharp"]["target"]
    top = landmark["g_cross_spectral_band_A23_N24_sharp"]["independent"]
    stress = b2["stress_test_n32"]
    slope = stress["profiles"]["sharp"]["slopes"]["gf_edge_secant_2p18_to_2p23"]
    amplification = stress["coarse_area_conditioning_diagnostic"]["N32_A1024_sharp_gf"]["noise_amplification_factor"]
    slab = result(117, "probe4_inv1_deformation")["inv1_slab"]["dimension"]
    report117 = archive(117, "report.md").decode()
    register("boundary_2", {"interior": interior, "top_shell": top, "n32_slope": slope,
                            "conditioning_factor": amplification, "inv1_matter_dimension": slab,
                            "complement_bound_ratio": "D_G / (D_G - D_int)",
                            "growing_interior_asymptotic": "N/6"}, {
        "interior_split": float(f"{interior:.1e}") == 1.4e-12 and round(top, 2) == 164.95,
        "perturbative_and_coarse": round(slope, 2) == -2 and float(f"{amplification:.2e}") == 2.77e19,
        "trace_obstruction": slab == 480 and "D_G - D_{\\text{int}}" in report117
        and "exact global minimum" in report117 and r"\sim \frac{N}{6}" in report117,
        "scoped": result(112, "summary")["verdict"] == "BOUNDARY2_PARTIALLY_SCOPED"
        and "**Frozen Task-0 Verdict: `AMENDED`.**" in report117,
    })

    historical_b1 = result(116, "verdict")
    compact = result(119, "spark_results")["payload"]["spectrum"]["compact"]
    extended = result(119, "spark_results_supplement")["payload"]["supplement"]["extended_schwinger"]
    cancellation = {str(x["tau2"]): x["cancellation_dex"] for x in extended if x["n"] == 1400}
    match = Fraction(-129, compact["a0_base"]) * compact["a_half_base"]
    scope = result(119, "scope")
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
        "audit_outstanding": result(119, "verdict")["outstanding"],
    }, {
        "uv": historical_b1["b1a"]["uv_div_cancelled"] and round(compact["integral_x_first"], 5) == -2228.75392
        and {k: round(v, 2) for k, v in cancellation.items()} == {"0.05": 61.35, "0.08": 33.98},
        "integrality_refutation": match == Fraction(-132096, 7) == Fraction(compact["rescaled_half"]),
        "barrow_refutation": round(wa, 5) == -0.01283 and 0 < barrow["delta"] < 1 and barrow["secant_wa"] < 0,
        "ir_and_fits": historical_b1["b1a"]["ir_decoupled"] and round(ir, 2) == 92.94
        and passed == 0 and fit_count == 9,
        "scope": historical_b1["verdict"] == "BOUNDARY1_PARTIALLY_SCOPED"
        and result(119, "verdict")["verdict"] == "REFUTED",
    })

    prov = doc(114, "data/provenance_manifest.json")
    stage_files = {pr: [rel for rel in fresh_manifest[str(pr)] if rel.endswith("_ncqg_v2.tex")]
                   for pr in (110, 111)}
    phase_figs = doc(114, "figures/figure_captions.json")
    staged = sorted(Path(rel).name for paths in stage_files.values() for rel in paths)
    blueprint = archive(110, "NCQG_SERIES_BLUEPRINT.md").decode()
    register("phase_2", {"dataset_count": len(prov["datasets"]), "figures": len(phase_figs),
                         "staged_papers": staged, "storyboard_artifact": "NCQG_SERIES_BLUEPRINT.md"}, {
        "datasets": prov["dataset_count"] == len(prov["datasets"]) == 40,
        "generated_data_digests": all(sha256(archive(114, "data/" + Path(path).name)).hexdigest() == digest
                                      for path, digest in prov["generated_data_files_sha256"].items()),
        "six_figures": len(phase_figs) == 6,
        "storyboard": "## The five papers" in blueprint and "## Figure allocation" in blueprint,
        "four_papers": staged == [f"paper{i}_ncqg_v2.tex" for i in range(1, 5)],
    })

    disclosure = {"104": "AMENDED", "106": "AMENDED", "109": "REFUTED", "115": "REFUTED",
                  "117": "AMENDED", "118": "AMENDED", "119": "REFUTED"}
    groups["amendments_and_refutations"] = all(
        label in archive(int(pr), "report.md").decode().splitlines()[2]
        for pr, label in disclosure.items()
    )
    claims["amendments_and_refutations"] = disclosure
    ledger = historical_ledger(cert["theorems"])
    groups["lean_ledger"] = ledger["base_discrepancy"] == 0 and ledger["pr_delta_reconciles"]
    groups["new_lean_certificates"] = cert["theorems"] >= 24 and cert["mutations_killed"] == cert["theorems"] and not (
        cert["axioms"] or cert["imports"] or cert["sorry"] or cert["warnings"]
    )
    groups["live_gigalean_pins"] = tuple(schema.get("replay", {}).get(x) for x in (
        "live_pins", "live_declarations", "vbm_writes")) == (12, 320, 0) and verify_live_snapshot(
        schema["live_pins"], d120
    )
    outcome_counts = Counter(row["outcome"] for row in schema["fixtures"])
    return {
        "scope": "Waves 1–55 through the merged synthesis and audit window PR 103–120",
        "base": BASE, "pinned_prs": {str(pr): sha for pr, (sha, _) in PRS.items()},
        "artifact_pin_count": sum(len(v) for v in fresh_manifest.values()),
        "nested_finish_line_source_pin_count": len(nested_pins), "verified_prs": verified_prs,
        "schema_verdict": schema_verdict(schema["replay"], schema["fixtures"]),
        "schema_l7_outcomes": dict(outcome_counts), "schema_replay": schema["replay"],
        "rollup_verdict": rollup_verdict(groups, verified_prs, ledger), "rollup_groups": groups,
        "claims": claims, "lean_ledger": ledger,
        "prior_schema_rejections": {
            "v1": v1["level4_closure"]["rejected_by_verdict_py"] + v1["pr103_38_tamper_closure"]["rejected"]
                  + sum(x["rejected"] for x in v1["gigalean_g02_self_test"].values()),
            "v2": result(113, "schema_v5_r2_audit")["rejection_matrix"]["total_rejected"],
            "v3": upstream["rejection_matrix"]["total_rejected"],
        },
        "prior_independent_level6_fixtures": len(level6["rows"]),
    }


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--pin-artifacts"]:
        (RESULTS / "artifact_pins.json").write_text(dump(artifact_manifest()))
    else:
        (RESULTS / "toe_master_card_waves1_55.json").write_text(dump(build_card()))
