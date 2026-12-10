"""Probe 5: Independent Lean 4.36.0 replay + 24-theorem audit certificate + read-only GigaLean audit."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import urllib.parse
import urllib.request

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
TARGET_LEAN = REPO / "exploratory/wave53_b3_1loop_eikonal_a13/lean/Wave53B3Eikonal.lean"
TARGET_LEAN_CHECK = REPO / "exploratory/wave53_b3_1loop_eikonal_a13/lean_check.py"
AUDIT_LEAN = HERE / "lean/Wave53XB3Audit.lean"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
EXPECTED_COMMIT = "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9"
NAMESPACE = "Wave53XB3Audit"

FORBIDDEN_RE = re.compile(r"\b(import|sorry|admit|axiom|constant|native_decide|skipKernelTC)\b")
THEOREM_SIG_RE = re.compile(r"^theorem (\w+)\b", re.M)
THEOREM_STMT_RE = re.compile(r"^theorem (\w+)(.*?) :\n(.*?) := by$", re.M | re.S)
PROOF_FAIL_RE = re.compile(r"tactic |type mismatch|unsolved goals|omega|failed|mismatch|made no progress", re.IGNORECASE)

# Semantic substance classification of PR #108's 36 theorems
TARGET_SUBSTANCE_AUDIT = {
    "natMulAssoc": ("trivial_core_identity", "Reproves standard Nat.mul_assoc"),
    "scaledSquare": ("substantive_parametric_algebra", "Parametric quadratic scaling (g*x)^2 = g^2*x^2"),
    "forward_imaginary_linear": ("substantive_parametric_algebra", "Linearity of g*im under doubling"),
    "elastic_probability_quadratic": ("substantive_parametric_algebra", "Quadratic scaling of |g*(re+i*im)|^2"),
    "tree_order_one_coefficient": ("trivial_core_identity", "Definitional rfl on match 1 => im"),
    "elastic_order_one_coefficient": ("trivial_core_identity", "Definitional rfl on match 1 => 0"),
    "elastic_order_two_coefficient": ("trivial_core_identity", "Definitional rfl on match 2 => probability"),
    "tree_order_optical_obstruction": ("trivial_core_identity", "Literally 'exact nonzero' after definitional match"),
    "optical_linear_margin": ("substantive_parametric_algebra", "Parametric inequality g^2*p < g*twiceIm"),
    "negative_tree_imaginary_breaks_optical": ("substantive_parametric_algebra", "Positivity of negativeOpticalMagnitude"),
    "scalar_smatrix_norm": ("ground_arithmetic_constant", "Hardcoded single instance re=3, im=2 via decide"),
    "partial_wave_smatrix_norm": ("ground_arithmetic_constant", "Hardcoded single instance re=3, im=2 via decide"),
    "mandelstam_massless_sum": ("substantive_parametric_algebra", "Signed-pair Mandelstam conservation s+t+u=0"),
    "crossed_u_involution": ("substantive_parametric_algebra", "Signed-pair crossing involution u(u(s,t),t)"),
    "crossed_threshold_shift": ("trivial_core_identity", "Literally Nat.add_assoc"),
    "angular_numerators_sum_to_minus_s": ("trivial_core_identity", "Literally Nat.mul_add.symm"),
    "cut_channel_excesses_sum": ("ground_arithmetic_constant", "Hardcoded integer equality (4-2)+(-3-2)=1-4"),
    "massless_two_body_measure_denominator": ("ground_arithmetic_constant", "4 * 2^2 * 2 = 32 via decide"),
    "distinct_cut_imaginary_prefactor": ("ground_arithmetic_constant", "2 * 32 = 64 via decide"),
    "identical_cut_imaginary_prefactor": ("ground_arithmetic_constant", "2 * 64 = 128 via decide"),
    "polar_azimuth_denominator": ("ground_arithmetic_constant", "2 * 16 = 32 via decide"),
    "full_sphere_phase_space_denominator": ("ground_arithmetic_constant", "4 * 8 = 32 via decide"),
    "phase_normalized_elastic_iteration": ("substantive_parametric_algebra", "Parametric 2*(2*h^2) = (2*h)^2"),
    "rule_support_endpoints": ("ground_arithmetic_constant", "7 - 3 = 4 and 7 + 3 = 10 via decide"),
    "symmetric_rule_first_moment": ("substantive_parametric_algebra", "Parametric weighted midpoint identity"),
    "deformation_fixes_endpoints": ("substantive_parametric_algebra", "Endpoint vanishing shift*(1-(+/-1)^2)=0"),
    "composite_rule_node_counts": ("ground_arithmetic_constant", "24*(8+48)=1344 and 48*(10+96)=5088 via decide"),
    "disk_strict_mesh_boundary": ("trivial_core_identity", "Literally Nat.lt_irrefl on 10^10 * n"),
    "disk_mesh_interior_witness": ("ground_arithmetic_constant", "10^10 * 5 < 10^11 via decide"),
    "disk_energy_spacing": ("ground_arithmetic_constant", "64 < 100 < 250 < 625 via decide"),
    "species_weights": ("ground_arithmetic_constant", "speciesWeight 4 48 12 = 292 and 15 84 12 = 411"),
    "species_weight_ordering": ("substantive_parametric_algebra", "Parametric 292*m^2 < 411*m^2"),
    "a13_alpha_range_in_halves": ("ground_arithmetic_constant", "21 < 2001 < 20000 via decide"),
    "a13_threshold_order": ("ground_arithmetic_constant", "1 < 10 < 50 < 100 < 200 via decide"),
    "a13_threshold_monotone": ("trivial_core_identity", "Literally Nat.le_trans"),
    "a13_squared_energy_at_half_integer": ("trivial_core_identity", "Single substitution rwa [alphaAnchor]"),
}

# 25 live semantic mutations (1 per theorem) for Wave53XB3Audit.lean, with machine-checked counterexamples
AUDIT_MUTATIONS = {
    "gram2_diag_decomp": ("= a * a + c * c ∧", "= a * a + c ∧", "1 1 2"),
    "gram2_trace_ge_diag_sq": ("a * a + b * b ≤", "a * a + b * b + 1 ≤", "0 0 0"),
    "gram2_det_identity": ("+ (c * c) * (c * c)", "+ (c * c)", "1 1 2"),
    "gram2_quadratic_form_identity": ("(a * u + c * v) * (a * u + c * v)", "(a * u) * (a * u)", "1 1 1 1 1"),
    "gram3_inelastic_recovery": ("o01 * o01 + o02 * o02", "o01 * o01 + o12 * o12", "1 1 1 1 2 3"),
    "gram3_frobenius_decomp": ("2 * (o01 * o01 + o02 * o02 + o12 * o12)", "(o01 * o01 + o02 * o02 + o12 * o12)", "1 1 1 1 0 0"),
    "optical_deficit_witness_bound": ("toyIm < gramVal", "gramVal < toyIm", "1 3 0 (by decide)"),
    "smatrix_unitarity_exact_identity": ("+ (2 * re) * (2 * re) + 4 * im", "+ (re * re) + 4 * im", "1 1"),
    "smatrix_contractive_iff_optical": ("1 + 4 * (re * re + im * im) ≤ 1 + 4 * im", "1 + 4 * (re * re + im * im) < 1 + 4 * im", "0 0 (by decide)"),
    "tree_order_optical_mismatch_poly": ("0 < polyDeg1Coeff imLinear", "polyDeg1Coeff imLinear = 0", "1 (by decide)"),
    "shapiro_subtraction_additive": ("(SInt.sub sP sM)", "(SInt.add sP sM)", "⟨5, 0⟩ ⟨2, 0⟩ ⟨3, 0⟩ ⟨1, 0⟩"),
    "shapiro_positive_shift_monotone": ("SInt.lt (SInt.sub (SInt.sub dP sP) (SInt.sub dM sM)) (SInt.sub dP dM)",
                                        "SInt.lt (SInt.sub dP dM) (SInt.sub (SInt.sub dP sP) (SInt.sub dM sM))",
                                        "⟨5, 0⟩ ⟨2, 0⟩ ⟨3, 0⟩ ⟨1, 0⟩ (by decide)"),
    "fd_upper_bound_certifies_negative": ("SInt.lt dFine SInt.zero ∧ SInt.lt dCoarse SInt.zero",
                                          "SInt.lt SInt.zero dFine ∧ SInt.lt dCoarse SInt.zero",
                                          "⟨0, 5⟩ ⟨0, 4⟩ 2 (by decide) (by decide)"),
    "horner_zero_prefix_extra_factor": ("= e * hornerNat cs e", "= hornerNat cs e", "[1] 2"),
    "horner_double_mul_error": ("(e * e) * hornerNat cs e", "e * hornerNat cs e", "[1] 2"),
    "telescoping_shifted_sum": ("(SInt.sub (F m) (F 0))", "(SInt.add (F m) (F 0))", "(fun n => ⟨n + 1, 0⟩) 2"),
    "level_cutoff_monotone_weights": ("finSumNat w l1 ≤ finSumNat w l2", "finSumNat w l2 < finSumNat w l1", "(fun _ => 1) 1 2 (by decide)"),
    "nested_trapezoid_halving_exact": ("= 2 * coarse + odd", "= coarse + 2 * odd", "3 1"),
    "local_sum_dominates_signed_drift": ("(signedSIntListSum deltas).p ≤ absSIntListSum deltas",
                                         "absSIntListSum deltas < (signedSIntListSum deltas).p",
                                         "[⟨1, 0⟩, ⟨0, 1⟩]"),
    "parabolic_contour_endpoints_fixed": ("(SInt.sub d2 d1)", "(SInt.add d2 d1)", "⟨2, 0⟩ ⟨5, 0⟩"),
    "secant_slope_chaining": ("(SInt.add d1 d2)", "(SInt.sub d1 d2)", "⟨0, 0⟩ ⟨2, 0⟩ ⟨5, 0⟩ ⟨2, 0⟩ ⟨3, 0⟩ (by decide) (by decide)"),
    "secant_decay_below_two": ("SInt.lt (SInt.sub l2 l1) (SInt.ofNat (2 * delta))",
                               "SInt.lt (SInt.ofNat (2 * delta)) (SInt.sub l2 l1)",
                               "⟨0, 0⟩ ⟨1, 0⟩ 2 1 (by decide)"),
    "audit_verdict_custody_dominates": ("= AuditVerdict.invalid", "= AuditVerdict.refuted", "true true true false"),
    "audit_verdict_witness_refutes": ("= AuditVerdict.refuted", "= AuditVerdict.amended", "true true false"),
    "audit_verdict_confirmed_requires_all": ("hasAmendment = false", "hasAmendment = true", "true true false true false"),
}


def lean_command():
    override = os.getenv("W53_LEAN")
    if override:
        return [override]
    elan = shutil.which("elan") or (Path.home() / ".elan" / "bin" / "elan")
    if Path(elan).is_file():
        return [str(elan), "run", TOOLCHAIN, "lean"]
    lean = shutil.which("lean")
    if lean:
        return [lean]
    raise RuntimeError("Lean 4.36.0 executable not found")


def run_lean(command, source):
    proc = subprocess.run(
        [*command, "-j1", "--stdin", "--json"],
        input=source,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    return proc.returncode, [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]


def verify_no_axioms(command, source, full_names):
    probes = "\n".join(f"#print axioms {n}" for n in full_names)
    rc, msgs = run_lean(command, f"{source}\n{probes}\n")
    expected = [f"'{n}' does not depend on any axioms" for n in full_names]
    if rc != 0 or [m["data"] for m in msgs] != expected or any(m["severity"] != "information" for m in msgs):
        raise RuntimeError(f"Axiom check failed: {msgs}")


def audit_target_lean(command):
    """Independently replay PR #108's 36 theorems, axioms, strict compile, mutations, and semantic substance."""
    source = TARGET_LEAN.read_text(encoding="utf-8")
    has_forbidden = bool(FORBIDDEN_RE.search(source))
    strict = subprocess.run(
        [*command, "-j1", "-DwarningAsError=true", str(TARGET_LEAN)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    names = THEOREM_SIG_RE.findall(source)
    verify_no_axioms(command, source, [f"Wave53.{n}" for n in names])

    # Replay PR #108's own live mutation runner
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    elan = str(Path.home() / ".elan" / "bin")
    if elan not in env.get("PATH", ""):
        env["PATH"] = f"{elan}:{env.get('PATH', '')}"
    mut_proc = subprocess.run(
        ["python3", "-B", str(TARGET_LEAN_CHECK)],
        capture_output=True,
        text=True,
        env=env,
        timeout=180,
        check=True,
    )
    mut_data = json.loads(mut_proc.stdout)

    # Tally semantic substance breakdown
    if set(names) != set(TARGET_SUBSTANCE_AUDIT):
        raise ValueError("Target theorem list changed from substance table")
    counts = {}
    for n in names:
        cat, _ = TARGET_SUBSTANCE_AUDIT[n]
        counts[cat] = counts.get(cat, 0) + 1

    return {
        "source_sha256": sha256(source.encode("utf-8")).hexdigest(),
        "forbidden_directives_found": has_forbidden,
        "strict_compile_clean": strict.returncode == 0 and not strict.stdout and not strict.stderr,
        "theorem_count": len(names),
        "axioms_empty_all": True,
        "mutations_killed_count": mut_data["mutations_killed_count"],
        "counterexamples_verified": mut_data["counterexamples_verified"],
        "substance_counts": counts,
        "substance_audit": {n: {"category": TARGET_SUBSTANCE_AUDIT[n][0], "note": TARGET_SUBSTANCE_AUDIT[n][1]} for n in names},
    }


def verify_audit_lean(command):
    """Verify our 24-theorem Pure-Init audit certificate: strict compile, 0 axioms, 24/24 live mutations killed."""
    version = subprocess.check_output([*command, "--version"], text=True, timeout=45).strip()
    if not version.startswith("Lean (version 4.36.0,") or f"commit {EXPECTED_COMMIT}," not in version:
        raise RuntimeError(f"Unexpected Lean toolchain: {version}")

    source = AUDIT_LEAN.read_text(encoding="utf-8")
    if FORBIDDEN_RE.search(source):
        raise ValueError("Disallowed directive found in Wave53XB3Audit.lean")

    strict = subprocess.run(
        [*command, "-j1", "-DwarningAsError=true", str(AUDIT_LEAN)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    if strict.returncode != 0 or strict.stdout or strict.stderr:
        raise RuntimeError(f"Strict Lean compile failed: {strict.stdout} {strict.stderr}")

    names = THEOREM_SIG_RE.findall(source)
    stmts = list(THEOREM_STMT_RE.finditer(source))
    if names != [m[1] for m in stmts] or set(names) != set(AUDIT_MUTATIONS):
        raise ValueError(f"Audit theorem list ({len(names)}) and AUDIT_MUTATIONS ({len(AUDIT_MUTATIONS)}) mismatch")

    verify_no_axioms(command, source, [f"{NAMESPACE}.{n}" for n in names])

    # Build counterexample file (elaborates all 24 mutated statements and proves their negations!)
    counterparts = []
    edited_cases = []
    for stmt in stmts:
        name, params, concl = stmt.groups()
        before, after, args = AUDIT_MUTATIONS[name]
        if before == after or concl.count(before) != 1:
            raise ValueError(f"Mutation must match once in {name}")
        alt = concl.replace(before, after, 1)
        m_name = f"mut_{name}"
        r_name = f"refutes_{name}"
        app = f"{m_name} {args}".rstrip()
        counterparts.append((
            "set_option linter.unusedVariables false in\n"
            f"def {m_name}{params} : Prop :=\n{alt}\n"
            f"theorem {r_name} : ¬ ({app}) := by\n"
            f"  unfold {m_name}\n  decide\n",
            f"{NAMESPACE}.{r_name}",
        ))
        start, end = stmt.span(3)
        nxt = re.search(r"^\S", source[stmt.end():], re.M)
        if not nxt:
            raise ValueError(f"Missing proof end for {name}")
        proof_end = stmt.end() + nxt.start()
        modified = source[:start] + alt + source[end:proof_end] + f"\nend {NAMESPACE}\n"
        first_line = source.count("\n", 0, stmt.start()) + 1
        last_line = source.count("\n", 0, proof_end)
        edited_cases.append((name, modified, first_line, last_line))

    counter_src = (
        f"{source}\nnamespace {NAMESPACE}\n"
        + "\n".join(code for code, _ in counterparts)
        + f"\nend {NAMESPACE}\n"
    )
    verify_no_axioms(command, counter_src, [fn for _, fn in counterparts])

    def run_mut(case):
        name, mod_src, fl, ll = case
        rc, msgs = run_lean(command, mod_src)
        errs = [m for m in msgs if m["severity"] == "error"]
        if rc != 1 or not errs or any(
            not (m["fileName"] == "<stdin>" and fl <= m["pos"]["line"] <= ll)
            for m in errs
        ) or any(not PROOF_FAIL_RE.search(m["data"]) for m in errs):
            raise RuntimeError(f"Mutation for {name} did not produce expected proof failure: {msgs}")
        return {
            "theorem": name,
            "counterexample_verified": True,
            "error_line": errs[0]["pos"]["line"],
            "error_first_line": errs[0]["data"].splitlines()[0],
        }

    with ThreadPoolExecutor(max_workers=4) as pool:
        mut_rows = list(pool.map(run_mut, edited_cases))

    return {
        "version": "4.36.0",
        "lean_commit": EXPECTED_COMMIT,
        "source_sha256": sha256(source.encode("utf-8")).hexdigest(),
        "imports": 0,
        "sorry": 0,
        "axioms": 0,
        "warnings": 0,
        "strict_compile_clean": True,
        "theorem_count": len(names),
        "theorems": names,
        "mutations_killed_count": len(mut_rows),
        "counterexamples_verified": len(counterparts),
        "mutation_diagnostics": mut_rows,
    }


def _http_json(url, payload=None):
    if payload is None:
        req = urllib.request.Request(url, headers={"User-Agent": "Wave53-Audit-ReadOnly/1.0"})
    else:
        data = json.dumps(payload).encode("utf-8")
        req = urllib.request.Request(
            url,
            data=data,
            method="POST",
            headers={"Content-Type": "application/json", "User-Agent": "Wave53-Audit-ReadOnly/1.0"},
        )
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def verify_gigalean_readonly():
    """Verify PR #108's 3 external cross-references via read-only api.gigalean.org endpoints (0 VBM writes)."""
    base = "https://api.gigalean.org/api/v1"
    stats = _http_json(f"{base}/stats")
    pins = [
        {
            "label": "mathlib_ordered_ring_defs",
            "repo": "leanprover-community/mathlib4",
            "path": "Mathlib/Algebra/Order/Ring/Defs.lean",
            "pr108_pinned_sha": "4ff82958b7858075a295783dd7afde928a214438",
            "pr108_line": 91,
        },
        {
            "label": "wave49_pm_scaling",
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "path": "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean",
            "pr108_pinned_sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
            "pr108_line": 36,
        },
        {
            "label": "wave25_optical_flux",
            "repo": "ricfulop/fuzzy-null-cone-gravity",
            "path": "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean",
            "pr108_pinned_sha": "b2ac9714176dbbc3a8415a0509b8a2edc3650be9",
            "pr108_line": 221,
        },
    ]

    pin_rows = []
    for item in pins:
        qs = urllib.parse.urlencode({"repo": item["repo"], "path": item["path"]})
        decls = _http_json(f"{base}/decls?{qs}")
        # Extract live pinned SHA from github_url if present
        gh_url = decls.get("github_url", "")
        m = re.search(r"/blob/([0-9a-f]{40})/", gh_url)
        live_sha = m.group(1) if m else decls.get("head_sha")
        decl_list = decls.get("declarations", [])
        near_line = [
            d.get("name") for d in decl_list
            if isinstance(d, dict) and d.get("line") is not None and abs(d["line"] - item["pr108_line"]) <= 25
        ]
        pin_rows.append({
            "label": item["label"],
            "repo": item["repo"],
            "path": item["path"],
            "pr108_pinned_sha": item["pr108_pinned_sha"],
            "gigalean_live_sha": live_sha,
            "sha_matches_live": live_sha == item["pr108_pinned_sha"],
            "declaration_count": len(decl_list),
            "sorry_count": decls.get("sorry_count", 0),
            "axiom_count": decls.get("axiom_count", 0),
            "declarations_near_cited_line": near_line[:8],
        })

    # Dry-run read-only static audit-lean check on both PR #108 and our new 24-theorem file
    audit_target = _http_json(f"{base}/audit-lean", {"lean_code": TARGET_LEAN.read_text(encoding="utf-8")})
    audit_ours = _http_json(f"{base}/audit-lean", {"lean_code": AUDIT_LEAN.read_text(encoding="utf-8")})

    return {
        "api_host": "https://api.gigalean.org",
        "vbm_writes_performed": 0,
        "corpus_checked_at_utc": stats.get("checked_at_utc"),
        "lean4_total_files": stats.get("lean4_total_files"),
        "total_repositories": stats.get("total_repositories"),
        "cross_references": pin_rows,
        "all_cross_references_resolved": all(r["declaration_count"] > 0 and r["sorry_count"] == 0 and r["axiom_count"] == 0 for r in pin_rows),
        "static_audit_target_lean": {
            "sorry_count": audit_target.get("sorry_count", audit_target.get("sorries", 0)),
            "axiom_count": audit_target.get("axiom_count", audit_target.get("axioms", 0)),
            "raw_keys": sorted(audit_target.keys()),
        },
        "static_audit_our_lean": {
            "sorry_count": audit_ours.get("sorry_count", audit_ours.get("sorries", 0)),
            "axiom_count": audit_ours.get("axiom_count", audit_ours.get("axioms", 0)),
            "raw_keys": sorted(audit_ours.keys()),
        },
    }


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    cmd = lean_command()
    target = audit_target_lean(cmd)
    audit = verify_audit_lean(cmd)
    gigalean = verify_gigalean_readonly()
    payload = {
        "probe": "probe5_lean_and_gigalean",
        "target_lean_audit": target,
        "audit_lean_certificate": audit,
        "gigalean_readonly": gigalean,
    }
    (RESULTS / "probe5.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "target_theorems": target["theorem_count"],
        "target_mutations_killed": target["mutations_killed_count"],
        "target_substance_counts": target["substance_counts"],
        "audit_theorems": audit["theorem_count"],
        "audit_mutations_killed": audit["mutations_killed_count"],
        "gigalean_refs_resolved": gigalean["all_cross_references_resolved"],
        "gigalean_vbm_writes": gigalean["vbm_writes_performed"],
    }, indent=2))


if __name__ == "__main__":
    main()
