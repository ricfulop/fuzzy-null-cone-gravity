"""Frozen Task-0 verification contract for Wave 53 Track 3 (W53-B5-REGULATOR-DICTIONARY)."""
from __future__ import annotations

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
GATE = json.loads((HERE / "design_gate.json").read_bytes())
PASS = GATE["pass_verdict"]
REJECT = GATE["reject_verdict"]
HEX40 = re.compile(r"^[0-9a-f]{40}$")
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def finite_tree(value, *, no_null: bool = False) -> None:
    if isinstance(value, dict):
        for item in value.values():
            finite_tree(item, no_null=no_null)
    elif isinstance(value, list):
        for item in value:
            finite_tree(item, no_null=no_null)
    elif isinstance(value, float):
        require(math.isfinite(value), "nonfinite float value")
    elif value is None:
        require(not no_null, "null value forbidden")


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f"duplicate JSON key: {key}")
        out[key] = value
    return out


def parse(blob: bytes):
    value = json.loads(blob, object_pairs_hook=_unique_pairs)
    finite_tree(value)
    return value


def canonical(value) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def close(actual: float, expected: float, label: str, *, rel: float = 1e-12, absolute: float = 0.0) -> None:
    require(
        type(actual) in (int, float)
        and type(expected) in (int, float)
        and math.isclose(actual, expected, rel_tol=rel, abs_tol=absolute),
        f"{label}: actual={actual!r} expected={expected!r}",
    )


def frac(value: str, label: str) -> Fraction:
    require(isinstance(value, str) and bool(value.strip()), f"{label}: expected rational string")
    return Fraction(value)


def hygiene(root: Path) -> None:
    forbidden = [bytes(codes) for codes in GATE["forbidden_byte_sequences"]]
    for path in sorted(Path(root).rglob("*")):
        if path.is_file() and path.suffix.lower() not in {".png", ".pdf"}:
            raw = path.read_bytes().lower()
            require(not any(token in raw for token in forbidden), f"forbidden content in {path.name}")


def verify_pinned_inputs(repo: Path) -> dict[str, bytes]:
    blobs: dict[str, bytes] = {}
    for name, spec in GATE["pinned_inputs"].items():
        raw = subprocess.check_output(
            ["git", "show", f"{spec['commit']}:{spec['path']}"],
            cwd=repo,
        )
        require(digest(raw) == spec["sha256"], f"pinned input digest mismatch: {name}")
        blobs[name] = raw
    return blobs


def validate_non_conflation(reg_block: dict) -> None:
    require(isinstance(reg_block, dict), "regulators block must be a dict")
    require(reg_block.get("non_conflation_verified") is True, "non_conflation_verified must be true")
    require(reg_block.get("equated_pairs") == [], "equated_pairs must be empty")
    defs = reg_block.get("definitions")
    require(isinstance(defs, dict) and set(defs) == {"R1", "R2", "R3", "R4"}, "four regulator definitions required")
    expected_defs = GATE["regulators"]
    for key in ("R1", "R2", "R3", "R4"):
        row = defs[key]
        exp = expected_defs[key]
        require(row.get("mass_dimension") == exp["mass_dimension"], f"{key} mass_dimension mismatch")
        require(row.get("flow_sign_dlog_dlogE") == exp["flow_sign_dlog_dlogE"], f"{key} flow sign mismatch")
        others = sorted(k for k in ("R1", "R2", "R3", "R4") if k != key)
        require(sorted(row.get("distinct_from", [])) == others, f"{key} distinct_from incomplete")
    require(defs["R1"].get("preserves_higher_point_product") is True, "R1 must preserve higher-point product")
    require(defs["R2"].get("preserves_higher_point_product") is False, "R2 must not preserve arbitrary higher-point product")
    require(defs["R3"].get("mass_dimension") != defs["R4"].get("mass_dimension"), "R3 and R4 mass dimensions must differ")
    require(defs["R3"].get("flow_sign_dlog_dlogE") * defs["R4"].get("flow_sign_dlog_dlogE") < 0, "R3 and R4 flow signs must oppose")


def _check_pythagorean_row(row: dict, label: str, *, allow_zero_missing: bool = False) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    full = frac(row["full"], f"{label}.full")
    proj = frac(row["projected"], f"{label}.projected")
    miss = frac(row["missing"], f"{label}.missing")
    rel_sq = frac(row["relative_missing_sq"], f"{label}.relative_missing_sq")
    require(full > 0, f"{label}: full contraction must be positive")
    require(proj >= 0 and miss >= 0, f"{label}: projected and missing must be nonnegative")
    if not allow_zero_missing:
        require(miss > 0, f"{label}: expected positive missing residual")
    require(full == proj + miss, f"{label}: Pythagorean deficit identity violated")
    require(rel_sq == miss / full, f"{label}: relative_missing_sq != missing / full")
    require(0 <= rel_sq <= 1, f"{label}: relative_missing_sq out of [0,1]")
    close(row["relative_missing_norm"], math.sqrt(float(rel_sq)), f"{label}.relative_missing_norm", rel=1e-12, absolute=1e-14)
    return full, proj, miss, rel_sq


def validate_pillar_b5a(b5a: dict) -> None:
    require(isinstance(b5a, dict), "pillar_b5a must be a dict")
    anchors = GATE["exact_anchors"]
    expected_L = GATE["bandlimits"]
    require(b5a.get("bandlimits") == expected_L, "B5a bandlimits mismatch")

    # 1. Exact band-limit equivalence window theorem
    window = b5a["bandlimit_window"]
    require(len(window) == len(expected_L), "B5a bandlimit_window length mismatch")
    for L, row in zip(expected_L, window, strict=True):
        require(row["L"] == L, f"B5a window L mismatch: {L}")
        require(row["cubic_all_exact"] is True and row["cubic_mismatches"] == 0, f"B5a cubic exactness failed at L={L}")
        for order_key, half_p in (("quartic", 2), ("sextic", 3), ("octic", 4)):
            entry = row[order_key]
            d_max = L // half_p
            require(entry["max_exact_degree"] == d_max, f"B5a {order_key} max_exact_degree mismatch at L={L}")
            require(entry["window_exact_all"] is True, f"B5a {order_key} window exactness failed at L={L}")
            if d_max + 1 <= L:
                require(entry["sharpness_first_failing_degree"] == d_max + 1, f"B5a {order_key} sharpness degree at L={L}")
                require(frac(entry["sharpness_missing_sq"], f"B5a sharpness L={L} {order_key}") > 0, f"B5a {order_key} sharpness residual must be > 0 at L={L}")

    # 2. Exact canonical counterexamples (L=2 quartic, L=4 sextic, L=6 octic)
    ce = b5a["counterexamples"]
    f4, p4, m4, r4 = _check_pythagorean_row(ce["L2_quartic_P2"], "ce.L2_quartic_P2")
    require(f4 == Fraction(anchors["scalar_L2_quartic_full"]), "L=2 quartic full != 3/35")
    require(p4 == Fraction(anchors["scalar_L2_quartic_projected"]), "L=2 quartic projected != 69/1225")
    require(m4 == Fraction(anchors["scalar_L2_quartic_missing"]), "L=2 quartic missing != 36/1225")
    require(r4 == Fraction(anchors["scalar_L2_quartic_rel_sq"]), "L=2 quartic rel_sq != 12/35")

    ce6 = ce["L4_sextic_P2"]
    require(ce6["quartic_agrees"] is True, "L=4 sextic counterexample must agree at quartic order")
    f6, p6, m6, r6 = _check_pythagorean_row(ce6, "ce.L4_sextic_P2")
    require(f6 == Fraction(anchors["scalar_L4_sextic_full"]), "L=4 sextic full != 53/1001")
    require(p6 == Fraction(anchors["scalar_L4_sextic_projected"]), "L=4 sextic projected != 289/5929")
    require(m6 == Fraction(anchors["scalar_L4_sextic_missing"]), "L=4 sextic missing != 324/77077")
    require(r6 == Fraction(anchors["scalar_L4_sextic_rel_sq"]), "L=4 sextic rel_sq != 324/4081")

    ce8 = ce["L6_octic_P2"]
    require(ce8["quartic_agrees"] is True and ce8["sextic_agrees"] is True, "L=6 octic counterexample must agree at quartic and sextic")
    _check_pythagorean_row(ce8, "ce.L6_octic_P2")

    # 3. Scalar (s=0) boundary-mode residuals across L=2..16 for quartic, sextic, octic
    scalar_rows = b5a["scalar_boundary_residuals"]
    require([r["L"] for r in scalar_rows] == expected_L, "scalar_boundary_residuals L grid mismatch")
    for row in scalar_rows:
        L = row["L"]
        require(row["mode_degree"] == L, f"scalar boundary mode_degree != L at L={L}")
        for order_key in ("quartic", "sextic", "octic"):
            _check_pythagorean_row(row[order_key], f"scalar.L{L}.{order_key}")

    # 4. Spin-2 (s=2) tensor-channel residuals across L=2..16 for quartic (s=0 & s=4 crossing), sextic, octic
    spin2_rows = b5a["spin2_tensor_residuals"]
    require([r["L"] for r in spin2_rows] == expected_L, "spin2_tensor_residuals L grid mismatch")
    for row in spin2_rows:
        L = row["L"]
        require(row["mode_degree"] == L, f"spin2 boundary mode_degree != L at L={L}")
        s0_full, _, _, s0_rel = _check_pythagorean_row(row["quartic_s0_channel"], f"spin2.L{L}.q_s0")
        s4_full, _, _, s4_rel = _check_pythagorean_row(row["quartic_s4_channel"], f"spin2.L{L}.q_s4")
        require(s0_full == s4_full, f"spin2 R1 crossing symmetry violated at L={L}")
        if L == 2:
            require(s0_full == Fraction(anchors["spin2_L2_quartic_full"]), "spin2 L=2 full != 10/7")
            require(s0_rel == Fraction(anchors["spin2_L2_quartic_s0_rel_sq"]), "spin2 L=2 s0 rel != 1/70")
            require(s4_rel == Fraction(anchors["spin2_L2_quartic_s4_rel_sq"]), "spin2 L=2 s4 rel != 1")
        elif L == 3:
            require(s0_full == Fraction(anchors["spin2_L3_quartic_full"]), "spin2 L=3 full != 210/143")
            require(s0_rel == Fraction(anchors["spin2_L3_quartic_s0_rel_sq"]), "spin2 L=3 s0 rel != 67/210")
            require(s4_rel == Fraction(anchors["spin2_L3_quartic_s4_rel_sq"]), "spin2 L=3 s4 rel != 1")
        elif L == 4:
            require(s0_full == Fraction(anchors["spin2_L4_quartic_full"]), "spin2 L=4 full != 26550/17017")
            require(s0_rel == Fraction(anchors["spin2_L4_quartic_s0_rel_sq"]), "spin2 L=4 s0 rel != 33922/126555")
            require(s4_rel == Fraction(anchors["spin2_L4_quartic_s4_rel_sq"]), "spin2 L=4 s4 rel != 29792/42185")
        _check_pythagorean_row(row["sextic_s2_channel"], f"spin2.L{L}.sextic")
        _check_pythagorean_row(row["octic_s0_channel"], f"spin2.L{L}.octic")

    # 5. Paper I (1 + eps u) Einstein angular density series & Pade/rational bounds
    ein = b5a["einstein_angular_density"]
    series = ein["L2_series_orders"]
    by_order = {r["order"]: r for r in series}
    require(frac(by_order[2]["R1"], "ein.c2.R1") == Fraction(anchors["einstein_L2_c2"]), "Einstein c2 R1 != 9/5")
    require(frac(by_order[2]["R2"], "ein.c2.R2") == Fraction(anchors["einstein_L2_c2"]), "Einstein c2 R2 != 9/5")
    require(frac(by_order[3]["R1"], "ein.c3.R1") == Fraction(anchors["einstein_L2_c3"]), "Einstein c3 R1 != -9/35")
    require(frac(by_order[3]["R2"], "ein.c3.R2") == Fraction(anchors["einstein_L2_c3"]), "Einstein c3 R2 != -9/35")
    require(frac(by_order[4]["R1"], "ein.c4.R1") == Fraction(anchors["einstein_L2_c4_R1"]), "Einstein c4 R1 != 9/35")
    require(frac(by_order[4]["R2"], "ein.c4.R2") == Fraction(anchors["einstein_L2_c4_R2"]), "Einstein c4 R2 != 531/1225")
    require(
        frac(by_order[4]["R1"], "c4.R1") - frac(by_order[4]["R2"], "c4.R2") == Fraction(anchors["einstein_L2_c4_diff"]),
        "Einstein c4 diff != -216/1225",
    )

    eps_scan = ein["eps_scan"]
    require([r["eps"] for r in eps_scan] == GATE["einstein_density_eps_grid"], "Einstein eps grid mismatch")
    for row in eps_scan:
        eps = row["eps"]
        exact_val = row["R1_exact"]
        lo = float(frac(row["pade_lower_rational"], f"ein.lo.{eps}"))
        hi = float(frac(row["pade_upper_rational"], f"ein.hi.{eps}"))
        require(0 < lo <= exact_val <= hi, f"Einstein Pade bracket violated at eps={eps}")
        require((hi - lo) / exact_val < 1e-6, f"Einstein Pade bracket too loose at eps={eps}")
        r2_errs = row["R2_rel_errors_by_L"]
        require(r2_errs["2"] > 0, f"Einstein L=2 R2 error must be positive at eps={eps}")
        even_Ls = [2, 4, 6, 8, 12, 16]
        errs = [r2_errs[str(L)] for L in even_Ls]
        for prev, nxt in zip(errs[:-1], errs[1:], strict=True):
            require(nxt < prev, f"Einstein R2 error must strictly decrease with even L at eps={eps}")


def validate_pillar_b5b(b5b: dict) -> None:
    require(isinstance(b5b, dict), "pillar_b5b must be a dict")
    expected_thresholds = GATE["c1a_n1_thresholds_GeV"]
    order = GATE["threshold_order"]
    MP = expected_thresholds["M_P"]
    LAM = expected_thresholds["Lambda_sp"]
    LAM_CINF = GATE["calibration_cinf_W411_GeV"]

    # 1. R3 threshold dictionary & strict anti-monotonicity
    r3_rows = b5b["r3_thresholds"]
    require([r["name"] for r in r3_rows] == order, "R3 threshold order mismatch")
    prev_E = 0.0
    prev_kC = math.inf
    for row in r3_rows:
        name = row["name"]
        E = row["energy_GeV"]
        close(E, expected_thresholds[name], f"R3.{name}.energy_GeV", rel=1e-12)
        require(E > prev_E, f"R3 thresholds not strictly increasing at {name}")
        kC_exp = 4.0 * math.pi * (MP / E) ** 2
        cell_exp = 2.0 * kC_exp
        aH_exp = 8.0 * math.pi * kC_exp
        kH_exp = 2.0 * math.pi * kC_exp
        sep_exp = (LAM / E) ** 2
        close(row["kappa_compton_4pi_MP2_over_E2"], kC_exp, f"R3.{name}.kappa_C", rel=1e-12)
        close(row["cell_area_8pi_MP2_over_E2"], cell_exp, f"R3.{name}.cell_area", rel=1e-12)
        close(row["horizon_area_32pi2_MP2_over_E2"], aH_exp, f"R3.{name}.horizon_area", rel=1e-12)
        close(row["horizon_level_kH"], kH_exp, f"R3.{name}.kH", rel=1e-12)
        close(row["area_separation_vs_Lambda_sp"], sep_exp, f"R3.{name}.area_sep", rel=1e-12)
        require(row["kappa_compton_4pi_MP2_over_E2"] < prev_kC, f"kappa_C not strictly decreasing at {name}")
        prev_E = E
        prev_kC = row["kappa_compton_4pi_MP2_over_E2"]

    # 2. Area floors & 15 R4 horizon rungs
    floors = b5b["area_floors"]
    a_min_w48_exp = 32.0 * (math.pi ** 2) * (MP / LAM) ** 2
    a_min_cinf_exp = 32.0 * (math.pi ** 2) * (MP / LAM_CINF) ** 2
    close(floors["recalibrated_W48_A_min_ellP2"], a_min_w48_exp, "A_min_W48", rel=1e-12)
    close(floors["cinf_exact_A_min_ellP2"], a_min_cinf_exp, "A_min_Cinf_exact", rel=1e-12)
    require(floors["inherited_A_min_ellP2"] == 1163623, "inherited A_min != 1163623")
    require(2**20 < floors["inherited_A_min_ellP2"] < floors["recalibrated_W48_A_min_ellP2"] < 2**21, "A_min bracket violated")

    r4_rows = b5b["r4_horizon_rungs"]
    exps = GATE["horizon_area_exponents"]
    require(len(r4_rows) == len(exps), "R4 rung count != 15")
    admitted_count = 0
    prev_comm = None
    for exp_pow, row in zip(exps, r4_rows, strict=True):
        A_exp = 2 ** exp_pow
        k_exp = A_exp // 4
        require(row["A_ellP2"] == A_exp and row["level_k"] == k_exp and row["p"] == k_exp + 2, f"R4 rung A=2^{exp_pow}")
        eC_exp = 2.0 * math.sqrt(math.pi) * MP / math.sqrt(k_exp)
        eH_exp = 2.0 * math.pi * math.sqrt(2.0) * MP / math.sqrt(k_exp)
        close(row["E_compton_GeV"], eC_exp, f"R4.2^{exp_pow}.E_compton", rel=1e-12)
        close(row["E_horizon_GeV"], eH_exp, f"R4.2^{exp_pow}.E_horizon", rel=1e-12)
        close(row["area_ratio_W48"], A_exp / a_min_w48_exp, f"R4.2^{exp_pow}.area_ratio_W48", rel=1e-12)
        expected_admitted = A_exp >= a_min_w48_exp
        require(row["admitted_W48"] is expected_admitted, f"R4.2^{exp_pow} admission flag mismatch")
        require((eH_exp <= LAM) is expected_admitted, f"R4.2^{exp_pow} UV-cutoff monotonicity violated")
        if expected_admitted:
            admitted_count += 1
        comm = row["comm_defect"]
        require(comm > 0, f"R4.2^{exp_pow} comm_defect must be positive")
        if prev_comm is not None:
            ratio = prev_comm / comm
            require(3.9 < ratio < 4.1, f"R4.2^{exp_pow} O(A^-2) doubling ratio violated: {ratio}")
        prev_comm = comm
    require(admitted_count == 4, f"expected 4 admitted rungs, got {admitted_count}")

    # 3. Explicit dimensional & dynamical non-conflation counterexamples
    cx = b5b["counterexamples"]
    c1 = cx["C1_dimensional"]
    require(c1["R3_mass_dim"] == 1 and c1["R4_mass_dim"] == 0, "C1 dimensional mismatch")
    c2 = cx["C2_opposite_flow_sign"]
    close(c2["dlog_kRG_dlogE"], 1.0, "C2 dlog_kRG", rel=0.0, absolute=1e-15)
    close(c2["dlog_kH_dlogE"], -2.0, "C2 dlog_kH", rel=0.0, absolute=1e-15)
    require(c2["sign_product"] < 0, "C2 sign product must be negative")
    c3 = cx["C3_gauge_unification_failure"]
    require(c3["MU_over_k_Amax_GeV_naive"] > 1e9, "C3 naive GeV unification gap must exceed 1e9")
    require(c3["naive_gauge_spread_at_k_Amax"] > 5.0, "C3 naive gauge coupling spread must exceed 5.0")
    require(c3["planck_unit_min_over_Lambda_sp"] > 1e4, "C3 Planck-unit naive identification must violate Lambda_sp by > 1e4")
    c4 = cx["C4_commutator_decay_inversion"]
    require(c4["discrepancy_factor_at_MZ"] > 1e60, "C4 commutator discrepancy at M_Z must exceed 1e60")
    require(c4["discrepancy_factor_at_MU"] > 1e18, "C4 commutator discrepancy at M_U must exceed 1e18")
    close(c4["physical_slope_dlog_comm_dlogE"], 4.0, "C4 physical slope", rel=0.0, absolute=1e-12)
    close(c4["naive_slope_dlog_comm_dlogE"], -2.0, "C4 naive slope", rel=0.0, absolute=1e-12)


def validate_pillar_b5c(lean_rec: dict, gl_rec: dict) -> None:
    lean_cfg = GATE["lean"]
    require(isinstance(lean_rec, dict), "lean_audit must be a dict")
    require(lean_rec.get("version") == lean_cfg["version"], "Lean version mismatch")
    require(lean_rec.get("external_imports") == lean_cfg["external_imports"], "Lean external_imports must be 0")
    require(lean_rec.get("sorry") == lean_cfg["sorry"], "Lean sorry count must be 0")
    require(lean_rec.get("warnings") == lean_cfg["warnings"], "Lean warnings must be 0")
    require(lean_rec.get("axioms") == [], "Lean axioms must be strictly empty []")
    n_thm = lean_rec.get("theorems")
    n_kill = lean_rec.get("semantic_mutations_killed")
    require(isinstance(n_thm, int) and n_thm >= lean_cfg["min_theorems"], "Lean theorem count below minimum")
    require(n_kill == n_thm, "Lean mutation kill rate must be 100%")
    muts = lean_rec.get("mutations")
    require(isinstance(muts, dict) and len(muts) == n_thm, "Lean mutations dict count mismatch")
    for name, m in muts.items():
        require(m.get("rejected") is True, f"Lean mutant not rejected: {name}")
        require(m.get("original") != m.get("mutation"), f"Lean mutant unchanged: {name}")
    require(bool(HEX64.fullmatch(str(lean_rec.get("source_sha256", "")))), "Lean source_sha256 invalid")

    require(isinstance(gl_rec, dict), "gigalean_crossref must be a dict")
    require(gl_rec.get("mode") == "read_only_get_only", "GigaLean mode must be read_only_get_only")
    require(gl_rec.get("vbm_writes_performed") == 0, "GigaLean vbm_writes_performed must be 0")
    records = gl_rec.get("records")
    require(isinstance(records, list), "GigaLean records must be a list")
    expected_targets = [tuple(pair) for pair in GATE["gigalean_targets"]]
    require([(r["repo"], r["path"]) for r in records] == expected_targets, "GigaLean target list mismatch")
    for row in records:
        require(row.get("sorry_count") == 0, f"GigaLean nonzero sorry_count: {row['path']}")
        require(row.get("axiom_count") == 0, f"GigaLean nonzero axiom_count: {row['path']}")
        sha = str(row.get("sha", ""))
        require(bool(HEX40.fullmatch(sha)), f"GigaLean invalid sha: {row['path']}")
        require(row.get("url") == f"https://github.com/{row['repo']}/blob/{sha}/{row['path']}", f"GigaLean url mismatch: {row['path']}")
        decls = row.get("declarations")
        require(isinstance(decls, list) and len(decls) > 0, f"GigaLean empty declarations: {row['path']}")
        require(row.get("declaration_count") == len(decls), f"GigaLean declaration_count mismatch: {row['path']}")
        for d in decls:
            require(isinstance(d.get("name"), str) and bool(d["name"]), f"GigaLean invalid decl name: {row['path']}")
            require(bool(HEX64.fullmatch(str(d.get("signature_sha256", "")))), f"GigaLean invalid signature_sha256: {row['path']}")
        require(row.get("declarations_sha256") == digest(canonical(decls)), f"GigaLean declarations_sha256 mismatch: {row['path']}")
        expected_thms = [d["name"] for d in decls if d.get("kind") in ("lemma", "theorem")]
        require(row.get("theorem_names") == expected_thms, f"GigaLean theorem_names mismatch: {row['path']}")


def validate(packet: dict) -> None:
    require(isinstance(packet, dict), "packet must be a dict")
    finite_tree(packet, no_null=True)
    require(packet.get("track") == GATE["track"], "track mismatch")
    require(packet.get("baseline_commit") == GATE["baseline_commit"], "baseline_commit mismatch")
    require(packet.get("schema") == GATE["schema"], "schema mismatch")
    validate_non_conflation(packet["regulators"])
    validate_pillar_b5a(packet["pillar_b5a"])
    validate_pillar_b5b(packet["pillar_b5b"])
    validate_pillar_b5c(packet["lean_audit"], packet["gigalean_crossref"])


def evaluate(packet: dict) -> dict[str, str]:
    try:
        validate(packet)
    except (KeyError, IndexError, TypeError, AttributeError, ValueError, OverflowError, ZeroDivisionError) as exc:
        return {"verdict": REJECT, "reason": str(exc)}
    return {"verdict": PASS}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(parse(args.packet.read_bytes())), indent=2, sort_keys=True))
