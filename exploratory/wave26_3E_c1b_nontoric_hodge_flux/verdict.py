"""Immutable pre-registered falsification gate and verdict reducer for Wave 26 Track W26-3E.

Enforces exact Freed-Witten shifted integrality, Wu parity, HRR c2^2 = chi/3 + 480,
transversality, D3 tadpole non-negativity and integrality, 3-generation SM chirality,
massless U(1)_Y Stueckelberg decoupling, explicit geometric (2,2) cycle realization
(rejecting proxy arithmetic and unmarked abstract lattices), Lean 4.36.0 pure-Init
verification, Arial-only figure verification, RFC-8259 strict JSON, and Link 4 = OPEN.
"""
from __future__ import annotations

from fractions import Fraction as Fr
import json
from pathlib import Path
from typing import Any

GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"


def _reject_dup_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {token!r}")


def strict_load_json_text(text: str) -> Any:
    return json.loads(
        text,
        object_pairs_hook=_reject_dup_keys,
        parse_constant=_reject_nonfinite_constant,
    )


def strict_load_json_file(path: Path) -> Any:
    return strict_load_json_text(path.read_text(encoding="utf-8"))


def _parse_exact_fraction(val: Any, ctx: str, errors: list[str]) -> Fr | None:
    if type(val) is not str or not val.strip():
        errors.append(f"{ctx}: must be exact rational string, got {val!r}")
        return None
    if "." in val or "e" in val.lower() or "nan" in val.lower() or "inf" in val.lower():
        errors.append(f"{ctx}: decimal/float/non-finite token rejected in exact rational field {val!r}")
        return None
    try:
        return Fr(val)
    except Exception as exc:
        errors.append(f"{ctx}: invalid rational {val!r} ({exc})")
        return None


def _req_bool(obj: dict[str, Any], key: str, ctx: str, errors: list[str]) -> bool | None:
    val = obj.get(key)
    if type(val) is not bool:
        errors.append(f"{ctx}.{key}: must be strict bool, got {val!r}")
        return None
    return val


def _req_int(obj: dict[str, Any], key: str, ctx: str, errors: list[str]) -> int | None:
    val = obj.get(key)
    if type(val) is not int:
        errors.append(f"{ctx}.{key}: must be strict int, got {val!r}")
        return None
    return val


def _req_nonempty_str(obj: dict[str, Any], key: str, ctx: str, errors: list[str]) -> str | None:
    val = obj.get(key)
    if type(val) is not str or not val.strip():
        errors.append(f"{ctx}.{key}: must be non-empty str, got {val!r}")
        return None
    return val


def _solve_3x3_exact(M: list[list[Fr]], rhs: list[Fr]) -> list[Fr] | None:
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, k = M[2]
    det = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g)
    if det == 0:
        return None
    r0, r1, r2 = rhs
    dx = r0 * (e * k - f * h) - b * (r1 * k - f * r2) + c * (r1 * h - e * r2)
    dy = a * (r1 * k - f * r2) - r0 * (d * k - f * g) + c * (d * r2 - r1 * g)
    dz = a * (e * r2 - r1 * h) - b * (d * r2 - r1 * g) + r0 * (d * h - e * g)
    return [dx / det, dy / det, dz / det]


def _quad_form(u: list[Fr], M: list[list[int]], v: list[Fr]) -> Fr:
    m = len(M)
    tot = Fr(0)
    for i in range(m):
        if u[i] == 0:
            continue
        row = M[i]
        for j in range(m):
            if row[j] != 0 and v[j] != 0:
                tot += u[i] * Fr(row[j]) * v[j]
    return tot


def _is_valid_hypercharge_norm(val: Fr, k: int) -> bool:
    if k == 0:
        return False
    return val == Fr(12 * k * k, 5) or val == Fr(60 * k * k, 1)


def _check_realized_certificate(
    cert: Any,
    *,
    base_id: str,
    chi_Y4: Fr,
    c2_sq_hrr: Fr,
    gate: dict[str, Any],
    errors: list[str],
    ctx: str,
) -> bool:
    if not isinstance(cert, dict):
        errors.append(f"{ctx}.realized_flux_certificate must be dict")
        return False

    uses_abs = _req_bool(cert, "uses_unmarked_abstract_lattice", f"{ctx}.realized_flux_certificate", errors)
    if uses_abs is not False:
        errors.append(f"{ctx}: unmarked abstract lattice is strictly forbidden for GEOMETRIC_FLUX_REALIZED_PASS")

    allowed_hodge = set(gate["allowed_hodge_components"])
    allowed_ctypes = set(gate["allowed_geometric_construction_types"])
    forbidden_ctypes = set(gate["forbidden_construction_types"])

    cycle_basis = cert.get("cycle_basis")
    if not isinstance(cycle_basis, list) or len(cycle_basis) == 0:
        errors.append(f"{ctx}.realized_flux_certificate.cycle_basis must be non-empty list")
        return False

    m = len(cycle_basis)
    adj_self: list[int] = []
    c2_pairings: list[int] = []
    seen_ids: set[str] = set()
    for idx, cyc in enumerate(cycle_basis):
        cctx = f"{ctx}.realized_flux_certificate.cycle_basis[{idx}]"
        if not isinstance(cyc, dict):
            errors.append(f"{cctx}: must be dict")
            return False
        cid = _req_nonempty_str(cyc, "cycle_id", cctx, errors)
        if cid is not None:
            if cid in seen_ids:
                errors.append(f"{cctx}: duplicate cycle_id {cid!r}")
            seen_ids.add(cid)
        hcomp = _req_nonempty_str(cyc, "hodge_component", cctx, errors)
        if hcomp is not None and hcomp not in allowed_hodge:
            errors.append(f"{cctx}: invalid hodge_component {hcomp!r}")
        ctype = _req_nonempty_str(cyc, "construction_type", cctx, errors)
        if ctype is not None:
            if ctype in forbidden_ctypes or ctype not in allowed_ctypes:
                errors.append(f"{cctx}: forbidden or uncertified construction_type {ctype!r}")
        _req_nonempty_str(cyc, "defining_equations", cctx, errors)
        eff_ok = _req_bool(cyc, "effective_factors_verified", cctx, errors)
        sm_ok = _req_bool(cyc, "smoothness_verified", cctx, errors)
        wgvw_ok = _req_bool(cyc, "w_gvw_hodge_locus_verified", cctx, errors)
        if eff_ok is not True:
            errors.append(f"{cctx}: effective_factors_verified must be True")
        if sm_ok is not True:
            errors.append(f"{cctx}: smoothness_verified must be True")
        if wgvw_ok is not True:
            errors.append(f"{cctx}: w_gvw_hodge_locus_verified must be True")
        self_int = _req_int(cyc, "adjunction_self_intersection", cctx, errors)
        c2_p = _req_int(cyc, "c2_pairing", cctx, errors)
        if self_int is not None and c2_p is not None:
            if (self_int - c2_p) % 2 != 0:
                errors.append(
                    f"{cctx}: Wu parity violation (Sigma^2={self_int} != c2.Sigma={c2_p} mod 2)"
                )
            adj_self.append(self_int)
            c2_pairings.append(c2_p)

    # Check symmetric integer Gram matrix M matching adjunction self-intersections on diagonal
    M = cert.get("gram_matrix")
    if not isinstance(M, list) or len(M) != m:
        errors.append(f"{ctx}.realized_flux_certificate.gram_matrix must be {m}x{m} int matrix")
        return False
    for r_idx, row in enumerate(M):
        if not isinstance(row, list) or len(row) != m or not all(type(x) is int for x in row):
            errors.append(f"{ctx}.realized_flux_certificate.gram_matrix[{r_idx}] must be length-{m} list[int]")
            return False
    for i in range(m):
        if len(adj_self) == m and M[i][i] != adj_self[i]:
            errors.append(
                f"{ctx}.gram_matrix[{i}][{i}]={M[i][i]} != adjunction_self_intersection {adj_self[i]}"
            )
        for j in range(i + 1, m):
            if M[i][j] != M[j][i]:
                errors.append(f"{ctx}.gram_matrix not symmetric at ({i},{j})")

    # Parse exact coordinates for c2, G4, and shifted G4 + c2/2
    def _parse_vec(field: str) -> list[Fr] | None:
        raw = cert.get(field)
        if not isinstance(raw, list) or len(raw) != m:
            errors.append(f"{ctx}.realized_flux_certificate.{field} must be length-{m} list[exact rational str]")
            return None
        parsed = [_parse_exact_fraction(raw[i], f"{ctx}.{field}[{i}]", errors) for i in range(m)]
        if any(x is None for x in parsed):
            return None
        return [x for x in parsed if x is not None]

    c2_coords = _parse_vec("c2_coords_in_basis")
    g4_coords = _parse_vec("G4_coords_in_basis")
    shifted_coords = _parse_vec("shifted_flux_coords_in_basis")
    if c2_coords is None or g4_coords is None or shifted_coords is None:
        return False

    # Verify c2_coords reproduces c2_pairings and HRR c2^2
    if len(c2_pairings) == m:
        for i in range(m):
            dot_i = sum(Fr(M[i][j]) * c2_coords[j] for j in range(m))
            if dot_i != Fr(c2_pairings[i]):
                errors.append(
                    f"{ctx}: (M * c2_coords)[{i}]={dot_i} != cycle c2_pairing {c2_pairings[i]}"
                )
    c2_sq_basis = _quad_form(c2_coords, M, c2_coords)
    if c2_sq_basis != c2_sq_hrr:
        errors.append(
            f"{ctx}: HRR c2^2 mismatch in geometric cycle basis: {c2_sq_basis} != {c2_sq_hrr}"
        )

    # 1. Freed-Witten shifted integrality: shifted_coords == G4_coords + c2_coords/2 in Z^m
    for i in range(m):
        expected_shift = g4_coords[i] + c2_coords[i] / 2
        if shifted_coords[i] != expected_shift:
            errors.append(
                f"{ctx}: shifted_flux_coords_in_basis[{i}]={shifted_coords[i]} != G4 + c2/2 = {expected_shift}"
            )
        if shifted_coords[i].denominator != 1:
            errors.append(
                f"{ctx}: Freed-Witten shifted integrality violated at basis[{i}]: {shifted_coords[i]} not in Z"
            )
        # Pairing of shifted flux with every basis cycle must also be integral
        pair_i = sum(Fr(M[i][j]) * shifted_coords[j] for j in range(m))
        if pair_i.denominator != 1:
            errors.append(
                f"{ctx}: Freed-Witten pairing violated on cycle[{i}]: (G4+c2/2).Sigma_i = {pair_i} not in Z"
            )

    # 2. Exact transversality
    for tfield in ("transversality_pairings_D_D", "transversality_pairings_U_D", "su5_cartan_base_pairings"):
        raw_t = cert.get(tfield)
        if not isinstance(raw_t, list) or len(raw_t) == 0:
            errors.append(f"{ctx}.{tfield} must be non-empty list[exact rational str]")
            continue
        for idx_t, item_t in enumerate(raw_t):
            fv = _parse_exact_fraction(item_t, f"{ctx}.{tfield}[{idx_t}]", errors)
            if fv is not None and fv != 0:
                errors.append(f"{ctx}.{tfield}[{idx_t}]={fv} != 0 (transversality or gauge invariance broken)")

    # 3. Exact G4^2 and D3 tadpole bound N_D3 = chi/24 - G4^2/2 in Z_{>=0}
    g4_sq_claimed = _parse_exact_fraction(cert.get("G4_squared"), f"{ctx}.G4_squared", errors)
    nd3_claimed = _parse_exact_fraction(cert.get("N_D3"), f"{ctx}.N_D3", errors)
    g4_sq_live = _quad_form(g4_coords, M, g4_coords)
    if g4_sq_claimed is not None and g4_sq_claimed != g4_sq_live:
        errors.append(f"{ctx}: G4_squared={g4_sq_claimed} != live G4^T M G4={g4_sq_live}")
    nd3_live = chi_Y4 / 24 - g4_sq_live / 2
    if nd3_claimed is not None and nd3_claimed != nd3_live:
        errors.append(f"{ctx}: N_D3={nd3_claimed} != live chi/24 - G4^2/2={nd3_live}")
    if nd3_live.denominator != 1:
        errors.append(f"{ctx}: D3 tadpole N_D3={nd3_live} is not an integer")
    if nd3_live < 0:
        errors.append(f"{ctx}: D3 tadpole bound violated: N_D3={nd3_live} < 0")

    # 4. Exact 3-generation SM chirality & massless U(1)_Y
    chirs = cert.get("chiralities")
    if not isinstance(chirs, dict):
        errors.append(f"{ctx}.chiralities must be dict")
    else:
        for ck, expected_str in gate["required_chiralities"].items():
            fv = _parse_exact_fraction(chirs.get(ck), f"{ctx}.chiralities.{ck}", errors)
            if fv is not None and fv != Fr(expected_str):
                errors.append(f"{ctx}.chiralities.{ck}={fv} != required {expected_str}")
        c10 = _parse_exact_fraction(chirs.get("chi_10"), f"{ctx}.chiralities.chi_10", [])
        c5m = _parse_exact_fraction(chirs.get("chi_5bar_M"), f"{ctx}.chiralities.chi_5bar_M", [])
        ch1 = _parse_exact_fraction(chirs.get("chi_H_C1"), f"{ctx}.chiralities.chi_H_C1", [])
        ch2 = _parse_exact_fraction(chirs.get("chi_H_C2"), f"{ctx}.chiralities.chi_H_C2", [])
        if None not in (c10, c5m, ch1, ch2) and (c10 - (c5m + ch1 + ch2)) != 0:
            errors.append(f"{ctx}: SU(5)^3 chiral anomaly nonzero")

    hyp_k = _req_int(cert, "hypercharge_k", ctx, errors)
    hyp_sq = _parse_exact_fraction(cert.get("hypercharge_flux_squared"), f"{ctx}.hypercharge_flux_squared", errors)
    u1y_ok = _req_bool(cert, "massless_u1_y_verified", ctx, errors)
    if hyp_k is not None and hyp_k == 0:
        errors.append(f"{ctx}: hypercharge_k must be nonzero to break SU(5) -> SM")
    if hyp_k is not None and hyp_sq is not None and not _is_valid_hypercharge_norm(hyp_sq, hyp_k):
        errors.append(f"{ctx}: hypercharge_flux_squared={hyp_sq} invalid for k={hyp_k}")
    if u1y_ok is not True:
        errors.append(f"{ctx}: massless_u1_y_verified must be True")

    # 5. Explicit Hodge (2,2) basis decomposition sum check
    hdec = cert.get("hodge_decomposition")
    if not isinstance(hdec, dict):
        errors.append(f"{ctx}.hodge_decomposition must be dict")
    else:
        parts = [
            _parse_exact_fraction(hdec.get(k), f"{ctx}.hodge_decomposition.{k}", errors)
            for k in ("vertical_norm_sq", "remainder_norm_sq", "horizontal_norm_sq", "cross_terms_norm_sq")
        ]
        if all(p is not None for p in parts):
            tot_h = sum(p for p in parts if p is not None)
            if tot_h != g4_sq_live:
                errors.append(f"{ctx}: hodge_decomposition sum {tot_h} != G4^2 {g4_sq_live}")

    return len(errors) == 0


def evaluate_results(doc: Any, gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministic falsification gate reducer returning GEOMETRIC_FLUX_REALIZED_PASS, SCOPED_OBSTRUCTION, or GATE_ERROR."""
    g = gate if gate is not None else strict_load_json_file(GATE_PATH)
    errors: list[str] = []

    if not isinstance(doc, dict):
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": ["top-level payload must be dict"]}

    if doc.get("schema_version") != 1:
        errors.append(f"schema_version must be 1, got {doc.get('schema_version')!r}")
    if doc.get("track_id") != g["track_id"]:
        errors.append(f"track_id mismatch: {doc.get('track_id')!r} != {g['track_id']!r}")
    if doc.get("control_classification") != "physical":
        errors.append(f"control_classification must be 'physical', got {doc.get('control_classification')!r}")
    if doc.get("upstream_c1b_commit") != g["upstream_c1b_readonly_commit"]:
        errors.append("upstream_c1b_commit mismatch")
    if doc.get("origin_main_commit") != g["origin_main_commit"]:
        errors.append("origin_main_commit mismatch")
    if doc.get("quarantined_commits_excluded") is not True:
        errors.append("quarantined_commits_excluded must be True")

    # Link 4 hard-freeze & non-overclaiming locks
    if doc.get("link4_status") != g["guardrails"]["link4_status_required"]:
        errors.append(
            f"link4_status must be {g['guardrails']['link4_status_required']!r}, got {doc.get('link4_status')!r}"
        )
    nof = doc.get("non_overclaiming_flags")
    if not isinstance(nof, dict):
        errors.append("non_overclaiming_flags must be dict")
    else:
        for k, exp_v in g["guardrails"]["mandatory_non_overclaiming_flags"].items():
            if nof.get(k) is not exp_v:
                errors.append(f"non_overclaiming_flags.{k} must be {exp_v!r}, got {nof.get(k)!r}")

    cb = doc.get("compute_budget")
    if not isinstance(cb, dict):
        errors.append("compute_budget must be dict")
    else:
        if cb.get("remote_spend_usd") != 0:
            errors.append(f"remote_spend_usd must be 0, got {cb.get('remote_spend_usd')!r}")
        if cb.get("tracked_runs_count") != 0:
            errors.append(f"tracked_runs_count must be 0, got {cb.get('tracked_runs_count')!r}")

    # Lean 4.36.0 pure-Init check
    lean_rec = doc.get("lean_certificate")
    lreq = g["lean_requirements"]
    if not isinstance(lean_rec, dict):
        errors.append("lean_certificate must be dict")
    else:
        if lean_rec.get("lean_version") != lreq["lean_version"]:
            errors.append(f"lean_version must be {lreq['lean_version']!r}")
        if lean_rec.get("zero_imports") is not True:
            errors.append("lean_certificate.zero_imports must be True")
        if lean_rec.get("zero_sorry_and_forbidden_tokens") is not True:
            errors.append("lean_certificate.zero_sorry_and_forbidden_tokens must be True")
        if lean_rec.get("zero_custom_axioms") is not True:
            errors.append("lean_certificate.zero_custom_axioms must be True")
        tcnt = _req_int(lean_rec, "theorem_count", "lean_certificate", errors)
        mcnt = _req_int(lean_rec, "live_mutations_killed", "lean_certificate", errors)
        if tcnt is not None and tcnt < lreq["min_theorem_count"]:
            errors.append(f"lean theorem_count={tcnt} < required {lreq['min_theorem_count']}")
        if mcnt is not None and mcnt < lreq["min_live_mutations_killed"]:
            errors.append(f"lean live_mutations_killed={mcnt} < required {lreq['min_live_mutations_killed']}")
        axs = lean_rec.get("axioms_used")
        if not isinstance(axs, list) or not all(type(a) is str for a in axs):
            errors.append("lean_certificate.axioms_used must be list[str]")
        elif not set(axs).issubset(set(lreq["allowed_axioms"])):
            errors.append(f"disallowed Lean axioms: {sorted(set(axs) - set(lreq['allowed_axioms']))}")

    # Arial-only figure verification check
    fig_rec = doc.get("figure_verification")
    freq = g["figure_requirements"]
    if not isinstance(fig_rec, dict):
        errors.append("figure_verification must be dict")
    else:
        _req_nonempty_str(fig_rec, "pdf_path", "figure_verification", errors)
        _req_nonempty_str(fig_rec, "png_path", "figure_verification", errors)
        if fig_rec.get("dpi") != freq["dpi"]:
            errors.append(f"figure dpi must be {freq['dpi']}, got {fig_rec.get('dpi')!r}")
        if fig_rec.get("arial_only_pdffonts_verified") is not True:
            errors.append("figure_verification.arial_only_pdffonts_verified must be True")
        ff = fig_rec.get("forbidden_fonts_found")
        if not isinstance(ff, list) or len(ff) != 0:
            errors.append(f"figure forbidden_fonts_found must be empty list, got {ff!r}")

    # Open scope limits must be honestly recorded
    osl = doc.get("open_scope_limits")
    if not isinstance(osl, list) or len(osl) == 0 or not all(type(s) is str and s.strip() for s in osl):
        errors.append("open_scope_limits must be non-empty list[non-empty str]")

    # Base-by-base exact verification against pinned 4c4cf0f3 geometry
    raw_bases = doc.get("bases")
    pinned = g["pinned_target_bases"]
    if not isinstance(raw_bases, list):
        errors.append("bases must be list")
        raw_bases = []

    seen_bases: set[str] = set()
    realized_bases: list[str] = []
    obstructed_bases: list[str] = []
    allowed_hodge = set(g["allowed_hodge_components"])
    allowed_obs = set(g["allowed_obstruction_codes"])
    hyp_req = g["required_hypercharge_decoupling"]

    for idx, b in enumerate(raw_bases):
        ctx = f"bases[{idx}]"
        if not isinstance(b, dict):
            errors.append(f"{ctx} must be dict")
            continue
        bid = _req_nonempty_str(b, "base_id", ctx, errors)
        if bid is None:
            continue
        if bid in seen_bases:
            errors.append(f"{ctx}: duplicate base_id {bid!r}")
            continue
        seen_bases.add(bid)
        if bid not in pinned:
            errors.append(f"{ctx}: unrecognized base_id {bid!r}")
            continue
        tgt = pinned[bid]

        chi_y4 = _parse_exact_fraction(b.get("chi_Y4"), f"{ctx}.chi_Y4", errors)
        chi24 = _parse_exact_fraction(b.get("chi_over_24"), f"{ctx}.chi_over_24", errors)
        c2_hrr = _parse_exact_fraction(b.get("c2_sq_hrr"), f"{ctx}.c2_sq_hrr", errors)
        c2_vert = _parse_exact_fraction(b.get("c2_sq_vertical_proj"), f"{ctx}.c2_sq_vertical_proj", errors)
        c2_mod8 = _req_int(b, "c2_sq_mod_8", ctx, errors)
        h22_rk = _req_int(b, "h22_vert_rank", ctx, errors)

        if chi_y4 is not None and chi_y4 != Fr(tgt["chi_Y4"]):
            errors.append(f"{ctx} ({bid}): chi_Y4={chi_y4} != pinned {tgt['chi_Y4']}")
        if chi24 is not None and chi24 != Fr(tgt["chi_over_24"]):
            errors.append(f"{ctx} ({bid}): chi_over_24={chi24} != pinned {tgt['chi_over_24']}")
        if c2_hrr is not None and c2_hrr != Fr(tgt["c2_sq_hrr"]):
            errors.append(f"{ctx} ({bid}): c2_sq_hrr={c2_hrr} != pinned {tgt['c2_sq_hrr']}")
        if chi_y4 is not None and c2_hrr is not None and c2_hrr != chi_y4 / 3 + 480:
            errors.append(f"{ctx} ({bid}): HRR c2^2 != chi/3 + 480")
        if c2_vert is not None and c2_hrr is not None and c2_vert != c2_hrr:
            errors.append(f"{ctx} ({bid}): c2_sq_vertical_proj={c2_vert} != c2_sq_hrr={c2_hrr}")
        if c2_mod8 is not None and c2_mod8 != tgt["c2_sq_mod_8"]:
            errors.append(f"{ctx} ({bid}): c2_sq_mod_8={c2_mod8} != pinned {tgt['c2_sq_mod_8']}")
        if h22_rk is not None and h22_rk != tgt["h22_vert_rank"]:
            errors.append(f"{ctx} ({bid}): h22_vert_rank={h22_rk} != pinned {tgt['h22_vert_rank']}")

        # Live 3x3 chirality Gram check against pinned 5M upper triangle
        cgram = b.get("chirality_gram_3x3")
        g4_alg = _parse_exact_fraction(b.get("G4_alg_squared"), f"{ctx}.G4_alg_squared", errors)
        nd3_no = _parse_exact_fraction(b.get("n_D3_without_hypercharge"), f"{ctx}.n_D3_without_hypercharge", errors)
        if not isinstance(cgram, list) or len(cgram) != 3 or not all(isinstance(r, list) and len(r) == 3 for r in cgram):
            errors.append(f"{ctx} ({bid}): chirality_gram_3x3 must be 3x3 list")
        else:
            M3 = [
                [_parse_exact_fraction(cgram[i][j], f"{ctx}.chirality_gram_3x3[{i}][{j}]", errors) for j in range(3)]
                for i in range(3)
            ]
            if all(M3[i][j] is not None for i in range(3) for j in range(3)):
                M3f = [[M3[i][j] for j in range(3)] for i in range(3)]
                upper = [int(5 * M3f[0][0]), int(5 * M3f[0][1]), int(5 * M3f[0][2]),
                         int(5 * M3f[1][1]), int(5 * M3f[1][2]), int(5 * M3f[2][2])]
                if any((5 * M3f[i][j]).denominator != 1 for i in range(3) for j in range(3)) or upper != tgt["five_M_upper"]:
                    errors.append(f"{ctx} ({bid}): 5*M upper triangle mismatch against pinned C1b target")
                sol = _solve_3x3_exact(M3f, [Fr(0), Fr(3), Fr(0)])
                if sol is None:
                    errors.append(f"{ctx} ({bid}): singular 3x3 chirality Gram")
                else:
                    g4_live = sum(sol[i] * M3f[i][j] * sol[j] for i in range(3) for j in range(3))
                    if g4_alg is not None and g4_alg != g4_live:
                        errors.append(f"{ctx} ({bid}): G4_alg_squared={g4_alg} != live {g4_live}")
                    if chi_y4 is not None and nd3_no is not None and nd3_no != chi_y4 / 24 - g4_live / 2:
                        errors.append(f"{ctx} ({bid}): n_D3_without_hypercharge={nd3_no} != live {chi_y4 / 24 - g4_live / 2}")

        # Massless hypercharge geometry check
        hg = b.get("hypercharge_geometry")
        if not isinstance(hg, dict):
            errors.append(f"{ctx}.hypercharge_geometry must be dict")
        else:
            if hg.get("c_squared") != hyp_req["c_squared"]:
                errors.append(f"{ctx}: hypercharge c_squared must be {hyp_req['c_squared']}")
            if hg.get("c_perp_pic_B") is not hyp_req["c_perp_pic_B"]:
                errors.append(f"{ctx}: hypercharge c_perp_pic_B must be True (massless U(1)_Y)")
            if hg.get("c_dot_T10") != hyp_req["c_dot_T10"]:
                errors.append(f"{ctx}: hypercharge c_dot_T10 must be 0")
            if hg.get("c_dot_M5") != hyp_req["c_dot_M5"]:
                errors.append(f"{ctx}: hypercharge c_dot_M5 must be 0")
            if hg.get("abs_c_dot_C1") != hyp_req["abs_c_dot_C1"]:
                errors.append(f"{ctx}: hypercharge abs_c_dot_C1 must be 1")
            if hg.get("stueckelberg_massless_verified") is not True:
                errors.append(f"{ctx}: stueckelberg_massless_verified must be True")

        # Audited explicit geometric (2,2) cycle families must cover all 3 Hodge components
        gca = b.get("geometric_cycles_audited")
        if not isinstance(gca, list) or len(gca) == 0:
            errors.append(f"{ctx}.geometric_cycles_audited must be non-empty list")
        else:
            covered_comps: set[str] = set()
            for gidx, fam in enumerate(gca):
                fctx = f"{ctx}.geometric_cycles_audited[{gidx}]"
                if not isinstance(fam, dict):
                    errors.append(f"{fctx}: must be dict")
                    continue
                _req_nonempty_str(fam, "family_id", fctx, errors)
                hc = _req_nonempty_str(fam, "hodge_component", fctx, errors)
                if hc is not None:
                    if hc not in allowed_hodge:
                        errors.append(f"{fctx}: invalid hodge_component {hc!r}")
                    else:
                        covered_comps.add(hc)
                _req_nonempty_str(fam, "construction_type", fctx, errors)
                _req_nonempty_str(fam, "defining_equations", fctx, errors)
                ccnt = _req_int(fam, "cycle_count", fctx, errors)
                if ccnt is not None and ccnt < 0:
                    errors.append(f"{fctx}: cycle_count must be >= 0")
                _req_bool(fam, "wu_parity_all_pass", fctx, errors)
                _req_bool(fam, "smoothness_verified", fctx, errors)
                _req_bool(fam, "gauge_preserving_verified", fctx, errors)
            missing_comps = sorted(allowed_hodge - covered_comps)
            if missing_comps:
                errors.append(f"{ctx}: geometric_cycles_audited missing Hodge components {missing_comps}")

        # Status branch: REALIZED vs OBSTRUCTED
        status = b.get("flux_realization_status")
        if status == "REALIZED":
            if chi_y4 is not None and c2_hrr is not None:
                _check_realized_certificate(
                    b.get("realized_flux_certificate"),
                    base_id=bid,
                    chi_Y4=chi_y4,
                    c2_sq_hrr=c2_hrr,
                    gate=g,
                    errors=errors,
                    ctx=ctx,
                )
            realized_bases.append(bid)
        elif status == "OBSTRUCTED":
            obs = b.get("obstruction_certificate")
            if not isinstance(obs, dict):
                errors.append(f"{ctx}.obstruction_certificate must be dict")
            else:
                codes = obs.get("obstruction_codes")
                if not isinstance(codes, list) or len(codes) == 0 or not all(c in allowed_obs for c in codes):
                    errors.append(f"{ctx}.obstruction_certificate.obstruction_codes invalid: {codes!r}")
                _req_nonempty_str(obs, "exact_witness_summary", f"{ctx}.obstruction_certificate", errors)
                _req_nonempty_str(obs, "open_scope_note", f"{ctx}.obstruction_certificate", errors)
                t_cyc = _req_int(obs, "tested_cycle_count", f"{ctx}.obstruction_certificate", errors)
                surv = _req_int(obs, "survivors_count", f"{ctx}.obstruction_certificate", errors)
                if t_cyc is not None and t_cyc < 1:
                    errors.append(f"{ctx}: tested_cycle_count must be >= 1")
                if surv is not None and surv != 0:
                    errors.append(f"{ctx}: OBSTRUCTED base must have survivors_count == 0, got {surv}")
            obstructed_bases.append(bid)
        else:
            errors.append(f"{ctx}.flux_realization_status must be 'REALIZED' or 'OBSTRUCTED', got {status!r}")

    missing_bases = sorted(set(pinned.keys()) - seen_bases)
    if missing_bases:
        errors.append(f"Missing required target bases: {missing_bases}")

    if errors:
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": errors,
            "realized_bases": [],
            "obstructed_bases": [],
        }

    if len(realized_bases) >= 1:
        verdict = "GEOMETRIC_FLUX_REALIZED_PASS"
    else:
        verdict = "SCOPED_OBSTRUCTION"

    return {
        "overall_verdict": verdict,
        "gate_ok": True,
        "errors": [],
        "realized_bases": sorted(realized_bases),
        "obstructed_bases": sorted(obstructed_bases),
    }


def evaluate_results_file(path: Path, gate_path: Path | None = None) -> dict[str, Any]:
    try:
        doc = strict_load_json_file(path)
    except Exception as exc:
        return {"overall_verdict": "GATE_ERROR", "gate_ok": False, "errors": [f"JSON parse error: {exc}"]}
    g = strict_load_json_file(gate_path if gate_path is not None else GATE_PATH)
    return evaluate_results(doc, g)
