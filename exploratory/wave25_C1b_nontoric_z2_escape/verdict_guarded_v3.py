"""Acyclic Amendment-03 hardened verdict reducer and bound shifted-lattice verifier for Wave 25 C1b.

Keeps all 9 frozen D00 (10ed1cae), D01 (a1ddb135), and D04 (55d77bbd) gate/reducer/test files
0-byte untouched while closing ALL positive-branch forgery findings (cipher #9802/#9822/#9831,
helix #9810/#9834, nickel #9821/#9837, krypton #9819/#9830/#9842, swift-cobalt #9841, swift-voxel #9845):
  1. Geometry-pinned 3x3 chirality Gram M in ordered (A(C_H), A(M_5), A(C_1)) basis exported in G3,
     checked against code-pinned 5M upper triangles & chi(Y4) for B0-B7, and solved live (M g = (0,3,0)^T)
     BEFORE G4 grade routing to bind G4_squared_algebraic = g^T M g and n_D3_without_hypercharge = chi/24 - G4^2/2.
  2. Unconditional G4 obstruction-witness cross-join BEFORE grade routing whenever obstruction_witness_file is present.
  3. Strict hypercharge family check: hypercharge_flux_squared in {12*k^2/5, 60*k^2} (k in Z>=0);
     mixed horizontal orthogonal flux separated into horizontal_orthogonal_flux_squared >= 0 checked
     against krypton #9534/#9540 bounded-coset residue frac(n_0) + m (0 <= m <= floor(n_0)).
  4. Bound shifted_lattice_witness checks: HRR c2^T M c2 == chi(Y4)/3 + 480, rank m >= h22_vert_rank,
     explicit integral vertical embedding E with E^T M E == A_engine and E^T M c2 == c2_vert_engine,
     and orthogonal flux decomposition G4 = G_alg + G_orth bound to p_alg_engine.
  5. Explicit fourfold cohomology-marking ceiling (krypton #9819, cipher #9831 item 3):
     PINNED_FOURFOLD_COHOMOLOGY_MARKINGS is empty ({}) in this lane, so any algebraically consistent
     unmarked abstract shifted_lattice_witness routes strictly to C1B_INCOMPLETE_OR_OPEN (never
     CONDITIONAL or GLOBAL_CANDIDATE); positive schema classes stay defined for future marked lanes.
"""
from __future__ import annotations

from fractions import Fraction as Fr
import hashlib
import math
from pathlib import Path
from types import MappingProxyType
from typing import Any

import verdict as v0
import verdict_guarded_v2 as vg2

ALLOWED_LEAN_AXIOMS: frozenset[str] = vg2.ALLOWED_LEAN_AXIOMS
RAW_RESULT_KEYS: tuple[str, ...] = vg2.RAW_RESULT_KEYS

# Geometry-derived 5*M upper triangles (11,12,13,22,23,33) in ordered (A(C_H), A(M_5), A(C_1)) basis,
# chi(Y4), and h^{2,2}_vert rank for all 8 pinned bases B0-B7 (krypton #9842, cipher #9831).
PINNED_BASE_GEOMETRY_TARGETS: MappingProxyType[str, MappingProxyType[str, Any]] = MappingProxyType(
    {
        "B0_BlGamma_Blp_P3_dP2": MappingProxyType(
            {"chi_Y4": Fr(3294), "h22_vert_rank": 16, "five_M_upper": (26, 24, 0, 44, 3, 36)}
        ),
        "B1_BlGamma4_Blp_P3_dP2": MappingProxyType(
            {"chi_Y4": Fr(2286), "h22_vert_rank": 16, "five_M_upper": (26, 24, 0, 44, 3, 36)}
        ),
        "B2_BlGamma4_Blp_Q3_dP2": MappingProxyType(
            {"chi_Y4": Fr(1854), "h22_vert_rank": 16, "five_M_upper": (26, 24, 0, 44, 3, 36)}
        ),
        "B3_Blp2_B0_dP2_DisjointControl": MappingProxyType(
            {"chi_Y4": Fr(2142), "h22_vert_rank": 18, "five_M_upper": (26, 24, 0, 44, 3, 36)}
        ),
        "B4_BlGamma23_Blp_P1P2_dP2": MappingProxyType(
            {"chi_Y4": Fr(2142), "h22_vert_rank": 18, "five_M_upper": (26, 24, 0, 44, 3, 36)}
        ),
        "B5_BlL3_B0_dP3": MappingProxyType(
            {"chi_Y4": Fr(2838), "h22_vert_rank": 22, "five_M_upper": (26, 24, 0, 38, 3, 36)}
        ),
        "B6_BlL4_BlL3_B0_dP4": MappingProxyType(
            {"chi_Y4": Fr(2382), "h22_vert_rank": 28, "five_M_upper": (26, 24, 0, 32, 3, 36)}
        ),
        "B7_BlL4_BlL3_B0_dP4_FlatOptB": MappingProxyType(
            {"chi_Y4": Fr(2184), "h22_vert_rank": 28, "five_M_upper": (32, 30, 0, 38, 3, 36)}
        ),
    }
)

# Independently pinned fourfold H^4(Y4, Z) cohomology markings (EMPTY in this lane per krypton #9819 & cipher #9831).
# Any algebraically valid abstract shifted_lattice_witness without a pinned marking routes to C1B_INCOMPLETE_OR_OPEN.
PINNED_FOURFOLD_COHOMOLOGY_MARKINGS: MappingProxyType[str, MappingProxyType[str, str]] = MappingProxyType({})


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_hex64(val: Any) -> bool:
    return vg2._is_hex64(val)


def _is_perfect_square_nonneg(n: int) -> bool:
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def is_valid_hypercharge_flux_squared(h: Fr) -> bool:
    """True iff h == 12*k^2/5 or h == 60*k^2 for some integer k >= 0 (cipher #9802 Fix 1)."""
    if h < 0:
        return False
    five_h = h * 5
    if five_h.denominator == 1:
        num = int(five_h.numerator)
        if num % 12 == 0 and _is_perfect_square_nonneg(num // 12):
            return True
    if h.denominator == 1:
        num = int(h.numerator)
        if num % 60 == 0 and _is_perfect_square_nonneg(num // 60):
            return True
    return False


def _solve_3x3_exact(M: list[list[Fr]], rhs: list[Fr]) -> list[Fr] | None:
    """Exact rational 3x3 linear solver via Cramer's rule; returns None if singular."""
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


def verify_frozen_d00_d01_d04_custody(
    gate_dir: Path,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any], dict[str, Any], list[str]]:
    """Verify all 9 frozen D00 + D01 + D04 files against design_gate_amendment_03.json."""
    gate0, amend1, amend2, errors = vg2.verify_frozen_d00_d01_custody(gate_dir)
    try:
        amend3 = v0.strict_load_file(gate_dir / "design_gate_amendment_03.json")
    except Exception as exc:
        errors.append(f"design_gate_amendment_03.json load failed: {exc}")
        return gate0, amend1, amend2, {}, errors

    frozen_pins = amend3.get("frozen_d00_d01_d04_file_sha256")
    if not isinstance(frozen_pins, dict):
        errors.append("design_gate_amendment_03.json missing frozen_d00_d01_d04_file_sha256")
        return gate0, amend1, amend2, amend3, errors

    expected_9 = (
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "design_gate_amendment_01.json",
        "verdict_guarded.py",
        "test_amendment_01.py",
        "design_gate_amendment_02.json",
        "verdict_guarded_v2.py",
        "test_amendment_02.py",
    )
    for fname in expected_9:
        exp_sha = frozen_pins.get(fname)
        fpath = gate_dir / fname
        if not _is_hex64(exp_sha):
            errors.append(f"Invalid pinned D00/D01/D04 sha256 for {fname}")
        elif not fpath.is_file():
            errors.append(f"Missing frozen D00/D01/D04 file: {fname}")
        elif _sha256_file(fpath) != exp_sha:
            errors.append(f"Frozen D00/D01/D04 file mutated: {fname}")

    return gate0, amend1, amend2, amend3, errors


def _parse_exact_frac_list(raw: Any, expected_len: int, errors: list[str], ctx: str) -> list[Fr] | None:
    if not isinstance(raw, list) or len(raw) != expected_len:
        errors.append(f"{ctx} must be length-{expected_len} list[exact rational str]")
        return None
    out: list[Fr] = []
    for i, item in enumerate(raw):
        if type(item) is not str or not item.strip() or "." in item or "e" in item.lower():
            errors.append(f"{ctx}[{i}] invalid exact rational str {item!r}")
            return None
        try:
            out.append(Fr(item))
        except Exception as exc:
            errors.append(f"{ctx}[{i}] parse error: {exc}")
            return None
    return out


def _quad_form(u: list[Fr], M: list[list[int]], v: list[Fr]) -> Fr:
    m = len(M)
    tot = Fr(0)
    for i in range(m):
        ui = u[i]
        if ui == 0:
            continue
        row = M[i]
        for j in range(m):
            if row[j] != 0 and v[j] != 0:
                tot += ui * Fr(row[j]) * v[j]
    return tot


def _verify_shifted_lattice_witness_v3(
    witness: Any,
    *,
    base_id: str,
    chi_Y4: Fr,
    h22_vert_rank: int,
    vert_gram_engine: list[list[int]],
    vert_c2_engine: list[int],
    p_alg_engine: list[Fr],
    expected_g4_alg_sq: Fr,
    expected_orth_sq: Fr,
    expected_g4_total_sq: Fr,
    errors: list[str],
    ctx: str,
) -> tuple[bool | None, bool]:
    """Verify an explicit unimodular shifted-lattice witness BOUND to Y4's vertical lattice.

    Returns (witness_integral, witness_marked_certified):
      - (None, False) with error appended => structural/HRR/embedding/flux violation (GATE_ERROR).
      - (False, False) => valid structure, but G4 + c2/2 is NOT integral.
      - (True, False) => algebraically valid abstract witness, but lacks an independently pinned
        fourfold cohomology marking in PINNED_FOURFOLD_COHOMOLOGY_MARKINGS => routes strictly to
        C1B_INCOMPLETE_OR_OPEN (krypton #9819, cipher #9831 item 3).
      - (True, True) => integral AND certified against an independently pinned cohomology marking
        plus Hodge (2,2) and Kahler primitivity certificates (unreachable in this lane where
        PINNED_FOURFOLD_COHOMOLOGY_MARKINGS is empty).
    """
    if not isinstance(witness, dict):
        errors.append(f"{ctx}.shifted_lattice_witness must be dict")
        return None, False

    # 1. Unimodular symmetric integer Gram matrix M of rank m >= h22_vert_rank
    M = witness.get("gram_matrix")
    c2 = witness.get("c2_coords")
    if not isinstance(M, list) or len(M) == 0:
        errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix must be non-empty square int matrix")
        return None, False
    m = len(M)
    if m < h22_vert_rank:
        errors.append(
            f"{ctx}.shifted_lattice_witness rank m={m} < h22_vert_rank={h22_vert_rank} (cipher #9802 / helix #9810)"
        )
        return None, False
    for r_idx, row in enumerate(M):
        if not isinstance(row, list) or len(row) != m or not all(type(x) is int for x in row):
            errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix[{r_idx}] must be length-{m} list[int]")
            return None, False
    for i in range(m):
        for j in range(i + 1, m):
            if M[i][j] != M[j][i]:
                errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix not symmetric at ({i},{j})")
                return None, False
    det_m = vg2._det_int_matrix(M)
    if abs(det_m) != 1:
        errors.append(f"{ctx}.shifted_lattice_witness.gram_matrix not unimodular (det={det_m})")
        return None, False

    # 2. Characteristic vector c2_coords AND HRR norm c2^T M c2 == chi(Y4)/3 + 240*chi_O_Y
    if not isinstance(c2, list) or len(c2) != m or not all(type(x) is int for x in c2):
        errors.append(f"{ctx}.shifted_lattice_witness.c2_coords must be length-{m} list[int]")
        return None, False
    for i in range(m):
        dot_c2 = sum(M[i][j] * c2[j] for j in range(m))
        if (M[i][i] - dot_c2) % 2 != 0:
            errors.append(f"{ctx}.shifted_lattice_witness.c2_coords not characteristic on basis vector {i}")
            return None, False
    chi_oy = witness.get("chi_O_Y", 2)
    if type(chi_oy) is not int or chi_oy != 2:
        errors.append(f"{ctx}.shifted_lattice_witness.chi_O_Y must be strict int 2 for smooth CY4, got {chi_oy!r}")
        return None, False
    c2_fr = [Fr(x) for x in c2]
    c2_sq = _quad_form(c2_fr, M, c2_fr)
    expected_c2_sq = chi_Y4 / 3 + Fr(240 * chi_oy)
    if c2_sq != expected_c2_sq:
        errors.append(
            f"{ctx}.shifted_lattice_witness HRR c2^2 mismatch: c2^T M c2 = {c2_sq} != chi/3 + 480 = {expected_c2_sq}"
        )
        return None, False

    # 3. Explicit integral vertical-lattice embedding E (m x r) bound to engine Gram & c2 pairings
    E = witness.get("vertical_embedding_E")
    r = h22_vert_rank
    if not isinstance(E, list) or len(E) != m:
        errors.append(
            f"{ctx}.shifted_lattice_witness.vertical_embedding_E must be {m}x{r} integer matrix (helix #9810)"
        )
        return None, False
    for i, row in enumerate(E):
        if not isinstance(row, list) or len(row) != r or not all(type(x) is int for x in row):
            errors.append(f"{ctx}.shifted_lattice_witness.vertical_embedding_E[{i}] must be length-{r} list[int]")
            return None, False

    ME = [[sum(M[i][k] * E[k][a] for k in range(m)) for a in range(r)] for i in range(m)]
    for a in range(r):
        for b in range(r):
            etme_ab = sum(E[i][a] * ME[i][b] for i in range(m))
            if etme_ab != vert_gram_engine[a][b]:
                errors.append(
                    f"{ctx}.shifted_lattice_witness E^T M E[{a}][{b}]={etme_ab} != engine Gram {vert_gram_engine[a][b]}"
                )
                return None, False
    for a in range(r):
        etmc_a = sum(ME[i][a] * c2[i] for i in range(m))
        if etmc_a != vert_c2_engine[a]:
            errors.append(
                f"{ctx}.shifted_lattice_witness E^T M c2[{a}]={etmc_a} != engine c2 pairing {vert_c2_engine[a]}"
            )
            return None, False

    # 4. Explicit orthogonal flux split G4 = G4_alg + G4_orth bound to p_alg_engine & orthogonality
    g4_vec = _parse_exact_frac_list(witness.get("G4_coords"), m, errors, f"{ctx}.shifted_lattice_witness.G4_coords")
    g_alg = _parse_exact_frac_list(
        witness.get("G4_alg_coords"), m, errors, f"{ctx}.shifted_lattice_witness.G4_alg_coords"
    )
    g_orth = _parse_exact_frac_list(
        witness.get("G4_orth_coords"), m, errors, f"{ctx}.shifted_lattice_witness.G4_orth_coords"
    )
    if g4_vec is None or g_alg is None or g_orth is None:
        return None, False

    if any(g4_vec[i] != g_alg[i] + g_orth[i] for i in range(m)):
        errors.append(f"{ctx}.shifted_lattice_witness G4_coords != G4_alg_coords + G4_orth_coords")
        return None, False
    if _quad_form(g_alg, M, g_alg) != expected_g4_alg_sq:
        errors.append(
            f"{ctx}.shifted_lattice_witness G4_alg^2={_quad_form(g_alg, M, g_alg)} != {expected_g4_alg_sq}"
        )
        return None, False
    if _quad_form(g_orth, M, g_orth) != expected_orth_sq:
        errors.append(
            f"{ctx}.shifted_lattice_witness G4_orth^2={_quad_form(g_orth, M, g_orth)} != {expected_orth_sq}"
        )
        return None, False
    if _quad_form(g_alg, M, g_orth) != 0:
        errors.append(f"{ctx}.shifted_lattice_witness G4_alg not orthogonal to G4_orth")
        return None, False
    if _quad_form(g4_vec, M, g4_vec) != expected_g4_total_sq:
        errors.append(
            f"{ctx}.shifted_lattice_witness G4_total^2={_quad_form(g4_vec, M, g4_vec)} != {expected_g4_total_sq}"
        )
        return None, False

    for a in range(r):
        p_orth_a = sum(Fr(ME[i][a]) * g_orth[i] for i in range(m))
        if p_orth_a != 0:
            errors.append(f"{ctx}.shifted_lattice_witness G4_orth not orthogonal to vertical basis[{a}]: {p_orth_a}")
            return None, False
        p_alg_a = sum(Fr(ME[i][a]) * g_alg[i] for i in range(m))
        if p_alg_a != p_alg_engine[a]:
            errors.append(
                f"{ctx}.shifted_lattice_witness E^T M G4_alg[{a}]={p_alg_a} != engine p_alg {p_alg_engine[a]}"
            )
            return None, False

    shifted = [g4_vec[i] + Fr(c2[i], 2) for i in range(m)]
    is_int = all(x.denominator == 1 for x in shifted)
    if not is_int:
        return False, False

    # 5. Fourfold cohomology-marking & Hodge/primitivity gate (krypton #9819, cipher #9831 item 3)
    mark_id = witness.get("cohomology_marking_id")
    mark_sha = witness.get("cohomology_marking_sha256")
    hodge_ok = witness.get("hodge_22_verified")
    prim_ok = witness.get("kahler_primitivity_verified")
    if mark_id is not None or mark_sha is not None:
        # Reject any forged or unrecognized marking claim as GATE_ERROR
        pinned_rec = PINNED_FOURFOLD_COHOMOLOGY_MARKINGS.get(base_id)
        if (
            pinned_rec is None
            or mark_id != pinned_rec.get("marking_id")
            or mark_sha != pinned_rec.get("sha256")
            or hodge_ok is not True
            or prim_ok is not True
        ):
            errors.append(
                f"{ctx}.shifted_lattice_witness unrecognized or unverified cohomology_marking_id={mark_id!r} for {base_id}"
            )
            return None, False
        return True, True

    # Unmarked abstract shifted_lattice_witness: algebraically valid, NOT physically certified -> OPEN
    return True, False


def build_summary_from_results_v3(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> tuple[dict[str, Any] | None, list[str]]:
    """Amendment-03 trust-boundary-closed builder closing cipher #9802/#9831, helix #9810, nickel #9821, krypton #9819/#9830."""
    gdir = gate_dir if gate_dir is not None else base_dir
    gate0, amend1, amend2, amend3, errors = verify_frozen_d00_d01_d04_custody(gdir)
    if errors:
        return None, errors

    if not isinstance(results_manifest, dict):
        return None, ["results_manifest must be dict"]

    missing_m = sorted(set(RAW_RESULT_KEYS) - set(results_manifest.keys()))
    extra_m = sorted(set(results_manifest.keys()) - set(RAW_RESULT_KEYS))
    if missing_m or extra_m:
        return None, [f"results_manifest key mismatch: missing={missing_m}, extra={extra_m}"]

    loaded: dict[str, dict[str, Any]] = {}
    for rel in RAW_RESULT_KEYS:
        exp_sha = results_manifest[rel]
        if not _is_hex64(exp_sha):
            errors.append(f"Invalid manifest sha256 for {rel}: {exp_sha!r}")
            continue
        fpath = (base_dir / rel).resolve()
        try:
            fpath.relative_to(base_dir.resolve())
        except ValueError:
            errors.append(f"Path escape rejected for {rel}")
            continue
        if not fpath.is_file():
            errors.append(f"Missing raw result file: {rel}")
            continue
        actual_sha = _sha256_file(fpath)
        if actual_sha != exp_sha:
            errors.append(f"SHA-256 mismatch on {rel}: expected {exp_sha}, got {actual_sha}")
            continue
        try:
            doc = v0.strict_load_file(fpath)
        except Exception as exc:
            errors.append(f"Strict JSON load failed on {rel}: {exc}")
            continue
        if not isinstance(doc, dict):
            errors.append(f"{rel} top-level must be dict")
            continue
        if doc.get("control_classification") != "physical":
            errors.append(
                f"{rel} control_classification must be strictly 'physical', got {doc.get('control_classification')!r}"
            )
            continue
        loaded[rel] = doc

    if errors:
        return None, errors

    g1_raw = loaded["results/g1_universal_tau41.json"]
    g2_raw = loaded["results/g2_base_family.json"]
    g3_raw = loaded["results/g3_fourfold_flux_rank.json"]
    g4_raw = loaded["results/g4_quantization_tadpole.json"]
    g5_raw = loaded["results/g5_lean_status.json"]
    g6_raw = loaded["results/g6_packaging_status.json"]

    # --- G1: pins, B0 replay, & Z1/Z2 basis-independent invariants ---
    pinned_inputs = gate0["upstream_pinned_inputs"]
    g1_pins = g1_raw.get("upstream_pins_verified")
    pins_verified_count = 0
    if not isinstance(g1_pins, dict):
        errors.append("g1 upstream_pins_verified must be dict")
    else:
        for pin_name, spec in pinned_inputs.items():
            rec = g1_pins.get(pin_name)
            if not isinstance(rec, dict):
                errors.append(f"g1 missing upstream pin record: {pin_name}")
                continue
            if (
                rec.get("sha256") == spec["sha256"]
                and rec.get("bytes") == spec["bytes"]
                and rec.get("verified") is True
            ):
                pins_verified_count += 1
            else:
                errors.append(f"g1 upstream pin mismatch/unverified: {pin_name}")

    b0_targets = amend1["baseline_b0_expected_targets"]
    g1_b0 = g1_raw.get("baseline_b0_replay")
    b0_replay_ok = True
    if not isinstance(g1_b0, dict):
        errors.append("g1 baseline_b0_replay must be dict")
        b0_replay_ok = False
    else:
        for k, spec in b0_targets.items():
            if k not in g1_b0 or g1_b0[k] != spec["value"]:
                errors.append(f"g1 B0 target mismatch on {k}: expected {spec['value']!r}, got {g1_b0.get(k)!r}")
                b0_replay_ok = False

    bi_spec = amend2["basis_independent_b0_targets"]
    g1_bi = g1_raw.get("basis_independent_b0_invariants")
    if not isinstance(g1_bi, dict):
        errors.append("g1 missing basis_independent_b0_invariants (Z1/Z2)")
        b0_replay_ok = False
    else:
        for key in (
            "C_H_M2inv_CH_T",
            "det_C_H_M2inv_CH_T",
            "C3_M3inv_C3_T",
            "det_C3_M3inv_C3_T",
            "basis_free_G4_squared_at_3_0_0",
            "signed_det_3x3_in_ordered_c1_basis",
        ):
            if g1_bi.get(key) != bi_spec[key]:
                errors.append(f"g1 basis_independent_b0_invariants[{key}] mismatch (Z1/Z2)")
                b0_replay_ok = False

    g1_cond = g1_raw.get("conditional_scope_note")
    if pins_verified_count == len(pinned_inputs) and b0_replay_ok:
        g1_grade = "PASS_CONDITIONAL" if (isinstance(g1_cond, str) and g1_cond.strip()) else "VERIFIED_PASS"
    else:
        g1_grade = "FAIL"

    # --- G2: base family ---
    raw_bases = g2_raw.get("bases")
    if not isinstance(raw_bases, list) or len(raw_bases) == 0:
        errors.append("g2 bases must be non-empty list")
        raw_bases = []

    base_ids: set[str] = set()
    picard_ranks: set[int] = set()
    clear_fixed_ids: set[str] = set()
    for idx, b in enumerate(raw_bases):
        if not isinstance(b, dict):
            errors.append(f"g2 bases[{idx}] must be dict")
            continue
        ctx = f"g2.bases[{idx}]"
        bid = vg2._req_nonempty_str(b, "base_id", errors, ctx=ctx)
        if bid is not None:
            if bid in base_ids:
                errors.append(f"g2 duplicate base_id: {bid!r}")
            base_ids.add(bid)
        h11 = vg2._req_nonneg_int(b, "h11_B", errors, ctx=ctx)
        if h11 is not None:
            if h11 < 1:
                errors.append(f"{ctx}: h11_B must be >= 1")
            picard_ranks.add(h11)
        fixed_cnt = vg2._req_nonneg_int(b, "fixed_base_component_count", errors, ctx=ctx)
        c_perp = vg2._req_bool(b, "c_perp_pic_B", errors, ctx=ctx)
        b2_meets = vg2._req_bool(b, "b2_meets_S", errors, ctx=ctx)
        g4_nz = vg2._req_bool(b, "gamma4_nonzero", errors, ctx=ctx)
        smooth = vg2._req_bool(b, "smooth_nontoric_verified", errors, ctx=ctx)
        if smooth is False:
            errors.append(f"{ctx} ({bid}): smooth_nontoric_verified is False")
        if (
            bid is not None
            and fixed_cnt == 0
            and c_perp is True
            and b2_meets is False
            and g4_nz is True
            and smooth is True
        ):
            clear_fixed_ids.add(bid)

    g2_obstructed = vg2._req_bool(g2_raw, "construction_obstructed", errors, ctx="g2")
    if g2_obstructed is True:
        wdoc2 = vg2._load_and_verify_witness_json(g2_raw, base_dir, "g2", errors)
        if wdoc2 is not None:
            wrows2 = wdoc2.get("attempted_bases")
            if not isinstance(wrows2, list) or len(wrows2) == 0:
                errors.append("g2 witness missing non-empty attempted_bases list (Y2)")
            else:
                wids2 = {r.get("base_id") for r in wrows2 if isinstance(r, dict)}
                if not base_ids.issubset(wids2):
                    errors.append("g2 witness attempted_bases does not cover g2 base_ids (Y2)")
        g2_grade = "OBSTRUCTED_SCOPED"
    elif len(base_ids) >= 5 and len(picard_ranks) >= 3:
        g2_grade = "VERIFIED_PASS"
    elif len(base_ids) >= 1:
        g2_grade = "PASS_CONDITIONAL"
    else:
        g2_grade = "FAIL"

    # --- G3: fourfold vertical flux rank, canonical 3x3 chirality Gram M, & vertical product lattice ---
    raw_ff = g3_raw.get("fourfold_bases")
    if not isinstance(raw_ff, list) or len(raw_ff) == 0:
        errors.append("g3 fourfold_bases must be non-empty list")
        raw_ff = []

    ff_by_id: dict[str, dict[str, Any]] = {}
    rank3_ids: set[str] = set()
    for idx, f in enumerate(raw_ff):
        if not isinstance(f, dict):
            errors.append(f"g3 fourfold_bases[{idx}] must be dict")
            continue
        ctx = f"g3.fourfold_bases[{idx}]"
        bid = vg2._req_nonempty_str(f, "base_id", errors, ctx=ctx)
        vrank = vg2._req_nonneg_int(f, "allowed_vertical_flux_rank", errors, ctx=ctx)
        h22_rk = vg2._req_nonneg_int(f, "h22_vert_rank", errors, ctx=ctx)
        c1_ok = vg2._req_bool(f, "c1_Y4_zero_verified", errors, ctx=ctx)
        chi_y4 = vg2._req_fraction_str(f, "chi_Y4", errors, ctx=ctx)
        chi24 = vg2._req_fraction_str(f, "chi_over_24", errors, ctx=ctx)
        if chi_y4 is not None and chi24 is not None and chi_y4 / 24 != chi24:
            errors.append(f"{ctx} ({bid}): chi_Y4/24 != chi_over_24")
        if c1_ok is False:
            errors.append(f"{ctx} ({bid}): c1_Y4_zero_verified is False")

        # Require canonical 3x3 chirality Gram M in ordered (A(C_H), A(M_5), A(C_1)) basis (cipher #9831, krypton #9842)
        cbasis = f.get("chirality_basis_order")
        ctarg = f.get("chirality_target")
        cgram_raw = f.get("chirality_gram_3x3")
        recomputed_g4_sq: Fr | None = None
        recomputed_nd3: Fr | None = None
        if cbasis != ["A(C_H)", "A(M_5)", "A(C_1)"]:
            errors.append(f"{ctx} ({bid}): chirality_basis_order must be ['A(C_H)', 'A(M_5)', 'A(C_1)'], got {cbasis!r}")
        if ctarg != ["0", "3", "0"]:
            errors.append(f"{ctx} ({bid}): chirality_target must be ['0', '3', '0'], got {ctarg!r}")
        M3: list[list[Fr]] | None = None
        if isinstance(cgram_raw, list) and len(cgram_raw) == 3:
            parsed_rows = [_parse_exact_frac_list(cgram_raw[r_i], 3, errors, f"{ctx}.chirality_gram_3x3[{r_i}]") for r_i in range(3)]
            if all(r is not None for r in parsed_rows):
                M3 = [r for r in parsed_rows if r is not None]
                if M3[0][1] != M3[1][0] or M3[0][2] != M3[2][0] or M3[1][2] != M3[2][1]:
                    errors.append(f"{ctx} ({bid}): chirality_gram_3x3 is not symmetric")
                    M3 = None
        else:
            errors.append(f"{ctx} ({bid}): chirality_gram_3x3 must be 3x3 list[list[exact rational str]]")

        # Independently check pinned geometry targets for B0-B7 (krypton #9842) BEFORE solving M g = (0, 3, 0)^T
        if bid is not None and bid in PINNED_BASE_GEOMETRY_TARGETS:
            ptgt = PINNED_BASE_GEOMETRY_TARGETS[bid]
            if chi_y4 is not None and chi_y4 != ptgt["chi_Y4"]:
                errors.append(f"{ctx} ({bid}): chi_Y4={chi_y4} != geometry-pinned {ptgt['chi_Y4']}")
            if h22_rk is not None and h22_rk != ptgt["h22_vert_rank"]:
                errors.append(f"{ctx} ({bid}): h22_vert_rank={h22_rk} != geometry-pinned {ptgt['h22_vert_rank']}")
            if M3 is not None:
                five_m_up = (
                    5 * M3[0][0],
                    5 * M3[0][1],
                    5 * M3[0][2],
                    5 * M3[1][1],
                    5 * M3[1][2],
                    5 * M3[2][2],
                )
                expected_5m = tuple(Fr(x) for x in ptgt["five_M_upper"])
                if five_m_up != expected_5m:
                    errors.append(
                        f"{ctx} ({bid}): 5*M upper triangle {tuple(str(x) for x in five_m_up)} != geometry-pinned {ptgt['five_M_upper']}"
                    )

        if M3 is not None:
            g_sol = _solve_3x3_exact(M3, [Fr(0), Fr(3), Fr(0)])
            if g_sol is None:
                errors.append(f"{ctx} ({bid}): chirality_gram_3x3 is singular")
            else:
                recomputed_g4_sq = sum(g_sol[i] * M3[i][j] * g_sol[j] for i in range(3) for j in range(3))
                if chi24 is not None:
                    recomputed_nd3 = chi24 - recomputed_g4_sq / 2

        # Require vertical product lattice Gram & c2 pairings & algebraic vertical pairings
        vgram = f.get("vertical_product_gram_basis")
        vc2 = f.get("vertical_product_c2_pairings")
        palg_raw = f.get("algebraic_flux_vertical_pairings")
        palg: list[Fr] | None = None
        if h22_rk is not None and h22_rk >= 1:
            if not isinstance(vgram, list) or len(vgram) != h22_rk or not all(
                isinstance(row, list) and len(row) == h22_rk and all(type(x) is int for x in row) for row in vgram
            ):
                errors.append(f"{ctx} ({bid}): vertical_product_gram_basis must be {h22_rk}x{h22_rk} int matrix")
                vgram = None
            if not isinstance(vc2, list) or len(vc2) != h22_rk or not all(type(x) is int for x in vc2):
                errors.append(f"{ctx} ({bid}): vertical_product_c2_pairings must be length-{h22_rk} list[int]")
                vc2 = None
            palg = _parse_exact_frac_list(palg_raw, h22_rk, errors, f"{ctx}.algebraic_flux_vertical_pairings")
        else:
            errors.append(f"{ctx} ({bid}): h22_vert_rank must be >= 1")

        if bid is not None:
            if bid in ff_by_id:
                errors.append(f"g3 duplicate base_id: {bid!r}")
            ff_by_id[bid] = {
                "allowed_vertical_flux_rank": vrank,
                "h22_vert_rank": h22_rk,
                "chi_Y4": chi_y4,
                "chi_over_24": chi24,
                "recomputed_G4_sq": recomputed_g4_sq,
                "recomputed_n_D3": recomputed_nd3,
                "vertical_product_gram_basis": vgram,
                "vertical_product_c2_pairings": vc2,
                "algebraic_flux_vertical_pairings": palg,
            }
            if vrank is not None and vrank >= 3:
                rank3_ids.add(bid)

    if set(ff_by_id.keys()) != base_ids:
        errors.append(f"g3 base_id set mismatch vs g2: g2={sorted(base_ids)}, g3={sorted(ff_by_id.keys())}")

    g3_obstructed = vg2._req_bool(g3_raw, "rank_obstructed", errors, ctx="g3")
    if g3_obstructed is True:
        wdoc3 = vg2._load_and_verify_witness_json(g3_raw, base_dir, "g3", errors)
        if wdoc3 is not None:
            rtbl = wdoc3.get("explicit_base_rank_table")
            if not isinstance(rtbl, list) or len(rtbl) == 0:
                errors.append("g3 witness missing non-empty explicit_base_rank_table (Y2)")
            else:
                w3_map: dict[str, int] = {}
                for ridx, r in enumerate(rtbl):
                    if not isinstance(r, dict):
                        errors.append(f"g3 witness row[{ridx}] not dict")
                        continue
                    rbid = vg2._req_nonempty_str(r, "base_id", errors, ctx=f"g3.witness[{ridx}]")
                    rrk = vg2._req_nonneg_int(r, "allowed_vertical_flux_rank", errors, ctx=f"g3.witness[{ridx}]")
                    if rbid is not None and rrk is not None:
                        w3_map[rbid] = rrk
                if set(w3_map.keys()) != base_ids:
                    errors.append("g3 witness explicit_base_rank_table base_ids do not match g3 (Y2)")
                else:
                    for bid, rrk in w3_map.items():
                        if rrk != ff_by_id[bid]["allowed_vertical_flux_rank"] or rrk >= 3:
                            errors.append(f"g3 witness rank mismatch or >=3 on {bid} (Y2)")
        g3_grade = "OBSTRUCTED_SCOPED"
    else:
        g3_grade = "VERIFIED_PASS"

    # --- G4: Amendment-03 Gram-bound + witness-bound + cohomology-marking-gated evaluation ---
    raw_q = g4_raw.get("quantization_audits")
    if not isinstance(raw_q, list) or len(raw_q) == 0:
        errors.append("g4 quantization_audits must be non-empty list")
        raw_q = []

    q_by_id: dict[str, dict[str, Any]] = {}
    quant_pass_ids: set[str] = set()
    unresolved_quant_ids: set[str] = set()
    for idx, q in enumerate(raw_q):
        if not isinstance(q, dict):
            errors.append(f"g4 quantization_audits[{idx}] must be dict")
            continue
        ctx = f"g4.quantization_audits[{idx}]"
        bid = vg2._req_nonempty_str(q, "base_id", errors, ctx=ctx)
        chi10 = vg2._req_int(q, "chi_10", errors, ctx=ctx)
        chi5m = vg2._req_int(q, "chi_5bar_M", errors, ctx=ctx)
        chih1 = vg2._req_int(q, "chi_H_C1", errors, ctx=ctx)
        chih2 = vg2._req_int(q, "chi_H_C2", errors, ctx=ctx)
        smooth_y4 = vg2._req_bool(q, "smooth_fourfold_verified", errors, ctx=ctx)
        smooth_cy4_premise = vg2._req_bool(q, "smooth_cy4_premise", errors, ctx=ctx)
        g4_sq = vg2._req_fraction_str(q, "G4_squared_algebraic", errors, ctx=ctx)
        nd3 = vg2._req_fraction_str(q, "n_D3_without_hypercharge", errors, ctx=ctx)
        witten_ok = vg2._req_bool(q, "witten_shifted_quantization_integral", errors, ctx=ctx)
        nd3_int = vg2._req_bool(q, "n_D3_integral", errors, ctx=ctx)
        nd3_nonneg = vg2._req_bool(q, "n_D3_nonnegative", errors, ctx=ctx)
        denoms = q.get("n_D3_denominators_over_hypercharge_scan")
        if not isinstance(denoms, list) or len(denoms) == 0 or not all(type(d) is int and d >= 1 for d in denoms):
            errors.append(f"{ctx}: n_D3_denominators_over_hypercharge_scan must be non-empty list[pos int]")

        # Layer 1 (cipher #9831, nickel #9821, krypton #9830/#9842): bind G4^2 & n_D3 to live 3x3 Gram M BEFORE routing
        if bid is not None and bid in ff_by_id:
            rec_g4 = ff_by_id[bid]["recomputed_G4_sq"]
            rec_nd3 = ff_by_id[bid]["recomputed_n_D3"]
            if g4_sq is not None and rec_g4 is not None and g4_sq != rec_g4:
                errors.append(
                    f"{ctx} ({bid}): G4_squared_algebraic={g4_sq} != 3x3 chirality Gram M solve {rec_g4} (nickel #9821 / krypton #9830)"
                )
            if nd3 is not None and rec_nd3 is not None and nd3 != rec_nd3:
                errors.append(
                    f"{ctx} ({bid}): n_D3_without_hypercharge={nd3} != chi/24 - G4_Gram^2/2 = {rec_nd3}"
                )

        # Layer 3 (cipher #9802 Fix 1): hypercharge_flux_squared strictly in {12*k^2/5, 60*k^2} (k in Z>=0)
        hyp_sq = Fr(0)
        if q.get("hypercharge_flux_squared") is not None:
            parsed_h = vg2._req_fraction_str(q, "hypercharge_flux_squared", errors, ctx=ctx)
            if parsed_h is not None:
                if not is_valid_hypercharge_flux_squared(parsed_h):
                    errors.append(
                        f"{ctx} ({bid}): hypercharge_flux_squared={parsed_h} not in frozen families {{12*k^2/5, 60*k^2}} (cipher #9802)"
                    )
                else:
                    hyp_sq = parsed_h

        # Separate optional mixed horizontal orthogonal flux squared (helix #9810, krypton #9534/#9540)
        hor_sq = Fr(0)
        if q.get("horizontal_orthogonal_flux_squared") is not None:
            parsed_hor = vg2._req_fraction_str(q, "horizontal_orthogonal_flux_squared", errors, ctx=ctx)
            if parsed_hor is not None:
                if parsed_hor < 0:
                    errors.append(f"{ctx} ({bid}): horizontal_orthogonal_flux_squared must be >= 0, got {parsed_hor}")
                else:
                    hor_sq = parsed_hor

        orth_sq = hyp_sq + hor_sq
        g4_total_sq = (g4_sq + orth_sq) if g4_sq is not None else None
        nd3_eff: Fr | None = nd3
        if bid is not None and bid in ff_by_id and g4_total_sq is not None:
            chi24_h = ff_by_id[bid]["chi_over_24"]
            if chi24_h is not None:
                nd3_eff = chi24_h - g4_total_sq / 2
                if hor_sq > 0:
                    n0_after_hyp = chi24_h - (g4_sq + hyp_sq) / 2 if g4_sq is not None else None
                    if n0_after_hyp is not None:
                        if ((hor_sq / 2) % 1) != (n0_after_hyp % 1) or (hor_sq / 2) > n0_after_hyp:
                            errors.append(
                                f"{ctx} ({bid}): horizontal_orthogonal_flux_squared/2={hor_sq/2} violates bounded coset (res={n0_after_hyp%1}, max={n0_after_hyp})"
                            )

        # Verify bounded_coset_residue & bounded_coset_m_max if present
        if nd3 is not None and "bounded_coset_residue" in q:
            bcr = vg2._req_fraction_str(q, "bounded_coset_residue", errors, ctx=ctx)
            if bcr is not None and bcr != (nd3 % 1):
                errors.append(f"{ctx} ({bid}): bounded_coset_residue={bcr} != frac(n_D3)={nd3 % 1}")
        if nd3 is not None and "bounded_coset_m_max" in q:
            bcm = vg2._req_nonneg_int(q, "bounded_coset_m_max", errors, ctx=ctx)
            if bcm is not None and bcm != int(nd3 // 1):
                errors.append(f"{ctx} ({bid}): bounded_coset_m_max={bcm} != floor(n_D3)={int(nd3 // 1)}")

        # Layer 4 & 5: Bound shifted_lattice_witness + fourfold cohomology marking gate
        witness_raw = q.get("shifted_lattice_witness")
        witness_integral: bool | None = None
        witness_marked_certified = False
        if witness_raw is not None and bid is not None and bid in ff_by_id and g4_sq is not None and g4_total_sq is not None:
            ff_rec = ff_by_id[bid]
            if (
                ff_rec["chi_Y4"] is not None
                and ff_rec["h22_vert_rank"] is not None
                and ff_rec["vertical_product_gram_basis"] is not None
                and ff_rec["vertical_product_c2_pairings"] is not None
                and ff_rec["algebraic_flux_vertical_pairings"] is not None
            ):
                witness_integral, witness_marked_certified = _verify_shifted_lattice_witness_v3(
                    witness_raw,
                    base_id=bid,
                    chi_Y4=ff_rec["chi_Y4"],
                    h22_vert_rank=ff_rec["h22_vert_rank"],
                    vert_gram_engine=ff_rec["vertical_product_gram_basis"],
                    vert_c2_engine=ff_rec["vertical_product_c2_pairings"],
                    p_alg_engine=ff_rec["algebraic_flux_vertical_pairings"],
                    expected_g4_alg_sq=g4_sq,
                    expected_orth_sq=orth_sq,
                    expected_g4_total_sq=g4_total_sq,
                    errors=errors,
                    ctx=ctx,
                )

        row_unresolved = False
        if bid is not None and bid in ff_by_id and g4_sq is not None and nd3 is not None and nd3_eff is not None:
            chi24 = ff_by_id[bid]["chi_over_24"]
            if chi24 is not None:
                expected_nd3 = chi24 - g4_sq / 2
                if expected_nd3 != nd3:
                    errors.append(
                        f"{ctx} ({bid}): Wu/HRR tadpole mismatch: chi/24 - G4^2/2 = {expected_nd3} != {nd3}"
                    )
            actual_nd3_int = (nd3_eff.denominator == 1)
            actual_nd3_nonneg = (nd3_eff >= 0)
            if nd3_int is not None and nd3_int != actual_nd3_int:
                errors.append(f"{ctx} ({bid}): claimed n_D3_integral={nd3_int} contradicts exact n_D3={nd3_eff}")
            if nd3_nonneg is not None and nd3_nonneg != actual_nd3_nonneg:
                errors.append(
                    f"{ctx} ({bid}): claimed n_D3_nonnegative={nd3_nonneg} contradicts exact n_D3={nd3_eff}"
                )

            if not actual_nd3_int:
                if witten_ok is True:
                    errors.append(
                        f"{ctx} ({bid}): claimed witten_shifted_quantization_integral=True with fractional n_D3={nd3_eff}"
                    )
                if smooth_cy4_premise is not True and witness_integral is not False:
                    row_unresolved = True
            elif actual_nd3_nonneg:
                if witness_raw is None:
                    if witten_ok is True:
                        errors.append(
                            f"{ctx} ({bid}): witten_shifted_quantization_integral=True requires a bound shifted_lattice_witness"
                        )
                    else:
                        row_unresolved = True
                elif witness_integral is False:
                    if witten_ok is True:
                        errors.append(
                            f"{ctx} ({bid}): claimed witten_shifted_quantization_integral=True contradicts witness=False"
                        )
                elif witness_integral is True:
                    if smooth_y4 is not True or smooth_cy4_premise is not True:
                        errors.append(
                            f"{ctx} ({bid}): positive shifted_lattice_witness requires smooth_fourfold_verified & smooth_cy4_premise True"
                        )
                    elif not witness_marked_certified:
                        # krypton #9819 & cipher #9831 item 3: unmarked abstract witness routes strictly to OPEN
                        row_unresolved = True
                    elif witten_ok is not True:
                        errors.append(
                            f"{ctx} ({bid}): certified marked witness requires witten_shifted_quantization_integral=True"
                        )

        # Optional p-local horizontal orthogonal flux coset check
        h_coset = q.get("horizontal_orthogonal_flux_coset")
        if h_coset is not None:
            if not isinstance(h_coset, dict):
                errors.append(f"{ctx}: horizontal_orthogonal_flux_coset must be dict or null")
            else:
                p_val = vg2._req_nonneg_int(h_coset, "prime_p", errors, ctx=f"{ctx}.h_coset")
                h_half = vg2._req_fraction_str(h_coset, "required_h_half_norm_mod_Zp", errors, ctx=f"{ctx}.h_coset")
                if p_val is not None and h_half is not None and nd3 is not None:
                    if p_val < 2 or h_half.denominator != p_val:
                        errors.append(f"{ctx}.h_coset: invalid prime_p/denominator {p_val}/{h_half}")
                    else:
                        diff_p = nd3 - h_half
                        if diff_p.denominator % p_val == 0:
                            errors.append(
                                f"{ctx}.h_coset: required_h_half_norm_mod_Zp={h_half} does not cancel p={p_val} part of n_D3={nd3}"
                            )

        is_quant_pass = (
            bid is not None
            and chi10 == 3
            and chi5m == 3
            and chih1 == 0
            and chih2 == 0
            and smooth_y4 is True
            and smooth_cy4_premise is True
            and witness_integral is True
            and witness_marked_certified is True
            and witten_ok is True
            and nd3_int is True
            and nd3_nonneg is True
        )
        if is_quant_pass:
            quant_pass_ids.add(bid)
        elif row_unresolved:
            if bid is not None:
                unresolved_quant_ids.add(bid)
        else:
            vg2._req_nonempty_str(q, "failing_check", errors, ctx=ctx)

        if bid is not None:
            if bid in q_by_id:
                errors.append(f"g4 duplicate base_id: {bid!r}")
            q_by_id[bid] = {"G4_squared_algebraic": str(g4_sq), "n_D3_without_hypercharge": str(nd3)}

    if set(q_by_id.keys()) != base_ids:
        errors.append(f"g4 base_id set mismatch vs g2: g2={sorted(base_ids)}, g4={sorted(q_by_id.keys())}")

    # Layer 2 (nickel #9821, cipher #9831 item 5): unconditional G4 witness cross-join BEFORE grade routing
    def _verify_g4_obstruction_witness() -> None:
        wdoc4 = vg2._load_and_verify_witness_json(g4_raw, base_dir, "g4", errors)
        if wdoc4 is None:
            return
        btbl = wdoc4.get("explicit_8_base_summary") or wdoc4.get("explicit_base_summary")
        if not isinstance(btbl, list) or len(btbl) == 0:
            errors.append("g4 witness missing non-empty explicit_8_base_summary (Y2)")
            return
        w4_map: dict[str, tuple[str, str]] = {}
        for ridx, r in enumerate(btbl):
            if not isinstance(r, dict):
                errors.append(f"g4 witness row[{ridx}] not dict")
                continue
            rbid = vg2._req_nonempty_str(r, "base_id", errors, ctx=f"g4.witness[{ridx}]")
            rg4 = vg2._req_nonempty_str(r, "G4_squared_algebraic", errors, ctx=f"g4.witness[{ridx}]")
            rnd = vg2._req_nonempty_str(r, "n_D3_without_hypercharge", errors, ctx=f"g4.witness[{ridx}]")
            if rbid is not None and rg4 is not None and rnd is not None:
                w4_map[rbid] = (rg4, rnd)
        if set(w4_map.keys()) != base_ids:
            errors.append("g4 witness base_ids do not match g4 (Y2)")
            return
        for bid, (rg4, rnd) in w4_map.items():
            if (
                bid in q_by_id
                and (
                    rg4 != q_by_id[bid]["G4_squared_algebraic"]
                    or rnd != q_by_id[bid]["n_D3_without_hypercharge"]
                )
            ):
                errors.append(f"g4 witness values mismatch g4 on {bid} (Y2)")

    has_g4_witness_ref = g4_raw.get("obstruction_witness_file") is not None
    if has_g4_witness_ref:
        _verify_g4_obstruction_witness()

    quant_clear_ids = quant_pass_ids & clear_fixed_ids
    if len(quant_pass_ids) >= 1 and len(quant_clear_ids) >= 1:
        g4_grade = "VERIFIED_PASS"
    elif len(quant_pass_ids) >= 1:
        g4_grade = "PASS_CONDITIONAL"
    elif len(unresolved_quant_ids) >= 1:
        g4_grade = "OPEN"
    else:
        if not has_g4_witness_ref:
            # Obstructed branch MUST supply and verify an obstruction witness
            _verify_g4_obstruction_witness()
        g4_grade = "OBSTRUCTED_SCOPED"

    # --- G5: Lean 4.36.0 pure-Init theorem & mutation lists ---
    raw_thms = g5_raw.get("theorems")
    raw_muts = g5_raw.get("mutations")
    lean_zimp = vg2._req_bool(g5_raw, "zero_imports", errors, ctx="g5")
    lean_zforb = vg2._req_bool(g5_raw, "zero_forbidden_tokens", errors, ctx="g5")
    lean_ver = vg2._req_nonempty_str(g5_raw, "lean_version", errors, ctx="g5")
    if lean_ver is not None and lean_ver != "4.36.0":
        errors.append(f"g5 lean_version must be '4.36.0', got {lean_ver!r}")

    lean_thm_count = 0
    lean_zcc = True
    if not isinstance(raw_thms, list):
        errors.append("g5 theorems must be list")
        lean_zcc = False
    else:
        seen_thms: set[str] = set()
        for idx, t in enumerate(raw_thms):
            if not isinstance(t, dict):
                errors.append(f"g5 theorems[{idx}] must be dict")
                lean_zcc = False
                continue
            tname = vg2._req_nonempty_str(t, "name", errors, ctx=f"g5.theorems[{idx}]")
            axioms = t.get("axioms")
            if tname is not None:
                if tname in seen_thms:
                    errors.append(f"g5 duplicate theorem name: {tname!r}")
                seen_thms.add(tname)
            if not isinstance(axioms, list) or not all(type(a) is str for a in axioms):
                errors.append(f"g5 theorem {tname}: axioms must be list[str]")
                lean_zcc = False
                continue
            if not set(axioms).issubset(ALLOWED_LEAN_AXIOMS):
                errors.append(f"g5 theorem {tname}: disallowed axioms {axioms!r}")
                lean_zcc = False
        lean_thm_count = len(seen_thms)

    lean_muts_killed = 0
    if not isinstance(raw_muts, list):
        errors.append("g5 mutations must be list")
    else:
        for idx, m in enumerate(raw_muts):
            if not isinstance(m, dict):
                errors.append(f"g5 mutations[{idx}] must be dict")
                continue
            vg2._req_nonempty_str(m, "name", errors, ctx=f"g5.mutations[{idx}]")
            rej = vg2._req_bool(m, "rejected", errors, ctx=f"g5.mutations[{idx}]")
            if rej is True:
                lean_muts_killed += 1

    g5_grade = (
        "VERIFIED_PASS"
        if (
            lean_thm_count >= 24
            and lean_muts_killed >= 10
            and lean_zimp is True
            and lean_zcc is True
            and lean_zforb is True
        )
        else "FAIL"
    )

    # --- G6: packaging record ---
    xcheck_ok = vg2._req_bool(g6_raw, "zero_import_crosscheck_pass", errors, ctx="g6")
    fig_ok = vg2._req_bool(g6_raw, "figure_arial_only_pass", errors, ctx="g6")
    tamper_ok = vg2._req_bool(g6_raw, "every_leaf_handoff_tamper_pass", errors, ctx="g6")
    spend_usd = vg2._req_nonneg_int(g6_raw, "remote_spend_usd", errors, ctx="g6")
    tracked_runs = vg2._req_nonneg_int(g6_raw, "tracked_runs_count", errors, ctx="g6")
    l3_flag = vg2._req_bool(g6_raw, "link3_full_pass_claimed", errors, ctx="g6")
    l4_flag = vg2._req_bool(g6_raw, "link4_gate5_claimed", errors, ctx="g6")
    d5_flag = vg2._req_bool(g6_raw, "dim5_proton_decay_protected_by_z2", errors, ctx="g6")
    mod_flag = vg2._req_bool(g6_raw, "moduli_stabilization_claimed", errors, ctx="g6")
    c3_flag = vg2._req_bool(g6_raw, "c3_yukawa_rank3_claimed", errors, ctx="g6")

    g6_grade = "VERIFIED_PASS" if (xcheck_ok is True and fig_ok is True and tamper_ok is True) else "FAIL"

    if errors:
        return None, errors

    summary: dict[str, Any] = {
        "schema_version": 1,
        "control_classification": "physical",
        "probe_grades": {
            "G1_upstream_pins_and_universal_tau41_pushforward": g1_grade,
            "G2_nontoric_global_base_family_geometry": g2_grade,
            "G3_multibase_fourfold_vertical_flux_rank": g3_grade,
            "G4_algebraic_g4_quantization_and_tadpole_audit": g4_grade,
            "G5_pure_init_lean_certificates": g5_grade,
            "G6_zero_import_crosscheck_figure_and_packaging": g6_grade,
        },
        "upstream_pins_verified_count": pins_verified_count,
        "upstream_pins_expected_count": 12,
        "baseline_b0_exact_replay_pass": b0_replay_ok,
        "bases_audited_count": len(base_ids),
        "distinct_picard_ranks_count": len(picard_ranks),
        "bases_with_rank_ge_3_vertical_flux": len(rank3_ids),
        "bases_clearing_fixed_base_component": len(clear_fixed_ids),
        "bases_with_quantized_integral_g4_and_positive_tadpole": len(quant_pass_ids),
        "bases_with_zero_forced_fixed_components_and_quantized_g4": len(quant_clear_ids),
        "lean_theorem_count": lean_thm_count,
        "lean_live_mutations_killed": lean_muts_killed,
        "lean_zero_imports": lean_zimp,
        "lean_zero_classical_choice": lean_zcc,
        "lean_zero_forbidden_tokens": lean_zforb,
        "zero_import_crosscheck_pass": xcheck_ok,
        "figure_arial_only_pass": fig_ok,
        "every_leaf_handoff_tamper_pass": tamper_ok,
        "remote_spend_usd": spend_usd,
        "tracked_runs_count": tracked_runs,
        "link3_full_pass_claimed": l3_flag,
        "link4_gate5_claimed": l4_flag,
        "dim5_proton_decay_protected_by_z2": d5_flag,
        "moduli_stabilization_claimed": mod_flag,
        "c3_yukawa_rank3_claimed": c3_flag,
    }
    return summary, []


def evaluate_from_result_files_v3(
    results_manifest: dict[str, str],
    base_dir: Path,
    gate_dir: Path | None = None,
) -> dict[str, Any]:
    """Amendment-03 trust-boundary-closed production entry point."""
    summary, errors = build_summary_from_results_v3(results_manifest, base_dir, gate_dir=gate_dir)
    if errors or summary is None:
        return {
            "overall_verdict": "GATE_ERROR",
            "gate_ok": False,
            "errors": errors,
            "derived_summary": None,
        }
    res = vg2.evaluate_verdict_amendment_02(summary)
    res["derived_summary"] = summary
    return res
