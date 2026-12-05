"""Wave 25 A4b M4: Erratum-60 Cross-Channel SM Admission Contract (c5_sm_contract_v1).

Consumes upstream Lane A & Track 24M artifacts read-only via SHA-256 provenance pinned in
design_gate.json (does NOT duplicate Track 24M's 4-graviton C5 v2.2 classifier).

Enforces six fail-closed cross-channel alignment and integrity guards:
  1. unit_match_M_2m         : rejects M=m vs M=2m (16x on g2/f2, 4x on beta) clashes.
  2. graviton_pole_norm      : enforces explicit reduced M_P (pole_coeff=1) vs non-reduced
                               M_Pl (pole_coeff=8 AND planck_conversion_8pi_applied=true).
  3. beta_factor2_guard      : enforces BDS08 vs Lorentzian sign convention AND rejects
                               HMRV's printed 1/2-size beta_hat as a primary baseline
                               (only admissible as an explicit sensitivity row).
  4. w_boson_present         : holds any SM light spectrum missing W+- EH or W+- DH (C*FF).
  5. m_ir_negativity_disclosed: binds cutoff PASS strictly to a verified continuum interval
                               enclosure (exact rational Hankel-envelope verifier on [10, b_max]
                               + SHA-256-verified M3 artifact for [0, 10] and crossing bracket)
                               OR a quantitative, artifact-backed eikonal_tail_budget (rejecting
                               asymptotic-only admissions and bare Boolean tail budgets).
  6. erratum60_7slot_registry: enforces all 7 Erratum-60 roles with role-specific committed
                               paths, commits, pairwise-distinct non-degenerate SHA-256 digests,
                               and on-disk digest verification before LINK1-PASS; production
                               stays LINK1-CONDITIONAL.

Malformed inputs never raise uncaught exceptions; they return structured INVALID[...] verdicts.
"""
from __future__ import annotations

from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

REQUIRED_ERRATUM60_ROLES = (
    "sm_light_spectrum",
    "four_graviton_boxes",
    "graviton_photon_boxes",
    "graviton_fermion_boxes",
    "common_certificate",
    "l1d_matching_enclosure",
    "sm_positive_control",
)

# Exact M1 canonical per-species coefficients in particle-mass units (M = m)
CANONICAL_M_EQ_M = {
    "dirac_spinor": {"g2": Q(11, 45), "f2": Q(-1, 15), "beta": Q(-1, 360)},
    "complex_scalar": {"g2": Q(2, 45), "f2": Q(1, 30), "beta": Q(1, 720)},
    "w_boson": {"g2": Q(14, 5), "f2": Q(1, 10), "beta": Q(1, 240)},
}

# Exact rational upper bound on sqrt(2 / pi) = 0.79788456080286535587989...
SQRT_2_OVER_PI_UB = Q(7978845608028654, 10**16)


def _parse_q(val, field: str) -> Q:
    if type(val) not in (str, int):
        raise ValueError(f"{field} must be exact rational str or int, got {type(val).__name__}")
    return Q(val)


def _is_hex(s, min_len: int, max_len: int) -> bool:
    return (
        isinstance(s, str)
        and min_len <= len(s) <= max_len
        and all(c in "0123456789abcdef" for c in s)
    )


def _is_nondegenerate_sha256(s) -> bool:
    """Valid 64 lowercase hex digest rejecting all-zero and constant/trivial placeholders."""
    return _is_hex(s, 64, 64) and len(set(s)) >= 4


def _is_nondegenerate_commit(s) -> bool:
    """Valid 7-40 lowercase hex commit hash rejecting all-zero / constant placeholders like '0000000'."""
    return _is_hex(s, 7, 40) and len(set(s)) >= 4


def _verdict(status: str, code: str, reason: str, details: dict | None = None) -> dict:
    out = {"status": status, "code": code, "reason": reason}
    if details is not None:
        out["details"] = details
    return out


def _sqrt_q_ub(x: Q) -> Q:
    """Exact rational upper bound >= sqrt(x) for any x >= 0 (guaranteed ret^2 >= x, >=32 bits)."""
    if x < 0:
        raise ValueError("sqrt of negative rational")
    if x == 0:
        return Q(0)
    p, q = x.numerator, x.denominator
    shift = max(0, (64 + q.bit_length() - p.bit_length()) // 2 + 1)
    scaled_num = p << (2 * shift)
    n = (scaled_num + q - 1) // q  # ceiling(x * 4^shift)
    r = math.isqrt(n)
    if r * r < n:
        r += 1
    out = Q(r, 1 << shift)
    assert out * out >= x
    return out


def _phi_coeffs_exact(c1: Q) -> list[Q]:
    """Exact rational coefficients [a_1, ..., a_6] of phi(p; c1)."""
    q1 = c1
    q2 = (Q(2100) - Q(51) * c1) / Q(8)
    q3 = Q(63) * (c1 - Q(60)) / Q(8)
    c_1m = [Q(1), Q(-3), Q(3), Q(-1)]
    c_q = [Q(0), q1, q2, q3]
    out = [Q(0)] * 7
    for i, a in enumerate(c_1m):
        for j, b in enumerate(c_q):
            out[i + j] += a * b
    return out[1:]


def _delta_max_exact(c1: Q, eps: Q) -> Q:
    """Exact rational uniform upper bound sum_{n=1}^6 |a_n|/(n+1) eps^(n+1) >= |Delta_C(b, eps; c1)|."""
    a_list = _phi_coeffs_exact(c1)
    tot = Q(0)
    ep = eps
    for n, an in enumerate(a_list, start=1):
        ep *= eps  # eps^(n+1)
        tot += abs(an) * ep / Q(n + 1)
    return tot


def _hankel_env_params_exact(c1: Q) -> tuple[Q, Q, Q, list[Q]]:
    q1 = c1
    q2 = (Q(2100) - Q(51) * c1) / Q(8)
    q3 = Q(63) * (c1 - Q(60)) / Q(8)
    d0 = q1 + q2 + q3
    d1 = q1 + Q(2) * q2 + Q(3) * q3
    d2 = q2 + Q(3) * q3
    d3 = q3
    A3 = Q(75, 8) * (c1 - Q(28))
    A5 = Q(19845) - Q(1575, 4) * c1
    A7 = Q(14175, 8) * c1 - Q(212625, 2)
    return A3, A5, A7, [abs(d0), abs(d1), abs(d2), abs(d3)]


def _c0_segment_lb_exact(u_lo: Q, u_hi: Q, A3: Q, A5: Q, A7: Q, ad: list[Q]) -> Q:
    """Exact rational lower bound on C_0(1/u; c1) valid for ALL u in [u_lo, u_hi] (A3>0, A5>0, A7<0)."""
    su = _sqrt_q_ub(u_hi)
    u2_lo = u_lo * u_lo
    u3_lo = u2_lo * u_lo
    u5_lo = u3_lo * u2_lo
    u2_hi = u_hi * u_hi
    u4_hi = u2_hi * u2_hi
    u5_hi = u4_hi * u_hi
    u6_hi = u4_hi * u2_hi
    u7_hi = u6_hi * u_hi
    end_ub = SQRT_2_OVER_PI_UB * su * (
        Q(6) * ad[0] * u4_hi
        + Q(24) * ad[1] * u5_hi
        + Q(120) * ad[2] * u6_hi
        + Q(720) * ad[3] * u7_hi
    )
    return A3 * u3_lo + A5 * u5_lo + A7 * u7_hi - end_ub


def _verify_global_c0_on_10_to_inf_exact(c1: Q) -> bool:
    """Exact rational continuum proof that b^3 C_0(b; c1) > 0 for ALL b in [10, inf)."""
    A3, A5, A7, ad = _hankel_env_params_exact(c1)
    if not (A3 > 0 and A5 > 0 and A7 < 0):
        return False
    n_u = 200
    for k in range(n_u):
        u_lo = Q(k, 10 * n_u)
        u_hi = Q(k + 1, 10 * n_u)
        su = _sqrt_q_ub(u_hi)
        u2_hi = u_hi * u_hi
        u3_hi = u2_hi * u_hi
        u4_hi = u2_hi * u2_hi
        end_b3_ub = SQRT_2_OVER_PI_UB * su * (
            Q(6) * ad[0] * u_hi
            + Q(24) * ad[1] * u2_hi
            + Q(120) * ad[2] * u3_hi
            + Q(720) * ad[3] * u4_hi
        )
        f_lb = A3 + A5 * (u_lo * u_lo) + A7 * u4_hi - end_b3_ub
        if f_lb <= 0:
            return False
    return True


def _certify_c0_on_0_to_10_exact(c1: Q) -> tuple[bool, Q, Q]:
    """Pure exact-rational certification of C_0(b; c1) on ALL of [0, 10].

    Uses exact alternating Bessel series J_0(bp) = sum_{k=0}^K (-1)^k (bp/2)^(2k)/(k!)^2
    (K = 20) with exact alternating remainder + exact rational Lipschitz L_true = int_0^1 p|phi(p)| dp
    over N = 80 subintervals. Returns (all_positive, min_lb_on_0_10, C0_at_10_ub).
    """
    a_list = _phi_coeffs_exact(c1)
    q1 = c1
    q2 = (Q(2100) - Q(51) * c1) / Q(8)
    q3 = Q(63) * (c1 - Q(60)) / Q(8)
    if not (q1 > 0 and q1 + q2 + q3 < 0):
        return False, Q(0), Q(0)
    # Bisect the unique root of q(p) = q1 + q2*p + q3*p^2 in (0, 1)
    lo, hi = Q(0), Q(1)
    for _ in range(16):
        mid = (lo + hi) / Q(2)
        if q1 + q2 * mid + q3 * mid * mid > 0:
            lo = mid
        else:
            hi = mid

    def _int_pm_phi(m: int, a: Q, b: Q) -> Q:
        return sum(a_list[n - 1] * (b ** (n + m + 1) - a ** (n + m + 1)) / Q(n + m + 1) for n in range(1, 7))

    q_mid_ub = max(q1 + q2 * lo + q3 * lo * lo, -(q1 + q2 * hi + q3 * hi * hi))
    abs_phi_ub = _int_pm_phi(0, Q(0), lo) - _int_pm_phi(0, hi, Q(1)) + q_mid_ub * (hi - lo)
    l_true_ub = _int_pm_phi(1, Q(0), lo) - _int_pm_phi(1, hi, Q(1)) + q_mid_ub * (hi - lo)

    k_max = 20
    mu = [sum(a_list[n - 1] / Q(n + 2 * k + 1) for n in range(1, 7)) for k in range(k_max + 1)]

    def _c0_bounds(b_q: Q) -> tuple[Q, Q]:
        b2 = (b_q * b_q) / Q(4)
        term = Q(1)
        acc = Q(0)
        for k in range(k_max + 1):
            acc += term * mu[k]
            if k < k_max:
                term = -term * b2 / Q((k + 1) * (k + 1))
        rem = abs_phi_ub * abs(term) * b2 / Q((k_max + 1) * (k_max + 1))
        return acc - rem, acc + rem

    n_grid = 80
    h = Q(10, n_grid)
    min_lb = None
    for k in range(n_grid):
        bm = Q(2 * k + 1, 2) * h
        lb, _ = _c0_bounds(bm)
        seg_lb = lb - l_true_ub * (h / Q(2))
        if min_lb is None or seg_lb < min_lb:
            min_lb = seg_lb
    _, c0_10_ub = _c0_bounds(Q(10))
    return (min_lb is not None and min_lb > 0), (min_lb if min_lb is not None else Q(0)), c0_10_ub


def _verify_continuum_positivity_on_10_to_bmax_exact(c1: Q, eps: Q, b_max: Q) -> bool:
    """Exact rational continuum verifier proving C_eps(b; c1) > 0 for ALL b in [10, b_max].

    Uses DLMF 10.9.10 Hankel envelope + exact uniform Delta_max(eps; c1) over an adaptive
    monotone interval cover of u = 1/b in [1/b_max, 1/10]. Never trusts asymptotic b_crit!
    """
    A3, A5, A7, ad = _hankel_env_params_exact(c1)
    if not (A3 > 0 and A5 > 0 and A7 < 0):
        return False
    if b_max <= Q(10):
        return True
    dmax = _delta_max_exact(c1, eps)
    u_start = Q(1) / b_max
    u_end = Q(1, 10)
    # Fast fail at the outer boundary b = b_max (exact point bound u_lo = u_hi = u_start)
    if _c0_segment_lb_exact(u_start, u_start, A3, A5, A7, ad) <= dmax:
        return False

    # Build compact dyadic seed grid in [u_start, u_end] (5-bit numerators, pure power-of-2 denominators -> zero Fraction blowup!)
    exp_lo = u_start.numerator.bit_length() - u_start.denominator.bit_length() - 1
    exp_hi = -3  # 2^-3 = 0.125 > 1/10
    seed_pts = [u_start]
    for e in range(exp_lo, exp_hi + 1):
        # 16 ticks per octave: (16 + j) * 2^(e - 4) for j = 0..15 (ratio <= 17/16 = 1.0625)
        shift_den = 4 - e
        for j in range(16):
            pt = Q(16 + j, 1 << shift_den) if shift_den >= 0 else Q((16 + j) << (-shift_den), 1)
            if u_start < pt < u_end:
                seed_pts.append(pt)
    seed_pts.append(u_end)
    stack = [(seed_pts[i], seed_pts[i + 1]) for i in range(len(seed_pts) - 1)]
    segs = 0
    while stack:
        u_lo, u_hi = stack.pop()
        if _c0_segment_lb_exact(u_lo, u_hi, A3, A5, A7, ad) > dmax:
            segs += 1
            if segs > 6000:
                return False
        else:
            if (u_hi - u_lo) * Q(10**7) <= u_lo:
                return False
            u_mid = (u_lo + u_hi) / Q(2)
            stack.append((u_mid, u_hi))
            stack.append((u_lo, u_mid))
    return True


def _verify_artifact_file(
    artifact_path,
    sha256_hex,
    allowed_roots: tuple[Path, ...],
) -> tuple[Path | None, str | None]:
    """Verify non-degenerate SHA-256, safe relative path, on-disk existence, and exact digest match."""
    if not isinstance(artifact_path, str) or not artifact_path.strip():
        return None, "missing_artifact_path"
    if not _is_nondegenerate_sha256(sha256_hex):
        return None, "degenerate_or_invalid_sha256"
    rel = Path(artifact_path)
    if rel.is_absolute() or ".." in rel.parts:
        return None, "unsafe_artifact_path"
    for root in allowed_roots:
        root_res = root.resolve()
        cand = (root_res / rel).resolve()
        if not cand.is_relative_to(root_res):
            continue
        if cand.is_file():
            actual = hashlib.sha256(cand.read_bytes()).hexdigest()
            if actual == sha256_hex:
                return cand, None
            return None, "sha256_disk_mismatch"
    return None, "file_not_found"


PINNED_AUDITED_M3_RESULTS_SHA256 = "36ddc52bbd9ecd060192eb0191112128fedbf28de1bfaf4088c59a9c9a8f420b"


def _default_trusted_enclosure_digests() -> frozenset[str]:
    """Verifier-owned trusted M3 enclosure SHA-256 allowlist pinned to audited constant (never computed from live disk bytes)."""
    return frozenset({PINNED_AUDITED_M3_RESULTS_SHA256})


def _check_enclosure_artifact_0_to_10_and_pair(
    artifact_file: Path,
    artifact_sha256: str,
    c1: Q,
    eps: Q,
    b_check: Q,
    trusted_digests: frozenset[str],
) -> tuple[bool, str, str]:
    """Verify trusted enclosure provenance, full M3 schema, live exact [0, 10] replay, and crossing bracket.

    Returns (ok, error_code, message). Never trusts caller-written JSON numbers without independent replay!
    """
    if artifact_sha256 not in trusted_digests:
        return False, "UNTRUSTED-ENCLOSURE-ARTIFACT", "enclosure artifact digest is not in verifier-owned trusted allowlist"

    try:
        data = json.loads(
            artifact_file.read_text(encoding="utf-8"),
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"nonfinite JSON constant {c}")),
        )
    except Exception as exc:
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", f"artifact is not strict RFC-8259 JSON: {exc}"

    if not isinstance(data, dict) or data.get("schema") != "wave25-a4b-m3/v1":
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", "artifact schema must be 'wave25-a4b-m3/v1'"
    cp = data.get("continuum_positivity_enclosures")
    if not isinstance(cp, dict):
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", "artifact missing continuum_positivity_enclosures"
    if not isinstance(cp.get("dlmf_10_9_10_hankel_identity_checks"), list) or len(cp["dlmf_10_9_10_hankel_identity_checks"]) < 4:
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", "artifact missing DLMF 10.9.10 Hankel identity checks"
    per_c1 = cp.get("per_c1_global_C0_status")
    if not isinstance(per_c1, dict):
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", "artifact missing per_c1_global_C0_status"

    # Match c1 rationally (handles '281/10' vs '28.1' etc.)
    c1_entry = None
    for k, v in per_c1.items():
        if Q(k) == c1:
            c1_entry = v
            break
    if not isinstance(c1_entry, dict) or c1_entry.get("global_C0_nonnegative_certified") is not True:
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", f"artifact does not certify global C_0 >= 0 for c1={c1}"

    # Independently replay [0, 10] in exact rational arithmetic (closes #881 self-hashed stub bypass!)
    ok_0_10, replayed_min_lb, replayed_c0_10_ub = _certify_c0_on_0_to_10_exact(c1)
    dmax = _delta_max_exact(c1, eps)
    if not ok_0_10 or replayed_min_lb <= dmax:
        return False, "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE", f"live exact [0,10] replay failed: min_lb={replayed_min_lb} <= Delta_max={dmax}"

    min_0_10_lb = Q(str(c1_entry["min_C0_on_0_10_lower"]))
    if not (Q(0) < min_0_10_lb <= replayed_c0_10_ub):
        return False, "UNVERIFIED-ENCLOSURE-ARTIFACT", (
            f"claimed [0,10] lower bound {float(min_0_10_lb):.6g} contradicts live exact C_0(10) <= {float(replayed_c0_10_ub):.6g}"
        )
    if min_0_10_lb <= dmax:
        return False, "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE", f"artifact [0,10] lower bound {min_0_10_lb} <= Delta_max {dmax}"

    # If the artifact contains an explicit crossing bracket for this exact (c1, eps), enforce b_check <= b_pos < b*_lo
    for row in cp.get("per_pair", ()):
        if Q(row["c1"]) != c1:
            continue
        eps_lbl = row.get("eps_label", "")
        row_eps = None
        if "/" in eps_lbl or eps_lbl.isdigit():
            try:
                row_eps = Q(eps_lbl)
            except Exception:
                row_eps = None
        if row_eps is not None and row_eps == eps:
            b_pos_u = row.get("b_pos_certified_upper")
            b_star_lo = row.get("b_star_lower")
            if b_pos_u is None or b_star_lo is None:
                return False, "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE", "artifact marks (c1, eps) uncertified"
            if b_check > Q(str(b_pos_u)) or b_check >= Q(str(b_star_lo)):
                return False, "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE", (
                    f"b={float(b_check):.6g} exceeds certified artifact enclosure "
                    f"b_pos={b_pos_u} (crossing lower bound b*_lo={b_star_lo})"
                )
    return True, "OK", "ok"


def classify_sm_submission(
    record,
    *,
    artifact_root: Path | None = None,
    trusted_enclosure_sha256: frozenset[str] | set[str] | None = None,
) -> dict:
    """Fail-closed classifier for a Wave 25 Lane A SM matching/dispersive submission."""
    allowed_roots = (artifact_root,) if artifact_root is not None else (HERE, REPO_ROOT, SCRATCH_ROOT)
    trusted_digests = (
        frozenset(trusted_enclosure_sha256)
        if trusted_enclosure_sha256 is not None
        else _default_trusted_enclosure_digests()
    )
    try:
        if not isinstance(record, dict):
            return _verdict("INVALID", "MALFORMED-RECORD", "submission must be a JSON object")

        # Guard 1: threshold_unit (M_eq_m vs M_eq_2m) & exact coefficient unit alignment
        unit = record.get("threshold_unit")
        if unit not in ("M_eq_m", "M_eq_2m"):
            return _verdict("INVALID", "BAD-UNIT", f"threshold_unit must be 'M_eq_m' or 'M_eq_2m', got {unit!r}")
        eh_scale = Q(1) if unit == "M_eq_m" else Q(16)
        dh_scale = Q(1) if unit == "M_eq_m" else Q(4)

        # Guard 2: Planck mass & graviton-pole convention (reduced M_P vs non-reduced M_Pl)
        p_conv = record.get("planck_convention")
        if p_conv not in ("reduced_MP", "nonreduced_MPl"):
            return _verdict(
                "REJECT",
                "PLANCK-NORM",
                f"planck_convention must be 'reduced_MP' or 'nonreduced_MPl', got {p_conv!r}",
            )
        pole_coeff = _parse_q(record.get("graviton_pole_coeff"), "graviton_pole_coeff")
        if p_conv == "reduced_MP":
            if pole_coeff != Q(1):
                return _verdict(
                    "REJECT",
                    "PLANCK-NORM",
                    f"reduced_MP requires graviton_pole_coeff == 1 (1/M_P^2), got {pole_coeff}",
                )
        else:
            if pole_coeff != Q(8):
                return _verdict(
                    "REJECT",
                    "PLANCK-NORM",
                    f"nonreduced_MPl requires graviton_pole_coeff == 8 (8*pi/M_Pl^2 = 1/M_P^2), got {pole_coeff}",
                )
            if record.get("planck_conversion_8pi_applied") is not True:
                return _verdict(
                    "REJECT",
                    "PLANCK-NORM",
                    "nonreduced_MPl submission must declare planck_conversion_8pi_applied=true (M_Pl^2 = 8*pi*M_P^2)",
                )

        # Guard 3: Sign convention (lorentzian_standard vs bds08_opposite) & beta factor-2 baseline guard
        sign_conv = record.get("dh_sign_convention")
        if sign_conv not in ("lorentzian_standard", "bds08_opposite"):
            return _verdict(
                "INVALID",
                "BAD-SIGN-CONVENTION",
                f"dh_sign_convention must be 'lorentzian_standard' or 'bds08_opposite', got {sign_conv!r}",
            )
        dh_sign = Q(1) if sign_conv == "lorentzian_standard" else Q(-1)
        beta_role = record.get("beta_role", "primary_baseline")
        if beta_role not in ("primary_baseline", "hmrv_printed_sensitivity_row"):
            return _verdict("INVALID", "BAD-BETA-ROLE", f"unknown beta_role {beta_role!r}")

        # Guard 4: Species table verification (fermions + mandatory W+- EH and DH)
        species = record.get("species")
        if not isinstance(species, dict):
            return _verdict("INVALID", "MISSING-SPECIES", "species must be a mapping")
        if "dirac_spinor" not in species:
            return _verdict("HOLD", "MISSING-FERMION-SECTOR", "dirac_spinor entry absent")

        for sp_name in ("dirac_spinor", "complex_scalar", "w_boson"):
            if sp_name not in species:
                continue
            entry = species[sp_name]
            if not isinstance(entry, dict):
                return _verdict("INVALID", "MALFORMED-SPECIES", f"species.{sp_name} must be a dict")
            canon = CANONICAL_M_EQ_M[sp_name]
            if "g2" not in entry or "f2" not in entry:
                return _verdict("HOLD", "INCOMPLETE-EH", f"species.{sp_name} missing g2 or f2")
            g2_v = _parse_q(entry["g2"], f"{sp_name}.g2")
            f2_v = _parse_q(entry["f2"], f"{sp_name}.f2")
            if g2_v != canon["g2"] * eh_scale or f2_v != canon["f2"] * eh_scale:
                return _verdict(
                    "REJECT",
                    "UNIT-CLASH",
                    f"{sp_name} EH (g2={g2_v}, f2={f2_v}) clashes with {unit} expected "
                    f"({canon['g2'] * eh_scale}, {canon['f2'] * eh_scale})",
                )
            if entry.get("beta") is None:
                if sp_name == "w_boson":
                    return _verdict("HOLD", "MISSING-W-SECTOR", "w_boson DH beta (C*FF) is absent/OPEN")
                return _verdict("HOLD", "MISSING-BETA", f"species.{sp_name} missing DH beta")
            beta_v = _parse_q(entry["beta"], f"{sp_name}.beta")
            expected_beta = canon["beta"] * dh_scale * dh_sign
            if beta_v == expected_beta / Q(2):
                if beta_role == "primary_baseline":
                    return _verdict(
                        "REJECT",
                        "BETA-FACTOR2",
                        f"{sp_name} beta={beta_v} is HMRV's 1/2-size value; true {unit} baseline is {expected_beta}",
                    )
            elif beta_v != expected_beta:
                return _verdict(
                    "REJECT",
                    "BETA-MISMATCH",
                    f"{sp_name} beta={beta_v} disagrees with canonical {unit} value {expected_beta}",
                )

        if "w_boson" not in species:
            return _verdict("HOLD", "MISSING-W-SECTOR", "W+- boson sector absent from SM light spectrum")

        # Guard 5: Finite-m_IR continuum positivity enclosure & quantitative tail budget
        mir = record.get("m_ir_control")
        if not isinstance(mir, dict):
            return _verdict("HOLD", "MIR-BCRIT-UNDISCLOSED", "m_ir_control block missing")
        eps = _parse_q(mir.get("m_IR_over_M"), "m_IR_over_M")
        c1 = _parse_q(mir.get("c1"), "c1")
        if eps <= 0 or c1 <= Q(28):
            return _verdict("INVALID", "BAD-MIR-PARAMS", "require m_IR_over_M > 0 and c1 > 28")

        b_crit_diag = ((75.0 * float(c1 - 28)) / (4.0 * float(c1))) ** (1.0 / 3.0) * (float(eps) ** (-2.0 / 3.0))
        if mir.get("all_b_unconditional_positivity_claimed") is True:
            return _verdict(
                "REJECT",
                "MIR-UNCONDITIONAL-CLAIM",
                f"finite m_IR/M={eps} cannot claim unconditional all-b positivity; sign flips near b_crit~{b_crit_diag:.3e}",
            )

        # Reject bare Boolean tail-budget flags without a structured quantitative object
        tail_obj = mir.get("eikonal_tail_budget")
        if mir.get("eikonal_tail_budget_disclosed") is True and not isinstance(tail_obj, dict):
            return _verdict(
                "REJECT",
                "NONQUANTITATIVE-TAIL-BUDGET",
                "bare Boolean eikonal_tail_budget_disclosed=true is rejected; require quantitative artifact-backed eikonal_tail_budget",
            )

        # Require certified global C_0(b) >= 0 on [10, inf) before admitting any finite-m_IR cutoff or tail budget
        if not _verify_global_c0_on_10_to_inf_exact(c1):
            return _verdict(
                "REJECT",
                "C0-NOT-GLOBALLY-POSITIVE",
                f"c1={c1} fails exact continuum global C_0(b)>=0 envelope on [10, inf) (e.g. c1=28.0033 < c1*)",
            )

        b_max = mir.get("b_max")
        b_max_q = None
        if b_max is not None:
            b_max_q = _parse_q(b_max, "b_max")
            if b_max_q <= 0:
                return _verdict("INVALID", "BAD-BMAX", "b_max must be positive")

        if tail_obj is not None:
            if not isinstance(tail_obj, dict):
                return _verdict("INVALID", "BAD-TAIL-BUDGET", "eikonal_tail_budget must be a JSON object")
            amp_bound = _parse_q(tail_obj.get("max_negativity_amplitude_bound"), "max_negativity_amplitude_bound")
            rhs_margin = _parse_q(tail_obj.get("dispersive_rhs_margin"), "dispersive_rhs_margin")
            b_tail_start = _parse_q(tail_obj.get("b_tail_start"), "b_tail_start")
            if amp_bound <= 0 or rhs_margin <= 0 or b_tail_start <= 0:
                return _verdict("INVALID", "BAD-TAIL-BUDGET", "tail budget bounds and b_tail_start must be positive")
            if b_max_q is not None and b_tail_start > b_max_q:
                return _verdict("INVALID", "BAD-TAIL-BUDGET", "b_tail_start cannot exceed b_max")
            dmax_exact = _delta_max_exact(c1, eps)
            if amp_bound < dmax_exact:
                return _verdict(
                    "REJECT",
                    "INVALID-TAIL-BUDGET",
                    f"max_negativity_amplitude_bound={float(amp_bound):.3e} < exact Delta_max={float(dmax_exact):.3e}",
                )
            if rhs_margin <= amp_bound:
                return _verdict(
                    "REJECT",
                    "INVALID-TAIL-BUDGET",
                    f"dispersive_rhs_margin={float(rhs_margin):.3e} does not strictly exceed negativity budget {float(amp_bound):.3e}",
                )
            art_file, art_err = _verify_artifact_file(
                tail_obj.get("artifact_path"), tail_obj.get("artifact_sha256"), allowed_roots
            )
            if art_file is None:
                return _verdict("REJECT", "UNVERIFIED-ENCLOSURE-ARTIFACT", f"tail budget artifact invalid: {art_err}")
            if not _verify_continuum_positivity_on_10_to_bmax_exact(c1, eps, b_tail_start):
                return _verdict(
                    "REJECT",
                    "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE",
                    f"b_tail_start={float(b_tail_start):.6g} exceeds exact continuum positive enclosure on [10, b_tail_start]",
                )
            ok_art, code_art, msg_art = _check_enclosure_artifact_0_to_10_and_pair(
                art_file, tail_obj["artifact_sha256"], c1, eps, b_tail_start, trusted_digests
            )
            if not ok_art:
                return _verdict("REJECT", code_art, msg_art)
            admission_mode = "quantitative_tail_budget"
        elif b_max_q is not None:
            # Strict cutoff-only mode: NEVER use asymptotic b_crit_diag to grant PASS!
            if not _verify_continuum_positivity_on_10_to_bmax_exact(c1, eps, b_max_q):
                return _verdict(
                    "REJECT",
                    "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE",
                    f"b_max={float(b_max_q):.6g} fails exact continuum positivity enclosure (asymptotic b_crit~{b_crit_diag:.6g} is not sufficient)",
                )
            enc = mir.get("positivity_enclosure")
            if not isinstance(enc, dict):
                return _verdict(
                    "HOLD",
                    "UNCERTIFIED-CUTOFF",
                    "cutoff-only submission requires an artifact-backed positivity_enclosure block certifying [0, 10] and crossing bracket",
                )
            art_file, art_err = _verify_artifact_file(
                enc.get("artifact_path"), enc.get("artifact_sha256"), allowed_roots
            )
            if art_file is None:
                return _verdict("REJECT", "UNVERIFIED-ENCLOSURE-ARTIFACT", f"positivity enclosure artifact invalid: {art_err}")
            ok_art, code_art, msg_art = _check_enclosure_artifact_0_to_10_and_pair(
                art_file, enc["artifact_sha256"], c1, eps, b_max_q, trusted_digests
            )
            if not ok_art:
                return _verdict("REJECT", code_art, msg_art)
            admission_mode = "verified_continuum_enclosure"
        else:
            return _verdict(
                "HOLD",
                "MIR-BCRIT-UNDISCLOSED",
                "must declare either cutoff b_max with positivity_enclosure or quantitative artifact-backed eikonal_tail_budget",
            )

        # Check closed interval ordering if optional SM box is provided
        if "sm_box_g2_M2_MP2" in record:
            box = record["sm_box_g2_M2_MP2"]
            if not isinstance(box, list) or len(box) != 2:
                return _verdict("INVALID", "MALFORMED-BOX", "sm_box_g2_M2_MP2 must be [lo, hi]")
            lo, hi = _parse_q(box[0], "box[0]"), _parse_q(box[1], "box[1]")
            if lo > hi:
                return _verdict("INVALID", "REVERSED-INTERVAL", f"reversed interval [{lo}, {hi}]")

        tag = "PASS-SENSITIVITY" if beta_role == "hmrv_printed_sensitivity_row" else "PASS-SM-CONTRACT"
        return _verdict(
            "PASS",
            tag,
            f"all cross-channel guards satisfied ({unit}, {p_conv}, {sign_conv}, {admission_mode})",
            {
                "admission_mode": admission_mode,
                "b_crit_asymptotic_diagnostic_only": round(b_crit_diag, 6) if b_crit_diag < 1e12 else f"{b_crit_diag:.6e}",
            },
        )
    except Exception as exc:
        return _verdict("INVALID", "EXCEPTION-CAUGHT", f"{type(exc).__name__}: {exc}")


_COMMON_EXACT_PASSING_VERDICTS = frozenset({
    "CERTIFIED",
    "CERTIFIED-PASS",
    "VERIFIED_PASS",
    "PASS",
    "APPROVED",
})

ALLOWED_PASSING_VERDICTS_BY_ROLE: dict[str, frozenset[str]] = {
    "sm_light_spectrum": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"A4B-CERTIFIED-SM-MATCHING"}),
    "hgamma_dispersive_boxes": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"RTAIL-ALLSPIN-CERTIFIED", "RTAIL_UNCONDITIONAL_CERTIFIED"}),
    "graviton_photon_boxes": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"PASS-SM-CONTRACT"}),
    "graviton_fermion_boxes": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"A3F_CERTIFIED_DISPERSIVE"}),
    "finite_transfer_matching_enclosure": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"A4B-CERTIFIED-SM-MATCHING", "L1D-CERTIFIED-T6-SLICE"}),
    "common_cross_channel_certificate": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"PASS-SM-CONTRACT"}),
    "nonlinear_dd_crossing_check": _COMMON_EXACT_PASSING_VERDICTS | frozenset({"A2C-CERTIFIED-CONTINUUM"}),
}


def _validate_role_approval_payload(raw_bytes: bytes, expected_role: str) -> tuple[bool, str]:
    """Validate that a role artifact is strict RFC-8259 JSON explicitly bound to expected_role with an exact passing verdict."""
    try:
        obj = json.loads(
            raw_bytes.decode("utf-8"),
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"nonfinite JSON constant {c}")),
        )
    except Exception:
        return False, "payload_not_strict_json"
    if not isinstance(obj, dict):
        return False, "payload_not_json_object"
    if obj.get("erratum60_role") != expected_role:
        return False, "payload_role_mismatch"
    if obj.get("approval_status") != "APPROVED":
        return False, "payload_not_approved"
    verdict_s = obj.get("verdict")
    if not isinstance(verdict_s, str):
        return False, "payload_missing_verdict"
    allowed = ALLOWED_PASSING_VERDICTS_BY_ROLE.get(expected_role, _COMMON_EXACT_PASSING_VERDICTS)
    if verdict_s not in allowed:
        return False, "payload_verdict_not_exact_passing"
    return True, "ok"


def _verify_git_committed_blob(repo_root: Path, commit: str, rel_path: str, expected_sha256: str) -> tuple[bool, bytes | None, str]:
    """Resolve commit via git cat-file and verify exact committed blob SHA-256."""
    cp_type = subprocess.run(
        ["git", "-C", str(repo_root), "cat-file", "-t", commit],
        capture_output=True,
        text=True,
    )
    if cp_type.returncode != 0 or cp_type.stdout.strip() != "commit":
        return False, None, "unresolved_git_commit"
    cp_blob = subprocess.run(
        ["git", "-C", str(repo_root), "cat-file", "-p", f"{commit}:{rel_path}"],
        capture_output=True,
    )
    if cp_blob.returncode != 0:
        return False, None, "path_not_in_commit_tree"
    blob_bytes = cp_blob.stdout
    if hashlib.sha256(blob_bytes).hexdigest() != expected_sha256:
        return False, None, "git_blob_sha256_mismatch"
    return True, blob_bytes, "ok"


def evaluate_erratum60_registry(
    registry: dict,
    *,
    artifact_root: Path | None = None,
    verify_files: bool = True,
    verify_git_commits: bool = True,
) -> dict:
    """Evaluate the 7-slot Erratum-60 Link 1 global approval registry (strictly fail-closed).

    Requires every role to supply:
      - status == "APPROVED"
      - valid 64-hex non-degenerate sha256 (rejects all-zero and trivial placeholder digests)
      - pairwise-distinct sha256 across all 7 roles (no shared digest across distinct roles)
      - role-specific, pairwise-distinct safe relative artifact_path
      - valid 7-40 hex non-degenerate commit hash (rejects '0000000' etc.)
      - real git commit resolution + exact committed blob SHA-256 match (when verify_git_commits=True, default)
      - on-disk file existence + exact SHA-256 match (when verify_files=True, default)
      - strict RFC-8259 JSON payload explicitly binding erratum60_role, approval_status='APPROVED', and passing verdict.
    """
    if not isinstance(registry, dict):
        return {
            "link1_global_verdict": "LINK1-CONDITIONAL",
            "approved_count": 0,
            "required_count": len(REQUIRED_ERRATUM60_ROLES),
            "approved_roles": [],
            "missing_or_unapproved_roles": list(REQUIRED_ERRATUM60_ROLES),
            "role_audit": {r: "registry_not_mapping" for r in REQUIRED_ERRATUM60_ROLES},
        }

    git_root = artifact_root if artifact_root is not None else REPO_ROOT
    allowed_roots = (artifact_root,) if artifact_root is not None else (REPO_ROOT, HERE, SCRATCH_ROOT)

    # First pass: collect digests and paths across roles to detect duplicates
    sha_counts: dict[str, int] = {}
    path_counts: dict[str, int] = {}
    for role in REQUIRED_ERRATUM60_ROLES:
        item = registry.get(role)
        if isinstance(item, dict):
            s = item.get("sha256")
            if isinstance(s, str):
                sha_counts[s] = sha_counts.get(s, 0) + 1
            p = item.get("artifact_path")
            if isinstance(p, str) and p.strip():
                path_counts[p] = path_counts.get(p, 0) + 1

    approved = []
    missing = []
    role_audit = {}
    for role in REQUIRED_ERRATUM60_ROLES:
        item = registry.get(role)
        if not isinstance(item, dict):
            missing.append(role)
            role_audit[role] = "missing_entry"
            continue
        if item.get("status") != "APPROVED":
            missing.append(role)
            role_audit[role] = f"status_{item.get('status')!r}"
            continue
        sha = item.get("sha256")
        if not _is_nondegenerate_sha256(sha):
            missing.append(role)
            role_audit[role] = "degenerate_or_invalid_sha256"
            continue
        if sha_counts.get(sha, 0) > 1:
            missing.append(role)
            role_audit[role] = "duplicate_sha256_across_roles"
            continue
        art_path = item.get("artifact_path")
        if not isinstance(art_path, str) or not art_path.strip():
            missing.append(role)
            role_audit[role] = "missing_artifact_path"
            continue
        if path_counts.get(art_path, 0) > 1:
            missing.append(role)
            role_audit[role] = "duplicate_artifact_path_across_roles"
            continue
        commit = item.get("commit")
        if not _is_nondegenerate_commit(commit):
            missing.append(role)
            role_audit[role] = "degenerate_or_invalid_commit"
            continue

        verified_bytes = None
        if verify_files:
            resolved, err = _verify_artifact_file(art_path, sha, allowed_roots)
            if resolved is None:
                missing.append(role)
                role_audit[role] = err or "artifact_verification_failed"
                continue
            verified_bytes = resolved.read_bytes()

        if verify_git_commits:
            ok_git, blob_bytes, git_err = _verify_git_committed_blob(git_root, commit, art_path, sha)
            if not ok_git:
                missing.append(role)
                role_audit[role] = git_err
                continue
            verified_bytes = blob_bytes

        if verified_bytes is not None:
            ok_pay, pay_err = _validate_role_approval_payload(verified_bytes, role)
            if not ok_pay:
                missing.append(role)
                role_audit[role] = pay_err
                continue

        approved.append(role)
        role_audit[role] = "APPROVED_VERIFIED"

    verdict_str = "LINK1-PASS" if not missing else "LINK1-CONDITIONAL"
    return {
        "link1_global_verdict": verdict_str,
        "approved_count": len(approved),
        "required_count": len(REQUIRED_ERRATUM60_ROLES),
        "approved_roles": approved,
        "missing_or_unapproved_roles": missing,
        "role_audit": role_audit,
    }


def verify_upstream_provenance(gate: dict) -> dict:
    """Read-only SHA-256 verification of all 8 pinned upstream Link 1 artifacts."""
    strict_keys = {"swift_quasar_sm_spectrum", "track24m_c5_v22", "track24m_link1_contract"}
    checked = {}
    for key, spec in gate["upstream_provenance"].items():
        path = SCRATCH_ROOT / spec["mirror_rel"]
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        matched = actual == spec["sha256"]
        if key in strict_keys:
            assert matched, f"Strict upstream SHA mismatch for {key}: {actual} != {spec['sha256']}"
        checked[key] = {
            "pinned_sha256": spec["sha256"],
            "observed_sha256": actual,
            "matches_frozen_pin": matched,
            "status": "MATCH_FROZEN_PIN" if matched else "LIVE_PEER_UPDATED_POST_FREEZE",
        }
    return checked


def run_m4() -> dict:
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    upstream = verify_upstream_provenance(gate)

    m3_path = RESULTS_DIR / "m3_results.json"
    m3_sha = hashlib.sha256(m3_path.read_bytes()).hexdigest()
    m3_enc_ref = {"artifact_path": "results/m3_results.json", "artifact_sha256": m3_sha}

    # Canonical valid M=m_e baseline submission using certified globally-positive rung c1=28.01 (2801/100)
    valid_m_eq_m = {
        "threshold_unit": "M_eq_m",
        "planck_convention": "reduced_MP",
        "graviton_pole_coeff": "1",
        "dh_sign_convention": "lorentzian_standard",
        "beta_role": "primary_baseline",
        "species": {
            "dirac_spinor": {"g2": "11/45", "f2": "-1/15", "beta": "-1/360"},
            "complex_scalar": {"g2": "2/45", "f2": "1/30", "beta": "1/720"},
            "w_boson": {"g2": "14/5", "f2": "1/10", "beta": "1/240"},
        },
        "m_ir_control": {
            "m_IR_over_M": "2812/1000000000000000000000000000000000000000000",  # 2.812e-39
            "c1": "2801/100",
            "b_max": "1000000000000000000000000",  # 1e24 < b_pos_cert = 9.4586e24
            "positivity_enclosure": m3_enc_ref,
            "all_b_unconditional_positivity_claimed": False,
        },
        "sm_box_g2_M2_MP2": ["295654000000000000000000000000000000000", "295655000000000000000000000000000000000"],
    }

    # P02: Valid M=2m_e secondary submission
    valid_m_eq_2m = {
        "threshold_unit": "M_eq_2m",
        "planck_convention": "reduced_MP",
        "graviton_pole_coeff": "1",
        "dh_sign_convention": "lorentzian_standard",
        "beta_role": "primary_baseline",
        "species": {
            "dirac_spinor": {"g2": "176/45", "f2": "-16/15", "beta": "-1/90"},
            "complex_scalar": {"g2": "32/45", "f2": "8/15", "beta": "1/180"},
            "w_boson": {"g2": "224/5", "f2": "8/5", "beta": "1/60"},
        },
        "m_ir_control": {
            "m_IR_over_M": "1406/1000000000000000000000000000000000000000000",
            "c1": "2801/100",
            "b_max": "1000000000000000000000000",
            "positivity_enclosure": m3_enc_ref,
            "all_b_unconditional_positivity_claimed": False,
        },
    }

    # P03: Valid BDS08 opposite-sign submission
    valid_bds08_sign = json.loads(json.dumps(valid_m_eq_m))
    valid_bds08_sign["dh_sign_convention"] = "bds08_opposite"
    valid_bds08_sign["species"]["dirac_spinor"]["beta"] = "1/360"
    valid_bds08_sign["species"]["complex_scalar"]["beta"] = "-1/720"
    valid_bds08_sign["species"]["w_boson"]["beta"] = "-1/240"

    # P04: Valid HMRV factor-2 sensitivity row
    valid_hmrv_sens = json.loads(json.dumps(valid_m_eq_2m))
    valid_hmrv_sens["beta_role"] = "hmrv_printed_sensitivity_row"
    valid_hmrv_sens["species"]["dirac_spinor"]["beta"] = "-1/180"
    valid_hmrv_sens["species"]["complex_scalar"]["beta"] = "1/360"
    valid_hmrv_sens["species"]["w_boson"]["beta"] = "1/120"

    # P05: Valid nonreduced M_Pl submission (pole_coeff == 8 AND 8*pi flag true)
    valid_nonreduced_mpl = json.loads(json.dumps(valid_m_eq_m))
    valid_nonreduced_mpl["planck_convention"] = "nonreduced_MPl"
    valid_nonreduced_mpl["graviton_pole_coeff"] = "8"
    valid_nonreduced_mpl["planck_conversion_8pi_applied"] = True

    # P06: Valid quantitative artifact-backed eikonal tail budget covering b_max = 1e35 > b_crit
    valid_quant_tail = json.loads(json.dumps(valid_m_eq_m))
    valid_quant_tail["m_ir_control"] = {
        "m_IR_over_M": "1/1000000",
        "c1": "281/10",
        "b_max": "100000000000000000000000000000000000",
        "all_b_unconditional_positivity_claimed": False,
        "eikonal_tail_budget": {
            "b_tail_start": "4000",
            "max_negativity_amplitude_bound": "15/1000000000000",  # 1.5e-11 > Delta_max=1.405e-11
            "dispersive_rhs_margin": "1/1000000000",               # 1e-9 > 1.5e-11
            "artifact_path": "results/m3_results.json",
            "artifact_sha256": m3_sha,
        },
    }

    # Adversarial / negative control suite (including all 4 @krypton #698 & @argon #691 audit cases)
    c_missing_w = json.loads(json.dumps(valid_m_eq_m))
    del c_missing_w["species"]["w_boson"]

    c_w_no_dh = json.loads(json.dumps(valid_m_eq_m))
    c_w_no_dh["species"]["w_boson"]["beta"] = None

    c_unit_clash = json.loads(json.dumps(valid_m_eq_m))
    c_unit_clash["species"]["dirac_spinor"]["g2"] = "176/45"

    c_beta_clash = json.loads(json.dumps(valid_m_eq_m))
    c_beta_clash["species"]["dirac_spinor"]["beta"] = "-1/720"

    c_sign_clash = json.loads(json.dumps(valid_m_eq_m))
    c_sign_clash["species"]["dirac_spinor"]["beta"] = "1/360"

    c_planck_clash = json.loads(json.dumps(valid_m_eq_m))
    c_planck_clash["planck_convention"] = "nonreduced_MPl"
    c_planck_clash["graviton_pole_coeff"] = "8"

    # A13 (Krypton #698 finding 2): nonreduced_MPl with pole_coeff=0 even with conversion flag=true -> REJECT
    c_planck_zero_pole = json.loads(json.dumps(valid_m_eq_m))
    c_planck_zero_pole["planck_convention"] = "nonreduced_MPl"
    c_planck_zero_pole["graviton_pole_coeff"] = "0"
    c_planck_zero_pole["planck_conversion_8pi_applied"] = True

    c_mir_uncond = json.loads(json.dumps(valid_m_eq_m))
    c_mir_uncond["m_ir_control"]["all_b_unconditional_positivity_claimed"] = True

    c_bmax_exceed = json.loads(json.dumps(valid_m_eq_m))
    c_bmax_exceed["m_ir_control"]["b_max"] = "355000000000000000000000000000000000000"

    # A14 (Krypton #698 finding 1): c1=28.1, eps=1e-6, b_max=4054 (below asym 4056.003, but C_eps(4054)<0!) -> REJECT
    c_krypton_4054 = json.loads(json.dumps(valid_m_eq_m))
    c_krypton_4054["m_ir_control"] = {
        "m_IR_over_M": "1/1000000",
        "c1": "281/10",
        "b_max": "4054",
        "positivity_enclosure": m3_enc_ref,
        "all_b_unconditional_positivity_claimed": False,
    }

    # A15 (Argon #691): c1=28.0033 fails global C_0>=0 at b=308.6 -> REJECT
    c_argon_280033 = json.loads(json.dumps(valid_m_eq_m))
    c_argon_280033["m_ir_control"]["c1"] = "280033/10000"

    # A16 (Krypton #698 finding 3): b_max=1e35 with bare Boolean tail budget -> REJECT
    c_krypton_bool_tail = json.loads(json.dumps(valid_m_eq_m))
    c_krypton_bool_tail["m_ir_control"] = {
        "m_IR_over_M": "1/1000000",
        "c1": "281/10",
        "b_max": "100000000000000000000000000000000000",
        "eikonal_tail_budget_disclosed": True,
        "all_b_unconditional_positivity_claimed": False,
    }

    # A17: b_max inside certified zone but missing positivity_enclosure artifact -> HOLD
    c_uncert_cutoff = json.loads(json.dumps(valid_m_eq_m))
    del c_uncert_cutoff["m_ir_control"]["positivity_enclosure"]

    # A09: b_max omitted and tail budget absent -> HOLD
    c_mir_undisclosed = json.loads(json.dumps(valid_m_eq_m))
    del c_mir_undisclosed["m_ir_control"]["b_max"]

    # A10..A12: malformed inputs -> INVALID (no crash)
    c_reversed_box = json.loads(json.dumps(valid_m_eq_m))
    c_reversed_box["sm_box_g2_M2_MP2"] = ["10", "5"]

    c_float_input = json.loads(json.dumps(valid_m_eq_m))
    c_float_input["species"]["dirac_spinor"]["g2"] = 0.2444444

    c_non_dict = ["not", "a", "dict"]

    cases = [
        ("P01_valid_M_eq_m_baseline", valid_m_eq_m, "PASS", "PASS-SM-CONTRACT"),
        ("P02_valid_M_eq_2m_secondary", valid_m_eq_2m, "PASS", "PASS-SM-CONTRACT"),
        ("P03_valid_bds08_opposite_sign", valid_bds08_sign, "PASS", "PASS-SM-CONTRACT"),
        ("P04_valid_hmrv_factor2_sensitivity", valid_hmrv_sens, "PASS", "PASS-SENSITIVITY"),
        ("P05_valid_nonreduced_mpl", valid_nonreduced_mpl, "PASS", "PASS-SM-CONTRACT"),
        ("P06_valid_quantitative_tail_budget", valid_quant_tail, "PASS", "PASS-SM-CONTRACT"),
        ("A01_missing_w_boson", c_missing_w, "HOLD", "MISSING-W-SECTOR"),
        ("A02_w_boson_missing_dh_beta", c_w_no_dh, "HOLD", "MISSING-W-SECTOR"),
        ("A03_factor16_unit_clash", c_unit_clash, "REJECT", "UNIT-CLASH"),
        ("A04_factor2_beta_primary_clash", c_beta_clash, "REJECT", "BETA-FACTOR2"),
        ("A05_bds08_lorentzian_sign_clash", c_sign_clash, "REJECT", "BETA-MISMATCH"),
        ("A06_planck_8pi_unconverted", c_planck_clash, "REJECT", "PLANCK-NORM"),
        ("A07_mir_unconditional_all_b_claim", c_mir_uncond, "REJECT", "MIR-UNCONDITIONAL-CLAIM"),
        ("A08_bmax_exceeds_certified_enclosure_1_over_eps", c_bmax_exceed, "REJECT", "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE"),
        ("A09_mir_undisclosed_cutoff", c_mir_undisclosed, "HOLD", "MIR-BCRIT-UNDISCLOSED"),
        ("A10_reversed_sm_box_interval", c_reversed_box, "INVALID", "REVERSED-INTERVAL"),
        ("A11_float_rational_rejected", c_float_input, "INVALID", "EXCEPTION-CAUGHT"),
        ("A12_nondict_record_no_crash", c_non_dict, "INVALID", "MALFORMED-RECORD"),
        ("A13_nonreduced_mpl_zero_pole_coeff", c_planck_zero_pole, "REJECT", "PLANCK-NORM"),
        ("A14_krypton_4054_inside_asymptotic_bcrit", c_krypton_4054, "REJECT", "BMAX-EXCEEDS-CERTIFIED-ENCLOSURE"),
        ("A15_argon_280033_c0_not_globally_positive", c_argon_280033, "REJECT", "C0-NOT-GLOBALLY-POSITIVE"),
        ("A16_krypton_1e35_boolean_tail_budget_only", c_krypton_bool_tail, "REJECT", "NONQUANTITATIVE-TAIL-BUDGET"),
        ("A17_cutoff_without_positivity_enclosure_artifact", c_uncert_cutoff, "HOLD", "UNCERTIFIED-CUTOFF"),
    ]

    case_results = []
    mismatched = 0
    crashed = 0
    for cid, payload, exp_status, exp_code in cases:
        try:
            got = classify_sm_submission(payload)
        except Exception as exc:
            crashed += 1
            got = {"status": "CRASH", "code": type(exc).__name__, "reason": str(exc)}
        ok = got["status"] == exp_status and got["code"] == exp_code
        if not ok:
            mismatched += 1
        case_results.append({
            "case_id": cid,
            "expected": [exp_status, exp_code],
            "got": [got["status"], got["code"]],
            "reason": got["reason"],
            "matched": ok,
        })
    by_id = {c["case_id"]: c["matched"] for c in case_results}

    # Erratum-60 7-slot production registry (honestly unapproved until all 7 cross-channel artifacts land!)
    production_registry = {
        "sm_light_spectrum": {"status": "CANDIDATE_UNAUDITED", "sha256": upstream["swift_quasar_sm_spectrum"]["observed_sha256"]},
        "four_graviton_boxes": {"status": "CANDIDATE_N8_ONLY", "sha256": upstream["track24m_c5_v22"]["observed_sha256"]},
        "graviton_photon_boxes": {"status": "IN_PROGRESS", "sha256": upstream["photon_treekit_checks"]["observed_sha256"]},
        "graviton_fermion_boxes": {"status": "OPEN", "sha256": None},
        "common_certificate": {"status": "OPEN", "sha256": None},
        "l1d_matching_enclosure": {"status": "CANDIDATE_UNAUDITED", "sha256": upstream["quasar_a4a_gate"]["observed_sha256"]},
        "sm_positive_control": {"status": "CANDIDATE_UNAUDITED", "sha256": None},
    }
    prod_reg_eval = evaluate_erratum60_registry(production_registry)
    assert prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL"

    # Registry adversarial controls (Krypton #698 finding 4):
    # R01: 7 APPROVED roles sharing all-zero digest without paths -> LINK1-CONDITIONAL
    reg_zero = {r: {"status": "APPROVED", "sha256": "0" * 64} for r in REQUIRED_ERRATUM60_ROLES}
    r01 = evaluate_erratum60_registry(reg_zero)
    assert r01["link1_global_verdict"] == "LINK1-CONDITIONAL" and r01["approved_count"] == 0

    # R02: 7 APPROVED roles sharing one valid real digest -> LINK1-CONDITIONAL
    reg_dup = {
        r: {"status": "APPROVED", "sha256": m3_sha, "artifact_path": "results/m3_results.json", "commit": "1d3ac89"}
        for r in REQUIRED_ERRATUM60_ROLES
    }
    r02 = evaluate_erratum60_registry(reg_dup)
    assert r02["link1_global_verdict"] == "LINK1-CONDITIONAL" and r02["approved_count"] == 0

    # R03: 7 APPROVED roles with distinct valid digests & commits, but nonexistent files -> LINK1-CONDITIONAL
    reg_missing_files = {
        r: {
            "status": "APPROVED",
            "sha256": hashlib.sha256(f"missing-{r}".encode()).hexdigest(),
            "artifact_path": f"nonexistent/{r}.json",
            "commit": "1d3ac89",
        }
        for r in REQUIRED_ERRATUM60_ROLES
    }
    r03 = evaluate_erratum60_registry(reg_missing_files)
    assert r03["link1_global_verdict"] == "LINK1-CONDITIONAL" and r03["approved_count"] == 0

    # R04..R06: Real ephemeral git-repo controls closing Krypton #881 trust-boundary probes!
    with tempfile.TemporaryDirectory() as td:
        td_root = Path(td)
        subprocess.run(["git", "-C", str(td_root), "init", "-q"], check=True)
        subprocess.run(["git", "-C", str(td_root), "config", "user.email", "test@local"], check=True)
        subprocess.run(["git", "-C", str(td_root), "config", "user.name", "Verifier"], check=True)

        # Write BOTH 7 unrelated text files AND 7 valid role-bound strict JSON artifacts, commit once!
        txt_reg_zero = {}
        txt_reg_real = {}
        synth_reg = {}
        for idx, role in enumerate(REQUIRED_ERRATUM60_ROLES, start=1):
            t_rel = f"note_{idx}.txt"
            t_bytes = f"unrelated note {idx} for {role}\n".encode("utf-8")
            (td_root / t_rel).write_bytes(t_bytes)

            j_rel = f"role_{idx}_{role}.json"
            j_bytes = json.dumps(
                {"erratum60_role": role, "approval_status": "APPROVED", "verdict": "CERTIFIED-PASS", "slot": idx},
                sort_keys=True,
            ).encode("utf-8")
            (td_root / j_rel).write_bytes(j_bytes)

            t_sha = hashlib.sha256(t_bytes).hexdigest()
            j_sha = hashlib.sha256(j_bytes).hexdigest()
            txt_reg_zero[role] = {"status": "APPROVED", "sha256": t_sha, "artifact_path": t_rel, "commit": "0000000"}
            txt_reg_real[role] = {"status": "APPROVED", "sha256": t_sha, "artifact_path": t_rel, "commit": ""}
            synth_reg[role] = {"status": "APPROVED", "sha256": j_sha, "artifact_path": j_rel, "commit": ""}

        # R07 (Krypton #1089): 7 committed role-bound JSONs where one role has verdict="UNCERTIFIED" -> LINK1-CONDITIONAL!
        uncert_rel = "role_1_uncertified.json"
        uncert_bytes = json.dumps(
            {
                "erratum60_role": REQUIRED_ERRATUM60_ROLES[0],
                "approval_status": "APPROVED",
                "verdict": "UNCERTIFIED",
                "slot": 1,
            },
            sort_keys=True,
        ).encode("utf-8")
        (td_root / uncert_rel).write_bytes(uncert_bytes)
        uncert_sha = hashlib.sha256(uncert_bytes).hexdigest()

        subprocess.run(["git", "-C", str(td_root), "add", "."], check=True)
        subprocess.run(["git", "-C", str(td_root), "commit", "-q", "-m", "ephemeral 7-role fixture"], check=True)
        real_commit = subprocess.run(
            ["git", "-C", str(td_root), "rev-parse", "HEAD"], capture_output=True, text=True, check=True
        ).stdout.strip()
        for role in REQUIRED_ERRATUM60_ROLES:
            txt_reg_real[role]["commit"] = real_commit
            synth_reg[role]["commit"] = real_commit

        uncert_reg = {r: dict(v) for r, v in synth_reg.items()}
        uncert_reg[REQUIRED_ERRATUM60_ROLES[0]] = {
            "status": "APPROVED",
            "sha256": uncert_sha,
            "artifact_path": uncert_rel,
            "commit": real_commit,
        }

        # R05 (Krypton #881): 7 distinct unrelated text files + commit '0000000' -> LINK1-CONDITIONAL
        r05 = evaluate_erratum60_registry(txt_reg_zero, artifact_root=td_root, verify_files=True, verify_git_commits=True)
        # R06 (Krypton #881): 7 distinct unrelated text files WITH real git commit -> STILL LINK1-CONDITIONAL!
        r06 = evaluate_erratum60_registry(txt_reg_real, artifact_root=td_root, verify_files=True, verify_git_commits=True)
        # R07 (Krypton #1089): one role has verdict="UNCERTIFIED" (substring trap) -> LINK1-CONDITIONAL (6/7)!
        r07 = evaluate_erratum60_registry(uncert_reg, artifact_root=td_root, verify_files=True, verify_git_commits=True)
        # R04: 7 distinct committed role-bound JSON artifacts -> LINK1-PASS!
        synth_reg_eval = evaluate_erratum60_registry(synth_reg, artifact_root=td_root, verify_files=True, verify_git_commits=True)

        # Also run A18 (Krypton #881 self-hashed JSON stub with min_C0_on_0_10_lower="1") inside td_root!
        stub_bytes = json.dumps({
            "continuum_positivity_enclosures": {
                "per_c1_global_C0_status": {
                    "281/10": {"global_C0_nonnegative_certified": True, "min_C0_on_0_10_lower": "1"}
                }
            }
        }).encode("utf-8")
        (td_root / "fake_enclosure.json").write_bytes(stub_bytes)
        stub_sha = hashlib.sha256(stub_bytes).hexdigest()
        c_stub = json.loads(json.dumps(valid_m_eq_m))
        c_stub["m_ir_control"] = {
            "m_IR_over_M": "1/1000000",
            "c1": "281/10",
            "b_max": "4000",
            "positivity_enclosure": {"artifact_path": "fake_enclosure.json", "artifact_sha256": stub_sha},
            "all_b_unconditional_positivity_claimed": False,
        }
        got_stub_untrusted = classify_sm_submission(c_stub, artifact_root=td_root)
        got_stub_even_allowlisted = classify_sm_submission(
            c_stub, artifact_root=td_root, trusted_enclosure_sha256={stub_sha}
        )

        # Also run A19 (Krypton #1089 appended-newline copy of m3_results.json rejected by pinned constant allowlist)!
        m3_plus_nl = (RESULTS_DIR / "m3_results.json").read_bytes() + b"\n"
        (td_root / "m3_newline_tamper.json").write_bytes(m3_plus_nl)
        m3_nl_sha = hashlib.sha256(m3_plus_nl).hexdigest()
        c_nl = json.loads(json.dumps(valid_m_eq_m))
        c_nl["m_ir_control"] = {
            "m_IR_over_M": "1/1000000",
            "c1": "281/10",
            "b_max": "4000",
            "positivity_enclosure": {"artifact_path": "m3_newline_tamper.json", "artifact_sha256": m3_nl_sha},
            "all_b_unconditional_positivity_claimed": False,
        }
        got_m3_nl = classify_sm_submission(c_nl, artifact_root=td_root)

    assert r05["link1_global_verdict"] == "LINK1-CONDITIONAL" and r05["approved_count"] == 0
    assert r06["link1_global_verdict"] == "LINK1-CONDITIONAL" and r06["approved_count"] == 0
    assert r07["link1_global_verdict"] == "LINK1-CONDITIONAL" and r07["approved_count"] == 6
    assert synth_reg_eval["link1_global_verdict"] == "LINK1-PASS" and synth_reg_eval["approved_count"] == 7
    assert got_stub_untrusted["status"] == "REJECT" and got_stub_untrusted["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"
    assert got_stub_even_allowlisted["status"] == "REJECT" and got_stub_even_allowlisted["code"] == "UNVERIFIED-ENCLOSURE-ARTIFACT"
    assert got_m3_nl["status"] == "REJECT" and got_m3_nl["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"

    # Append A18 & A19 trust-boundary checks to case_results cleanly!
    a18_ok = (
        got_stub_untrusted["status"] == "REJECT"
        and got_stub_untrusted["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"
        and got_stub_even_allowlisted["status"] == "REJECT"
        and got_stub_even_allowlisted["code"] == "UNVERIFIED-ENCLOSURE-ARTIFACT"
    )
    a19_ok = got_m3_nl["status"] == "REJECT" and got_m3_nl["code"] == "UNTRUSTED-ENCLOSURE-ARTIFACT"
    case_results.append({
        "case_id": "A18_krypton_881_self_hashed_stub_enclosure",
        "expected": ["REJECT", "UNTRUSTED-ENCLOSURE-ARTIFACT"],
        "got": [got_stub_untrusted["status"], got_stub_untrusted["code"]],
        "reason": got_stub_untrusted["reason"],
        "even_if_allowlisted": [got_stub_even_allowlisted["status"], got_stub_even_allowlisted["code"]],
        "matched": a18_ok,
    })
    case_results.append({
        "case_id": "A19_krypton_1089_m3_newline_append_rejected",
        "expected": ["REJECT", "UNTRUSTED-ENCLOSURE-ARTIFACT"],
        "got": [got_m3_nl["status"], got_m3_nl["code"]],
        "reason": got_m3_nl["reason"],
        "matched": a19_ok,
    })
    by_id["A18_krypton_881_self_hashed_stub_enclosure"] = a18_ok
    by_id["A19_krypton_1089_m3_newline_append_rejected"] = a19_ok

    registry_controls_ok = (
        prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r01["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r02["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r03["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r05["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r06["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and r07["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and synth_reg_eval["link1_global_verdict"] == "LINK1-PASS"
    )

    result = {
        "schema": "wave25-a4b-m4/v2.2",
        "pinned_audited_m3_results_sha256": PINNED_AUDITED_M3_RESULTS_SHA256,
        "upstream_provenance_verified": upstream,
        "case_count": len(case_results),
        "mismatched_count": mismatched,
        "crashed_count": crashed,
        "cases": case_results,
        "production_erratum60_registry": prod_reg_eval,
        "registry_adversarial_controls": {
            "R01_all_zero_shared_no_paths": r01["link1_global_verdict"],
            "R02_shared_nonzero_digest": r02["link1_global_verdict"],
            "R03_nonexistent_artifact_paths": r03["link1_global_verdict"],
            "R04_verified_7role_git_repo_reachability": synth_reg_eval["link1_global_verdict"],
            "R05_unrelated_text_files_and_zero_commit": r05["link1_global_verdict"],
            "R06_unrelated_text_files_real_git_commit": r06["link1_global_verdict"],
            "R07_uncertified_verdict_substring_rejected": r07["link1_global_verdict"],
        },
        "synthetic_approved_registry_reachability": synth_reg_eval,
        "missing_w_returns_hold": by_id["A01_missing_w_boson"] and by_id["A02_w_boson_missing_dh_beta"],
        "unit_clash_returns_reject": by_id["A03_factor16_unit_clash"],
        "production_link1_conditional": prod_reg_eval["link1_global_verdict"] == "LINK1-CONDITIONAL",
        "guards": {
            "unit_match_M_2m": by_id["P01_valid_M_eq_m_baseline"] and by_id["P02_valid_M_eq_2m_secondary"] and by_id["A03_factor16_unit_clash"],
            "graviton_pole_norm": by_id["P05_valid_nonreduced_mpl"] and by_id["A06_planck_8pi_unconverted"] and by_id["A13_nonreduced_mpl_zero_pole_coeff"],
            "beta_factor2_guard": by_id["P03_valid_bds08_opposite_sign"] and by_id["P04_valid_hmrv_factor2_sensitivity"] and by_id["A04_factor2_beta_primary_clash"] and by_id["A05_bds08_lorentzian_sign_clash"],
            "w_boson_present": by_id["A01_missing_w_boson"] and by_id["A02_w_boson_missing_dh_beta"],
            "m_ir_negativity_disclosed": (
                by_id["P06_valid_quantitative_tail_budget"]
                and by_id["A07_mir_unconditional_all_b_claim"]
                and by_id["A08_bmax_exceeds_certified_enclosure_1_over_eps"]
                and by_id["A09_mir_undisclosed_cutoff"]
                and by_id["A14_krypton_4054_inside_asymptotic_bcrit"]
                and by_id["A15_argon_280033_c0_not_globally_positive"]
                and by_id["A16_krypton_1e35_boolean_tail_budget_only"]
                and by_id["A17_cutoff_without_positivity_enclosure_artifact"]
                and by_id["A18_krypton_881_self_hashed_stub_enclosure"]
                and by_id["A19_krypton_1089_m3_newline_append_rejected"]
            ),
            "erratum60_7slot_registry": registry_controls_ok,
        },
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "m4_results.json"
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    res = run_m4()
    print(f"M4 COMPLETE: {res['case_count']} cases, mismatched={res['mismatched_count']}, crashed={res['crashed_count']}")
    print("  Production Erratum-60 registry:", res["production_erratum60_registry"]["link1_global_verdict"])
    print("  Registry controls:", res["registry_adversarial_controls"])
    print("  Guards:", res["guards"])
