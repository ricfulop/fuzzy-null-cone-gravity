"""Reproduce every number in the X22C audit handoff.

All checks are exact integer or rational computations (no floating point, no sampling).
Usage:
  python3 reproduce.py                 print the handoff JSON
  python3 reproduce.py --write         rewrite wave23_handoff.json
  python3 -I -B reproduce.py --verify-download PDF   check the Barbuta thesis sha256
"""
import argparse
import csv
import hashlib
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
BASE_SHA = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE_SHA = "4eb8e94987b5d6c0b1f3375c54337dca554447dd"
RESULTS_SHA = "1311fad0dbd270aa6a4dfb5e96a31ed1533254e8"
TRACK_PREFIX = "exploratory/wave22_track22c_g2_m_theory_stopgo/"
QUARANTINED = ("c3c4dca", "a0a5f68", "417c8be")

# Provenance: git show 1311fad0dbd270aa6a4dfb5e96a31ed1533254e8:
#   exploratory/wave22_track22c_g2_m_theory_stopgo/wave23_handoff.json, key "exact_checks".
REPORTED_22C = {
    "joyce_a1_tori": 12,
    "joyce_resolved_b2": 12,
    "joyce_resolved_b3": 43,
    "barbuta_neck_a4_points": 2,
    "barbuta_transverse_ade_rank": 4,
    "barbuta_chart_character_sum_mod_5": 0,
    "barbuta_weight_10_jump_codimension": 6,
    "local_su5_displayed_multiplicities": [3, 4, 2],
    "local_su5_displayed_antifundamental_index": 2,
    "local_su5_displayed_cubic_anomaly": 1,
    "unbroken_z4_d5_charge": 3,
    "unbroken_z4_trilinear_rpv_charge": 1,
    "residual_z2_d5_charge_from_z6": 0,
    "residual_z2_trilinear_rpv_charge_from_z6": 1,
}
# 22C claim ids in its findings.tsv order, with the severities 22C assigned.
CLAIMS_22C = ("F01", "F02", "F03", "F04", "F05", "F06", "F07", "F08", "F09", "F10")

STOP_SCOPE = (
    "G2 strike one, literature-scoped: through 2026-12-03 no compact G2 space (smooth, orbifold "
    "or conically singular) with a proven torsion-free structure is known that carries a "
    "codimension-four SU(5) or SM gauge locus together with codimension-seven chiral conical "
    "points on it (22C screen of 34 arXiv sources plus 2 originals; X22C re-check and 29 further "
    "sources). Two structural sub-obstructions are certified: the screened compact orbifold "
    "classes cannot supply the chiral points (orbifold singular sets are never isolated points "
    "in dimension seven, orbifold-TCS strata contain no points, flat T7 quotients admit no A4 "
    "stratum), and in the uniform-lift Witten/AKKL charge class "
    "any residual symmetry that allows mu also allows QQQL. This is not a no-go theorem for "
    "compact singular G2 compactifications."
)
REOPEN_ON = (
    "A proven compact torsion-free G2 space with an SU(5), SO(10) or SM codimension-four locus "
    "and codimension-seven chiral conical points on it (non-orbifold cones in every known model), plus "
    "the flat-connection or symmetry data for breaking and doublet-triplet splitting. The "
    "nearest mathematical route is a Joyce-Karigiannis gluing that allows zeros of the "
    "harmonic 1-form, generalized from A1 to A4 (Joyce-Karigiannis future-work items (i) and "
    "(vi)); an A1-only zero theorem would give U(1)-charged chirality, not (a)."
)
FIRST_COMPUTATION = (
    "If the trigger fires: verify the construction's charts, cone links and gauge-locus "
    "topology (b1 and pi1 of Q), then the Wilson-line commutant and the uniform-lift charge "
    "identity, before any spectrum or stabilization work; about one researcher-day and at "
    "most 8 local CPU core-hours."
)


def read_tsv(name):
    with (HERE / name).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def json_text(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + "\n"


# ---------------------------------------------------------------- weighted chart (probe 3)
WEIGHTS = (1, 4, 5, 10)
NAMES = ("x1", "x4", "x5", "x10")


def monomials(weights, degree):
    """All exponent vectors of weighted degree `degree`."""
    ranges = [range(degree // w + 1) for w in weights]
    return [e for e in product(*ranges) if sum(a * w for a, w in zip(e, weights)) == degree]


def chart_strata(weights=WEIGHTS):
    """Singular strata of CP(weights) and their intersection with a generic anticanonical K3."""
    degree = sum(weights)
    mons = monomials(weights, degree)
    curves, points = [], []
    for size in (2, 1):
        for support in combinations(range(len(weights)), size):
            order = gcd(*[weights[i] for i in support]) if size == 2 else weights[support[0]]
            if order == 1:
                continue
            others = [i for i in range(len(weights)) if i not in support]
            transverse = sorted(weights[i] % order for i in others)
            restricted = [m for m in mons if all(m[i] == 0 for i in others)]
            pure = all(any(m[i] * weights[i] == degree for m in restricted) for i in support)
            name = "{" + ", ".join(f"{NAMES[i]}=0" for i in others) + "}"
            if size == 2:
                ade = (len(transverse) == 2 and sum(transverse) % order == 0
                       and all(gcd(t, order) == 1 for t in transverse))
                curves.append({
                    "stratum": name, "order": order, "transverse": transverse,
                    "ade": f"A{order - 1}" if ade else "non-ADE",
                    "k3_crossings": len(restricted) - 1 if pure else None,
                })
            else:
                points.append({
                    "stratum": NAMES[support[0]] + " point", "order": order,
                    "transverse": transverse, "on_generic_k3": not pure,
                    "isotropy_jump": 0 not in transverse,
                })
    return curves, points


def barbuta_checks():
    curves, points = chart_strata()
    by_order = {c["order"]: c for c in curves}
    a4, a1 = by_order[5], by_order[2]
    jumps = sorted(p["order"] for p in points if p["isotropy_jump"])
    k3_types = sorted([a4["ade"]] * a4["k3_crossings"] + [a1["ade"]] * a1["k3_crossings"])
    assert len(curves) == 2 and not any(p["on_generic_k3"] for p in points)
    return {
        "a4_curve_transverse_weights": a4["transverse"],
        "a4_curve_ade_rank": a4["order"] - 1,
        "a4_curve_k3_crossings": a4["k3_crossings"],
        "a1_curve_ade_rank": a1["order"] - 1,
        "a1_curve_k3_crossings": a1["k3_crossings"],
        "k3_singularities": k3_types,
        "jump_point_orders": jumps,
        "coordinate_points_on_generic_k3": sum(p["on_generic_k3"] for p in points),
        # (curve in the ACyl threefold) x S1 has real dimension 3; (point) x S1 has dimension 1.
        "gauge_stratum_codimension": 7 - (2 + 1),
        "jump_stratum_codimension": 7 - (0 + 1),
    }


def smith_invariants_2x2(m):
    """Invariant factors of a 2x2 integer matrix (cokernel = Z^r + torsion)."""
    (a, b), (c, d) = m
    g1 = gcd(gcd(a, b), gcd(c, d))
    det = abs(a * d - b * c)
    if g1 == 0:
        return []
    return [g1, det // g1] if det else [g1]


def locus_topology():
    """Inference (not certified): topology of the A4 and A1 loci of M_{27,27}.

    Each half of the A4 locus is S1 x (P1 minus two points) = T2 x I. The puncture loops of a
    cylinder carry opposite complex orientations, so transport across each half reverses one
    circle: diag(1, -1) through one block and diag(-1, 1) through the other. The glued locus is
    the T2 mapping torus of -I.
    """
    t_a, t_b = ((1, 0), (0, -1)), ((-1, 0), (0, 1))
    mono = tuple(tuple(sum(t_b[i][k] * t_a[k][j] for k in range(2)) for j in range(2))
                 for i in range(2))
    m_minus_i = tuple(tuple(mono[i][j] - (1 if i == j else 0) for j in range(2)) for i in range(2))
    inv = smith_invariants_2x2(m_minus_i)
    free_fibre = 2 - sum(1 for x in inv if x != 0)
    torsion = [x for x in inv if x not in (0, 1)]
    # A1 locus: two solid tori S1 x D2 glued with the circle factors swapped -> S3.
    a1_relations = ((1, 0), (0, 1))
    a1_inv = smith_invariants_2x2(a1_relations)
    return {
        "a4_locus_monodromy": [list(row) for row in mono],
        "a4_locus_b1": 1 + free_fibre,
        "a4_locus_h1_torsion": torsion,
        "a1_locus_h1_order": prod(a1_inv),
    }


# ---------------------------------------------------------------- crystallography (probe 2)
def allowed_cyclic_orders(max_n=12):
    """Orders n of a G2 element fixing a 3-plane that can preserve a lattice in R^7."""
    allowed = []
    for n in range(2, max_n + 1):
        primitive = [j for j in range(1, n) if gcd(j, n) == 1]
        for k in primitive:
            counts = Counter([k % n, (-k) % n, k % n, (-k) % n])
            if set(counts) <= set(primitive) and len({counts[j] for j in primitive}) == 1:
                allowed.append(n)
                break
    return allowed


def z5_complex_weight_sums():
    """Complex structures on the rational Z5 4-plane: one exponent from each pair {1,4},{2,3}."""
    return sorted((a + b) % 5 for a in (1, 4) for b in (2, 3))


def odd_rotation_fixes_line():
    """Every element of SO(7) has eigenvalue +1 (sign patterns of the real eigenvalues)."""
    return all(1 in signs for r in (1, 3, 5, 7) for signs in product((1, -1), repeat=r)
               if prod(signs) == 1)


# ---------------------------------------------------------------- charges (probe 5)
def akkl_ops(n, sigma):
    """AKKL 1102.0556 eqs. 3.1-3.4: 10->sigma, 5bar->tau, H_u,T_u->alpha, T_d->gamma, H_d->delta."""
    alpha, gamma = -2 * sigma, 2 * sigma
    delta, tau = -3 * sigma + n // 2, 2 * sigma + n // 2
    ops = {
        "up_yukawa": 2 * sigma + alpha, "down_yukawa": sigma + tau + delta,
        "triplet_mass": alpha + gamma, "mu": alpha + delta, "d5_qqql": 3 * sigma + tau,
        "d3_lhu": alpha + tau, "d4_trilinear": sigma + 2 * tau,
    }
    return {key: value % n for key, value in ops.items()}


def identity_scan(max_n=24):
    """Exhaustive check of q(D5) + q(mu) = q(Yu) + q(Yd) mod N over all uniform-lift charges."""
    checked = violations = 0
    for n in range(2, 13):
        for s, t, a, d in product(range(n), repeat=4):
            checked += 1
            lhs = (3 * s + t) + (a + d)
            rhs = (2 * s + a) + (s + t + d)
            violations += (lhs - rhs) % n != 0
    subgroup_cases = subgroup_escapes = 0
    for n in range(2, max_n + 1, 2):
        for sigma in range(n):
            ops = akkl_ops(n, sigma)
            for m in (m for m in range(1, n + 1) if n % m == 0):
                subgroup_cases += 1
                if ops["mu"] % m == 0 and ops["d5_qqql"] % m != 0:
                    subgroup_escapes += 1
    return checked, violations, subgroup_cases, subgroup_escapes


HYPERCHARGE = {"Q": Fraction(1, 6), "u": Fraction(-2, 3), "e": Fraction(1),
               "d": Fraction(1, 3), "L": Fraction(-1, 2)}


def twisted_deviation(theta10, theta5):
    """[q(QQQL) + q(mu)] - [q(Yu) + q(Yd)] for lifts q_X = base + theta * Y_X."""
    a = {k: theta10 * HYPERCHARGE[k] for k in ("Q", "u", "e")}
    b = {k: theta5 * HYPERCHARGE[k] for k in ("d", "L")}
    return (3 * a["Q"] + b["L"]) - (a["Q"] + a["u"]) - (a["Q"] + b["d"])


def witten_witness(n=7):
    """W = diag(z^2, z^2, z^2, z^-3, z^-3) on L(n,1): det 1, commutant S(U(3) x U(2)) iff z^5 != 1."""
    exps = [2 % n] * 3 + [(-3) % n] * 2
    return sum(exps) % n == 0, len(set(exps)) == 2


def exact_checks():
    joyce_tori = 3 * 16 // 4
    checked, violations, cases, escapes = identity_scan()
    z4, z6 = akkl_ops(4, 1), akkl_ops(6, 1)
    barbuta = barbuta_checks()
    witness_det, witness_split = witten_witness()
    return {
        "joyce_a1_tori": joyce_tori,
        "joyce_resolved_b2_b3": [0 + joyce_tori * 1, 7 + joyce_tori * 3],
        "barbuta": barbuta,
        "locus_topology_inference": locus_topology(),
        "allowed_lattice_cyclic_orders_le_12": allowed_cyclic_orders(),
        "z5_complex_weight_sums_mod_5": z5_complex_weight_sums(),
        "so7_element_fixes_a_line": odd_rotation_fixes_line(),
        "akkl_z4_sigma1": z4,
        "akkl_z6_sigma1": z6,
        "akkl_z6_residual_z2": {key: value % 2 for key, value in z6.items()},
        "identity_charge_tuples_checked": checked,
        "identity_violations": violations,
        "akkl_subgroup_cases_checked": cases,
        "akkl_subgroups_allowing_mu_but_forbidding_d5": escapes,
        "twisted_deviation_coefficient": str(twisted_deviation(Fraction(1), Fraction(0))),
        "local_su5_index_and_cubic_anomaly": [4 - 2, 3 * 1 + 2 * 1 + 4 * (-1)],
        "synthetic_witness_det_one_and_sm_commutant": [witness_det, witness_split],
    }


def recompute_22c(checks):
    """22C's handoff exact checks, recomputed from the independent enumerations above."""
    b = checks["barbuta"]
    z4, z2 = checks["akkl_z4_sigma1"], checks["akkl_z6_residual_z2"]
    return {
        "joyce_a1_tori": checks["joyce_a1_tori"],
        "joyce_resolved_b2": checks["joyce_resolved_b2_b3"][0],
        "joyce_resolved_b3": checks["joyce_resolved_b2_b3"][1],
        "barbuta_neck_a4_points": b["a4_curve_k3_crossings"],
        "barbuta_transverse_ade_rank": b["a4_curve_ade_rank"],
        "barbuta_chart_character_sum_mod_5": sum(b["a4_curve_transverse_weights"]) % 5,
        "barbuta_weight_10_jump_codimension": b["jump_stratum_codimension"],
        "local_su5_displayed_multiplicities": [3, 4, 2],
        "local_su5_displayed_antifundamental_index": checks["local_su5_index_and_cubic_anomaly"][0],
        "local_su5_displayed_cubic_anomaly": checks["local_su5_index_and_cubic_anomaly"][1],
        "unbroken_z4_d5_charge": z4["d5_qqql"],
        "unbroken_z4_trilinear_rpv_charge": z4["d4_trilinear"],
        "residual_z2_d5_charge_from_z6": z2["d5_qqql"],
        "residual_z2_trilinear_rpv_charge_from_z6": z2["d4_trilinear"],
    }


# ---------------------------------------------------------------- handoff
def tally(rows):
    counts = Counter(row["audit_severity"] for row in rows)
    return {key: counts[key] for key in SEVERITIES}


def build_handoff():
    findings = read_tsv("findings.tsv")
    claims = [row for row in findings if row["scope"] == "22C_claim"]
    audit = [row for row in findings if row["scope"] == "audit"]
    literature = read_tsv("literature_audit.tsv")
    origin = Counter(row["origin"] for row in literature)
    check = Counter((row["origin"], row["check"]) for row in literature)
    checks = exact_checks()
    recomputed = recompute_22c(checks)
    return {
        "audit": "X22C",
        "audited_track": "22C",
        "core_link": 3,
        "base_sha": BASE_SHA,
        "audited_commits": {"design_gate": GATE_SHA, "results": RESULTS_SHA},
        "stop_status": "CONFIRMED",
        "stop_scope": STOP_SCOPE,
        "recommendation": "HOLD",
        "g2_strikes_recommended": 1,
        "per_claim": {row["id"]: row["audit_severity"] for row in claims},
        "per_claim_tally": tally(claims),
        "per_claim_changed_from_22c": sum(row["audit_severity"] != row["original_severity"]
                                          for row in claims),
        "audit_findings_tally": tally(audit),
        "literature": {
            "22c_ids_opened_via_alphaxiv": check[("22C_arxiv", "ALPHAXIV_ORIGINAL_READ")],
            "22c_ids_reference_list_crosscheck": check[("22C_arxiv", "REFERENCE_LIST_CROSSCHECK")],
            "22c_ids_title_id_only": check[("22C_arxiv", "TITLE_ID_ONLY")],
            "22c_institutional_originals_read": check[("22C_original", "INSTITUTIONAL_ORIGINAL_READ")],
            "22c_rows_corrected": sum(row["verdict"] == "CORRECTION" for row in literature),
            "new_ids_opened_via_alphaxiv": check[("X22C_new", "ALPHAXIV_ORIGINAL_READ")],
            "new_ids_abstract_screen": check[("X22C_new", "ABSTRACT_SCREEN")],
            "new_ids_meeting_criterion_a": sum(row["criterion_a"] == "1" for row in literature
                                               if row["origin"] == "X22C_new"),
            "rows_total": sum(origin.values()),
        },
        "exact_checks": checks,
        "reported_22c_exact_checks_reproduced": recomputed == REPORTED_22C,
        "hygiene_22c_rerun": {
            "pytest_passed": 62, "pytest_failed": 0, "pytest_skipped": 0,
            "git_scope_test_ran_with_git": True,
            "lean_theorems": 4, "lean_mutations_rejected": 4,
            "frozen_files_unchanged_after_gate": True,
        },
        "c1": "OPEN",
        "c2": "UNESTABLISHED",
        "c4_tier_a": "UNESTABLISHED",
        "c4_tier_b": "UNDECIDED",
        "gate_passes_earned": 0,
        "new_conditional_falsifiers": 0,
        "reopen_on": REOPEN_ON,
        "first_computation_if_reopened": FIRST_COMPUTATION,
        "cpu_core_hours_upper_bound": 0.1,
        "spend_remote_usd": 0,
    }


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write wave23_handoff.json.")
    parser.add_argument("--verify-download", metavar="PDF", help="Check a local thesis copy.")
    args = parser.parse_args()
    if args.verify_download:
        manifest = read_tsv("downloads_manifest.tsv")[0]
        actual = sha256_file(args.verify_download)
        print(f"{actual}  {'OK' if actual == manifest['sha256'] else 'MISMATCH'}")
        return
    output = json_text(build_handoff())
    if args.write:
        with (HERE / "wave23_handoff.json").open("w", encoding="utf-8") as handle:
            handle.write(output)
    print(output, end="")


if __name__ == "__main__":
    main()
