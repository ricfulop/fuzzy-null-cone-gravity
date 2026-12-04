"""Replay the source transcription, Hodge count, and frozen verdict."""
import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path
import re
import sys
from time import sleep
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from control import (chi_threshold, cube_bounds,
                     family_verdict, stretch, symmetric_tau)

KS_HASH = "5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038"
KS_URL = "https://hep.itp.tuwien.ac.at/~kreuzer/pub/misc/alltoric.spec.gz"
CGI_URL = "https://quark.itp.tuwien.ac.at/cgi-bin/cy/cydata.cgi?h11={}&h12={}&L=100000"
SEVERITIES = {"MAJOR": 2, "MINOR": 1, "VERIFIED_PASS": 3, "OPEN": 3, "CRITICAL": 0}


def read(name):
    return json.loads((HERE / name).read_text())


def write(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def cube(terms, vector):
    vector = tuple(map(F, vector))
    answer = F(0)
    for k, indices in terms:
        choices = factorial(3) // prod(factorial(n) for n in Counter(indices).values())
        answer += choices * k * prod(vector[i] for i in indices)
    return answer


def o7_cube(row):
    if row.get("o7_cube_direct") is not None:
        return F(row["o7_cube_direct"])
    if row["cubic_terms"] is None:
        return None
    return row.get("cubic_multiplier", 1) * cube(row["cubic_terms"], row["o7_class"])


def curvature(chi, k, n, euler):
    if chi is None or chi >= 0:
        return "OPEN"
    lo, hi = cube_bounds(chi, k, n)
    target = F(euler, 24)**3
    if lo > target:
        return "PASS"
    if hi < target:
        return "FAIL"
    return "OPEN"


def build_screen():
    result = []
    for row in read("model_inputs.json"):
        k = row["kappa"]
        chi = 2 * (row["hodge"][0] - row["hodge"][1]) if row["hodge"] else None
        o7 = o7_cube(row)
        corrected = chi + 2 * o7 if o7 is not None and chi is not None else None
        euler = row.get("surface_euler", [12 - x for x in k])
        equal = k and len(set(k)) == 1
        corrected_tau = symmetric_tau(corrected, k) if k and corrected is not None else None
        raw_tau = symmetric_tau(chi, k) if k and chi is not None else None
        t1, t2 = "OPEN", "OPEN"
        if k and equal and not row.get("formal_proxy"):
            t1 = stretch(corrected, k[0], len(k))
            t2 = curvature(corrected, k[0], len(k), euler[0])
        t3 = "OPEN" if row["chiral_evidence"] is None else (
            "PASS" if row["chiral_evidence"] == 3 else "FAIL"
        )
        result.append({
            **row, "chi": chi,
            "o7_cube": str(o7) if o7 is not None else None,
            "chi_hat": int(corrected) if corrected is not None and corrected.denominator == 1
                else str(corrected) if corrected is not None else None,
            "source_url": f"https://www.alphaxiv.org/pdf/{row['arxiv']}",
            "surface_euler": euler,
            "tau_string_corrected": corrected_tau,
            "gs_tau_E_corrected": corrected_tau,
            "tau_string_bare": raw_tau,
            "tau_string_max_individual_corrected": (
                [symmetric_tau(corrected, [x]) for x in k]
                if corrected is not None else []
            ),
            "scope": "formal equal-exponent LVS proxy" if row.get("formal_proxy")
                else "leading diagonal LVS diagnostic where data available",
            "T1": t1, "T2": t2, "T3": t3,
        })
    return result


def parse_ks(raw):
    if sha256(raw).hexdigest() != KS_HASH:
        raise ValueError("Hodge archive SHA-256 mismatch")
    pairs = [tuple(map(int, line.split())) for line in gzip.decompress(raw).splitlines()
             if not line.startswith(b"#")]
    if len(set(pairs)) != 30108 or len(pairs) != 30108:
        raise ValueError("Unexpected Hodge catalogue size")
    if any(c != 2 * (a - b) for a, b, c in pairs):
        raise ValueError("Inconsistent Euler number")
    return [(a, b, c) for a, b, c in pairs if a >= 2 and b - a >= 275]


def cgi_count(payload, a, b):
    match = re.findall(rb"#NF:\s*(\d+)", payload)
    hits = re.findall(rb"H:\s*(\d+),(\d+)\s*\[(-?\d+)\]", payload)
    counts = Counter(tuple(map(int, hit)) for hit in hits)
    if len(match) != 1 or counts != {(a, b, 2 * (a - b)): int(match[0])}:
        raise ValueError(f"Wrong pair or truncated response for {(a, b)}")
    return int(match[0])


def build_ks(raw):
    multiplicities = {(x["h11"], x["h21"]): x for x in read("ks_multiplicities.json")}
    pairs = parse_ks(raw) if raw is not None else [
        (a, b, 2 * (a - b)) for a, b in sorted(multiplicities)
    ]
    if set(multiplicities) != {(a, b) for a, b, _ in pairs}:
        raise ValueError("Multiplicity coverage differs from Hodge selection")
    candidate = read("database_witness.json")
    a, b = candidate["hodge"]
    chi = 2 * (a - b)
    max_o7_euler = 6 * candidate["minimum_op_charge_cover"]
    total_c2_floor = sum(min(x, 0) for x in candidate["toric_c2"])
    chi_hat_upper = chi + 2 * (max_o7_euler - total_c2_floor)
    # Distinct smooth O7 components are disjoint; their cubes sum.
    high_o7_cube = sum(e - c for e, c in candidate["high_charge_o7_euler_c2"])
    actual_high_chi_hat = chi + 2 * high_o7_cube
    grade = "PASS" if (a, b) in multiplicities and a >= 3 and chi_hat_upper <= -550 else "OPEN"
    return {
        "hodge_url": KS_URL, "hodge_sha256": KS_HASH,
        "catalogue_hodge_pairs": 30108,
        "filters": {"min_h11": 2, "min_h21_minus_h11": 275},
        "hodge_pairs": len(pairs),
        "reflexive_polytopes": sum(x["count"] for x in multiplicities.values()),
        "h11_range": [min(a for a, _, _ in pairs), max(a for a, _, _ in pairs)],
        "negative_chi_range": [min(c for _, _, c in pairs), max(c for _, _, c in pairs)],
        "pairs_at_two_dP5_exact_threshold_raw": sum(-c >= 1101 for _, _, c in pairs),
        "pairs_at_one_dP5_exact_threshold_raw": sum(-c >= 551 for _, _, c in pairs),
        "source_multiplicity_url_template": CGI_URL,
        "witness_hodge": [a, b], "witness_chi": chi,
        "witness_chi_hat_max_at_min_op_charge": chi_hat_upper,
        "high_tadpole_reflection_chi_hat": actual_high_chi_hat,
        "witness_scope": candidate["scope"],
        "chiral_and_diagonal_witness_count_in_reviewed_literature": 0,
        "database_grade": grade,
    }


def formula():
    by_n = [{"n": n, "kappa": 9 - n, "surface_euler": n + 3,
             "one_cycle_threshold": chi_threshold([9 - n])} for n in range(9)]
    return {
        "tau_string": "g_s tau_E",
        "xi": "-chi_hat zeta(3) / (2 (2 pi)^3)",
        "d": "sqrt(2/kappa)/3",
        "leading_stationarity": "sum_i d_i (g_s tau_i)^(3/2) = xi/2",
        "symmetric_first_correction": "g_s/(3a)",
        "curvature_action": "-chi(S)/24 in string four-volume units",
        "primitive_flux_action": "-integral(F wedge F)/2 >= 0 in string four-volume units",
        "model_I": {
            "tau_hat": symmetric_tau(-56, [4, 4]),
            "tau_bare": symmetric_tau(-96, [4, 4]),
            "threshold": chi_threshold([4, 4]),
            "curvature_crossing_abs_chi": chi_threshold([4, 4], F(1, 3)),
            "enlarged_control_tau": symmetric_tau(-2000, [4, 4]),
        },
        "identical_single_cycles": by_n,
    }


def make_handoff(screen, ks, control):
    eligible = [row for row in screen if row["eligible"]]
    t1 = Counter(row["T1"] for row in eligible)
    rho = F(7, 29 * 112)
    r_needed = F("0.4755070804")
    return {
        "track": "23G", "core_link": 3, "criterion": "C1", "decision_owner": "user (Gate ii)",
        "verdict": family_verdict(screen, ks["database_grade"]),
        "literature_rows": len(screen),
        "eligible_rows": len(eligible),
        "eligible_T1": {grade: t1[grade] for grade in ("PASS", "FAIL", "OPEN")},
        "joint_T1_T3_pass_rows": [r["id"] for r in eligible if r["T1"] == r["T3"] == "PASS"],
        "stretch_pass_rows": [r["id"] for r in eligible if r["T1"] == "PASS"],
        "model_I": control["model_I"],
        "ks": {key: ks[key] for key in ("hodge_pairs", "reflexive_polytopes", "witness_hodge",
             "witness_chi_hat_max_at_min_op_charge", "high_tadpole_reflection_chi_hat",
             "database_grade")},
        "D3": {"rho_reference_cover": float(rho), "r1_reference_needed": float(r_needed),
               "covering_Q_needed_at_reference_efficiency": float(r_needed / rho),
               "min_op_phase_local_cover_gross_upper": 24,
               "min_op_phase_r1_upper_if_local_and_reference_efficiency": float(24 * rho),
               "CY_abs_chi_div_24_proxy_range": [
                   -ks["negative_chi_range"][1] / 24, -ks["negative_chi_range"][0] / 24],
               "high_charge_phase_reported_cover_gross": 6664},
        "next_step": "Get the published low-O-plane-charge (11,491) phase ID, then check its divisor diagonality and compatible E3 and D7 charges on that phase.",
        "severity_tally": SEVERITIES, "remote_usd": 0, "pushed": False, "pull_request": False,
    }


def lean_source(screen):
    lines = ["import Init", "", "/- Exact numerator/denominator cross-products, generated from the rational endpoints. -/"]
    names = []

    def add(name, proposition):
        names.append(name)
        lines.append(f"theorem {name} : {proposition} := by decide")

    def compare(name, direction, q, k, n, target):
        lower, upper = cube_bounds(F(q), k, n)
        endpoint = lower if direction == "above" else upper
        target = F(target)**3
        left, right = (target, endpoint) if direction == "above" else (endpoint, target)
        add(name, f"({left.numerator * right.denominator} : Nat) < "
                  f"{right.numerator * left.denominator}")

    for n in range(9):
        k = 9 - n
        t = chi_threshold([k])
        q = int(t)
        compare(f"threshold_dp{n}_above_{q}", "below", q, k, 1, 2)
        compare(f"threshold_dp{n}_below_{q+1}", "above", q + 1, k, 1, 2)
    compare("pair_threshold_above_1100", "below", 1100, 4, 2, 2)
    compare("pair_threshold_below_1101", "above", 1101, 4, 2, 2)
    compare("enlarged_control_passes", "above", 2000, 4, 2, 2)
    for i, row in enumerate(screen):
        if row["T1"] == "OPEN":
            continue
        chi = F(row["chi_hat"])
        if chi >= 0:
            add(f"row{i}_nonnegative_chi", f"(0 : Int) ≤ {chi.numerator}")
            continue
        kappa = row["kappa"]
        for key, label, target in (
            ("T1", "stretch", 2), ("T2", "curvature", F(row["surface_euler"][0], 24))
        ):
            grade = row[key]
            if grade != "OPEN":
                direction = "above" if grade == "PASS" else "below"
                compare(f"row{i}_{label}_{grade.lower()}", direction, chi, kappa[0],
                        len(kappa), target)
    lines.extend(["", *(f"#print axioms {name}" for name in names), ""])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--hodge-archive", type=Path)
    parser.add_argument("--fetch-hodge", action="store_true")
    parser.add_argument("--check-cgi", type=Path, help="directory holding ks_h11_h21/response.html")
    parser.add_argument("--fetch-cgi", action="store_true", help="verify all 112 live pair counts")
    args = parser.parse_args()
    raw = None
    if args.hodge_archive:
        raw = args.hodge_archive.read_bytes()
    elif args.fetch_hodge:
        with urlopen(KS_URL, timeout=30) as response:
            raw = response.read()
    if args.check_cgi:
        for row in read("ks_multiplicities.json"):
            a, b = row["h11"], row["h21"]
            data = (args.check_cgi / f"ks_{a}_{b}" / "response.html").read_bytes()
            assert sha256(data).hexdigest() == row["sha256"]
            assert cgi_count(data, a, b) == row["count"]
    if args.fetch_cgi:
        for row in read("ks_multiplicities.json"):
            a, b = row["h11"], row["h21"]
            with urlopen(CGI_URL.format(a, b), timeout=20) as response:
                selection = response.read()
            if cgi_count(selection, a, b) != row["count"]:
                raise ValueError(f"Service count differs at {(a, b)}")
            sleep(0.2)
    screen, ks, control = build_screen(), build_ks(raw), formula()
    handoff = make_handoff(screen, ks, control)
    for name, data in (("screen.json", screen), ("ks_count.json", ks),
                       ("control_formula.json", control), ("wave24_handoff.json", handoff)):
        write(name, data)
    (HERE / "Threshold.lean").write_text(lean_source(screen))
    print(handoff["verdict"])


if __name__ == "__main__":
    main()
