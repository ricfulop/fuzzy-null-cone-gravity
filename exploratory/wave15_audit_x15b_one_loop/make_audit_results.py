"""Merge results/*.json into audit_results.json with the verdict table (strict JSON)."""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

VERDICTS = [
    ("P1", "Born eigenvalues h0_J = -2 H_J and h4_(n+4) = -H_n - H_(n+8) + (-1)^n B(8, n+1)", "VERIFIED_PASS",
     "probe1_cut.py: exact rationals for J <= 40 in both channels"),
    ("P1", "Cut-matched interference: Im L_x = -pi on the physical rim; upper-rim Im = lam x [ln(x/E^2) P + H_x[P]]",
     "VERIFIED_PASS", "probe1_cut.py: max rel err 1.0e-13 (s rim), 1.4e-13 (u rim)"),
    ("P1", "Endpoint scheme agrees with the BKZ App. F one-loop GR amplitude", "VERIFIED_PASS",
     "probe1_cut.py: projected s/u discontinuities = (lam x)^2 (L + h_J)^2 / {2, 4} to <= 3.9e-6, sign +1"),
    ("P1", "g0 insertion induces H_7 s; induced directions leave the symmetric 4-basis", "VERIFIED_PASS",
     "probe1_cut.py, test_g0_running_direction_is_H7_s"),
    ("P1/P3", "9-direction general contact basis", "VERIFIED_PASS",
     "probe3_farkas.py general: q0 = 1e-4 phase-I infeasible, q0 = 4e-4 exact witness at 4x and 8x"),
    ("P2", "15B 8x witnesses exact (R = 8, 10, q0 = 4e-4)", "VERIFIED_PASS",
     "probe2_witness.py: 38/46 equalities exact, sha256 match, cone checks exact"),
    ("P2", "Independent rebuild equals 15B assembled data", "VERIFIED_PASS",
     "probe2_witness.py: <= 7.5e-14 relative on every row family, 8x and 16x"),
    ("P2", "Own exact witnesses at q0 = 4e-4", "VERIFIED_PASS",
     "probe2_witness.py: R = 8, 10 at 8x and 16x; g0 from -21.8 to +4.5"),
    ("P3", "q0 = 1e-4 deficits 0.0444104 (R = 8) and 0.0347074 (R = 10) with the 1e-9 ball", "VERIFIED_PASS",
     "probe3_farkas.py deficits and sep15b: own LP and 15B separators reproduce 1x/4x/8x to 1e-9"),
    ("P3", "15B Wave15.lean", "MINOR",
     "compiles clean, non-vacuous, all D and Q; per-ray contractions and omitted rays trusted from Python"),
    ("P3", "Audit Lean certificate (diamond, complete spins, 1x, 5951 rays)", "VERIFIED_PASS",
     "lean/AuditX15B.lean: 0 warnings, clean axioms, four live mutants rejected"),
    ("P4", "15B claim: q0 = 1e-4 obstruction survives every diamond cutoff in [10, 500]/M", "CRITICAL",
     "probe5_spin.py diamond/bcrit: with complete spins it ends at b_D = 2.405/sqrt(q0) (240.5 < b* < 252.5)"),
    ("P4/P5", "Uncut q0 = 1e-4 exclusion", "MAJOR",
     "probe5_spin.py spin: spin-truncation artifact, gone for Jmax >= 130 (R = 8) and >= 150 (R = 10)"),
    ("P4", "Obstruction locus", "VERIFIED_PASS",
     "probe4_irmap.py: needs q0/E^2 <= 1.4 (E <= p_min) and b_D < 2.405/sqrt(q0); p_min halving leaves it"),
    ("P5", "J = 192 penalty 0.06238 and 15A's 0.0607", "VERIFIED_PASS",
     "probe5_spin.py j192: 0.0623809 cut-matched, 0.0606882 bare, mpmath 30-digit agreement 1e-15"),
    ("P5", "Uncut 16x Gate 2 rule (J <= 192) at q0 = 1e-4", "VERIFIED_PASS",
     "probe5_spin.py g16: exact witnesses (feasible)"),
    ("P6", "Partial-wave normalisation and perturbativity", "MINOR",
     "probe6_perturb.py: rows match quadrature to 3e-10; continuous max |a_J| 0.126 vs sampled 0.086; < 1/2"),
    ("P6", "g0 versus heterotic tree 2 zeta(3) + 1", "VERIFIED_PASS",
     "probe6_perturb.py membership: g0 = 3.404 feasible with both-channel screen 0.074; g0 not pinned"),
    ("P7", "Gauge line 1/alpha_4 = 4v/g_s^2 (15B)", "MAJOR",
     "probe7_gauge.py: stated conventions give v/g_s^2 (15C tree piece); 15B implies G_N = alpha' alpha/2"),
    ("P3", "Cap power x^-4 versus x^-3", "MINOR", "probe3_farkas.py cap3: deficit 0.04441 -> 0.04435"),
]

HEADLINE = dict(
    witness_grade="VALIDATED_IR_MATCHED_WITNESS",
    witness_scope="exact witnesses of the finite capped moment relaxation at q0 = 4e-4 = 4 E^2, E = p_min = 0.01",
    q0_1e4_obstruction_grade="NOT_PHYSICAL",
    q0_1e4_obstruction_detail=("converged in mass grid, cap power and smearing floor; not converged in spin support; "
                               "survives only under the Paper II diamond truncation with b_D < 2.405/sqrt(q0) "
                               "and q0/E^2 <= 1.4"),
    general_full_eft_no_go=False,
)


def main():
    res = {}
    for p in sorted((HERE / "results").glob("*.json")):
        res[p.stem] = json.loads(p.read_text())
    lean = json.loads((HERE / "lean" / "cert_data.json").read_text())
    res["lean_certificate"] = {k: v for k, v in lean.items() if k not in ("Y", "Cint", "B", "A", "cap")}
    out = dict(audit="Wave 15 Audit X15B", branch="research/wave15-audit-x15b-one-loop-2026-12-02",
               base_commit="35f67a9beda43ede9f3e26620517ffbb4a975e1b", remote_gpu_usd=0,
               headline=HEADLINE,
               verdicts=[dict(probe=a, item=b, grade=c, evidence=d) for a, b, c, d in VERDICTS],
               results=res)
    (HERE / "audit_results.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(len(VERDICTS), "verdicts;", len(res), "result blocks")


if __name__ == "__main__":
    main()
