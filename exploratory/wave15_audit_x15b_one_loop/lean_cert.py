"""Render the audit's own pure-Init Lean certificate (lean/AuditX15B.lean) from lean/cert_data.json.

The certificate is for the causal-diamond regulated (Paper II bootstrap truncation, b = 2J/sqrt(x)
<= b_D), complete-spin, capped B3 + reference relaxation at q0 = 1e-4, E = 0.01, R = 8, cut-matched,
1x masses. Every ray row is in the file; the kernel computes each contraction.

Mutants (for the live rejection tests) are small standalone files that reuse the generic core and
replace one ingredient with honestly recomputed data, so exactly one intended check fails:
  rhs_flip      source vector sign flipped           -> the certificate inequality is false
  ball_large    ball raised to 5e-3 (5e7 units)      -> the certificate inequality is false
  y_perturbed   one separator entry shifted by +1    -> contact annihilation is false
  cap_claim     one part's budget claimed 1 unit too small -> that part's budget theorem is false
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
CORE = HERE / "lean" / "Core.lean.txt"
DATA = HERE / "lean" / "cert_data.json"
PART = 300
N = 11


def lst(xs):
    return "[" + ", ".join(str(int(v)) for v in xs) + "]"


def dot(Y, v):
    return sum(a * b for a, b in zip(Y, v))


def budget(Y, e, rays):
    ay = sum(abs(v) for v in Y)
    tot = 0
    for a, cap in rays:
        m = dot(Y, a) - e * ay
        if m < 0:
            tot += cap * m
    return tot


def load():
    d = json.loads(DATA.read_text())
    Y = [int(v) for v in d["Y"]]
    B = [int(v) for v in d["B"]]
    C = [[int(v) for v in c] for c in d["Cint"]]
    rays = [([int(v) for v in a], int(c)) for a, c in zip(d["A"], d["cap"])]
    assert all(len(a) == N for a, _ in rays) and len(Y) == N and len(B) == N
    return d, Y, B, C, rays


def header(d):
    return (f"\n/-! ## Data: R = {d['R']}, q0 = {d['q0']}, E = {d['E']}, {d['mode']}, refinement {d['refinement']}x,"
            f" every J <= {d['jmax']} with 2J/sqrt(x) <= b_D = {d['b_D']} (Paper II diamond truncation),"
            f" {d['rays']} rays.\nRows rounded at S = {d['S_ROW']}, caps rounded up at Sc = {d['S_CAP']},"
            f" ball e = {d['ball_units']} units (1e-9 absolute + rounding). Data sha256 {d['sha256']}. -/\n\n")


def render(d, Y, B, C, rays, e, Sc):
    out = [CORE.read_text(), "set_option maxRecDepth 100000\n", header(d)]
    out.append(f"def Yv : Nat → Int := vec {lst(Y)}\n\n")
    out.append(f"def Bv : List Int := {lst(B)}\n\n")
    for k, c in enumerate(C):
        out.append(f"def C{k} : List Int := {lst(c)}\n\n")
    parts = [rays[i:i + PART] for i in range(0, len(rays), PART)]
    vals = []
    for k, p in enumerate(parts):
        body = ",\n  ".join(f"⟨{lst(a)}, {cap}⟩" for a, cap in p)
        out.append(f"def part{k} : List Ray := [\n  {body}]\n\n")
        v = budget(Y, e, p)
        vals.append(v)
        out.append(f"theorem part{k}_caps : capsOK part{k} = true := by decide\n\n")
        out.append(f"theorem part{k}_budget : budget {N} Yv {e} part{k} = {v} := by decide\n\n")
    chain = " ++ (".join(f"part{k}" for k in range(len(parts))) + ")" * (len(parts) - 1)
    out.append(f"def rays : List Ray := {chain}\n\n")
    total = sum(vals)
    names = ", ".join(f"part{k}_budget" for k in range(len(parts)))
    out.append(f"theorem rays_budget : budget {N} Yv {e} rays = {total} := by\n"
               f"  simp only [rays, budget_append, {names}]\n  decide\n\n")
    out.append(f"theorem certificate_inequality :\n    {Sc} * (dotN {N} Yv (vec Bv) + {e} * absN {N} Yv) < {total} := by\n"
               f"  decide\n\n")
    out.append("theorem contacts_annihilated :\n    dotN 11 Yv (vec C0) = 0 ∧ dotN 11 Yv (vec C1) = 0 ∧ "
               "dotN 11 Yv (vec C2) = 0 ∧ dotN 11 Yv (vec C3) = 0 := by\n  decide\n\n")
    out.append(f"""/-- No capped heavy spectrum with contacts reproduces the source: for every weight denominator
D >= 1, data refinement T >= 1, true rays and source within the ball, and integer contact
coefficients (any rational contact coefficients after clearing denominators into D and T). -/
theorem diamond_q1e4_no_capped_witness (D T : Int) (hD : 0 < D) (hT : 0 < T)
    (xs : List (Int × (Nat → Int))) (hrel : AllRel {N} D T {e} {Sc} rays xs) (Bt : Nat → Int)
    (hB : Pert {N} (T * {e}) Bt (fun r => T * vec Bv r)) (g0 g1 g2 g3 : Int)
    (heq : ∀ r, r < {N} →
      wsum xs r + (g0 * vec C0 r + g1 * vec C1 r + g2 * vec C2 r + g3 * vec C3 r) = D * Bt r) :
    False := by
  have hZ : dotN {N} Yv (fun r => g0 * vec C0 r + g1 * vec C1 r + g2 * vec C2 r + g3 * vec C3 r) = 0 := by
    rw [dotN_comb4]
    obtain ⟨h0, h1, h2, h3⟩ := contacts_annihilated
    rw [h0, h1, h2, h3]
    simp
  have hc := certificate_inequality
  rw [← rays_budget] at hc
  exact no_witness {N} Yv (vec Bv) {e} {Sc} rays (by decide) hc D T hD hT xs hrel Bt _ hB hZ heq

end AuditX15B

#print axioms AuditX15B.no_witness
#print axioms AuditX15B.diamond_q1e4_no_capped_witness
""")
    return "".join(out), dict(parts=len(parts), total=total)


def render_mutant(kind, d, Y, B, C, rays, e, Sc):
    """Small standalone file: generic core + only the mutated check."""
    out = [CORE.read_text(), "set_option maxRecDepth 100000\n\n"]
    total = budget(Y, e, rays)
    if kind == "rhs_flip":
        out.append(f"def Yv : Nat → Int := vec {lst(Y)}\n\ndef Bv : List Int := {lst([-v for v in B])}\n\n")
        out.append(f"theorem certificate_inequality :\n    {Sc} * (dotN {N} Yv (vec Bv) + {e} * absN {N} Yv) < {total}"
                   " := by\n  decide\n")
    elif kind == "ball_large":
        e2 = 5 * 10 ** 7
        t2 = budget(Y, e2, rays)
        out.append(f"def Yv : Nat → Int := vec {lst(Y)}\n\ndef Bv : List Int := {lst(B)}\n\n")
        out.append(f"theorem certificate_inequality :\n    {Sc} * (dotN {N} Yv (vec Bv) + {e2} * absN {N} Yv) < {t2}"
                   " := by\n  decide\n")
    elif kind == "y_perturbed":
        Y2 = list(Y)
        Y2[0] += 1
        out.append(f"def Yv : Nat → Int := vec {lst(Y2)}\n\n")
        for k, c in enumerate(C):
            out.append(f"def C{k} : List Int := {lst(c)}\n\n")
        out.append("theorem contacts_annihilated :\n    dotN 11 Yv (vec C0) = 0 ∧ dotN 11 Yv (vec C1) = 0 ∧ "
                   "dotN 11 Yv (vec C2) = 0 ∧ dotN 11 Yv (vec C3) = 0 := by\n  decide\n")
    elif kind == "cap_claim":
        ay = sum(abs(v) for v in Y)
        worst = min(range(len(rays)), key=lambda i: rays[i][1] * min(0, dot(Y, rays[i][0]) - e * ay))
        p = rays[(worst // PART) * PART:(worst // PART) * PART + PART]
        v = budget(Y, e, p)
        out.append(f"def Yv : Nat → Int := vec {lst(Y)}\n\n")
        body = ",\n  ".join(f"⟨{lst(a)}, {cap}⟩" for a, cap in p)
        out.append(f"def partW : List Ray := [\n  {body}]\n\n")
        out.append(f"theorem partW_budget : budget {N} Yv {e} partW = {v + 1} := by decide\n")
    else:
        raise ValueError(kind)
    out.append("\nend AuditX15B\n")
    return "".join(out)


def compile_file(path):
    res = subprocess.run([LEAN, str(path)], capture_output=True, text=True,
                         env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"})
    return res.returncode, res.stdout + res.stderr


def main():
    d, Y, B, C, rays = load()
    e, Sc = d["ball_units"], d["S_CAP"]
    text, info = render(d, Y, B, C, rays, e, Sc)
    (HERE / "lean" / "AuditX15B.lean").write_text(text)
    print(info)
    if "--mutants" in sys.argv:
        for kind in ("rhs_flip", "ball_large", "y_perturbed", "cap_claim"):
            (HERE / "lean" / f"Mutant_{kind}.lean").write_text(render_mutant(kind, d, Y, B, C, rays, e, Sc))


if __name__ == "__main__":
    main()
