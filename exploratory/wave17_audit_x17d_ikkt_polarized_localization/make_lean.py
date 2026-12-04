"""Generate X17DAudit.lean (pure Init) from this audit's exact residue ledgers, so no sector rational is
hand-transcribed.  Reads results/residues.json (N = 2, 3, 4) and results/residues_high.json (N = 5, 6).
The N = 6 theorem is emitted only if the capped N = 6 run completed.
"""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load_json(path):
    with open(path) as fh:
        return json.load(fh)


def pair(s):
    a, b = s.split("/")
    return f"({a}, {b})"


HEADER = r'''import Init

/-!
X17D audit, exact bookkeeping only.  Scope: (i) the within-block constants h(a) of Eq. (3.62) from their
product formula; (ii) partition counts p(N); (iii) the divisor targets sum_{d|N} 1/d^2 of Eq. (2.4);
(iv) the audit's exact sector rationals (generated from results/*.json) sum to those targets for
N = 2..5 (and 6 when present); (v) the Eq. (4.53) constants for the (1,2) pair; (vi) the exact
cross-engine identity between Track 17D's M1-mutated (1,1,1) residue and the audit's (2,2,2) residue.
The contour/residue operator, the real-Omega integrals and every physical statement are OUTSIDE scope:
the sector rationals are inputs here.
-/

namespace X17DAudit

/-- rationals as (numerator : Int, denominator : Nat) -/
abbrev Q := Int × Nat

def qadd (a b : Q) : Q := (a.1 * (b.2 : Int) + b.1 * (a.2 : Int), a.2 * b.2)
def qmul (a b : Q) : Q := (a.1 * b.1, a.2 * b.2)
def qeq (a b : Q) : Bool := a.1 * (b.2 : Int) == b.1 * (a.2 : Int)
def qsum (l : List Q) : Q := l.foldl qadd (0, 1)

/-- h(a) = (1/a) prod_{J=1}^{a-1} ((3J+2)/(3J+1))^3 -/
def hBlock (a : Nat) : Q :=
  (List.range (a - 1)).foldl (fun c j => qmul c (((3 * (j + 1) + 2) ^ 3 : Nat), (3 * (j + 1) + 1) ^ 3)) (1, a)

/-- partitions of n with parts at most m; structural recursion on fuel (n + m steps suffice) -/
def pc : Nat → Nat → Nat → Nat
  | 0, n, _ => if n == 0 then 1 else 0
  | fuel + 1, n, m =>
    if n == 0 then 1 else if m == 0 then 0 else
      (if m ≤ n then pc fuel (n - m) m else 0) + pc fuel n (m - 1)

def pcount (n : Nat) : Nat := pc (2 * n) n n

def divisorTarget (n : Nat) : Q :=
  qsum (((List.range n).map (· + 1)).filter (fun d => n % d == 0) |>.map fun d => ((1 : Int), d * d))

theorem h_values :
    qeq (hBlock 2) (125, 128) ∧ qeq (hBlock 3) (1000, 1029) ∧ qeq (hBlock 4) (1331, 1372) ∧
    qeq (hBlock 5) (10648, 10985) ∧ qeq (hBlock 6) (6539203, 6749184) := by decide

theorem partition_counts :
    (pcount 2, pcount 3, pcount 4, pcount 5, pcount 6) = (2, 3, 5, 7, 11) := by decide

theorem divisor_targets :
    qeq (divisorTarget 2) (5, 4) ∧ qeq (divisorTarget 3) (10, 9) ∧ qeq (divisorTarget 4) (21, 16) ∧
    qeq (divisorTarget 5) (26, 25) ∧ qeq (divisorTarget 6) (25, 18) := by decide

/-- Eq. (4.53): for the (1,2) pair the only spin is J = 1/2; with denominators 4 the squared shifts
(3J+2)^2, (3J)^2, (3J+1)^2, (3J+3)^2 are 49/4, 9/4, 25/4, 81/4.  The printed 49/3 is not 49/4, and the
printed pole 9i/4 has square 81/16, not the denominator's 81/4 (pole 9i/2). -/
theorem eq_4_53_constants :
    ((7 : Nat) ^ 2, (3 : Nat) ^ 2, (5 : Nat) ^ 2, (9 : Nat) ^ 2) = (49, 9, 25, 81) ∧
    qeq (49, 3) (49, 4) = false ∧ qeq (qmul (9, 4) (9, 4)) (81, 4) = false ∧
    qeq (qmul (9, 2) (9, 2)) (81, 4) = true := by decide

/-- Track 17D's residue engine with the J-range mutation M1 returns, for (1,1,1), exactly the audit's
independent (2,2,2) value times (128/125)^3: the mutation turns every (1,1) pair factor into the
(2,2) pair factor, so the two independent engines agree on a third integrand. -/
theorem cross_engine_M1 :
    qeq (qmul (3576709417135729758959, 27584953261866000000000) (qmul (hBlock 2) (qmul (hBlock 2) (hBlock 2))))
        (3576709417135729758959, 29619118030350748483584) := by decide
'''


def main():
    low = load_json(os.path.join(HERE, "results", "residues.json"))["default"]
    high = load_json(os.path.join(HERE, "results", "residues_high.json"))
    body = []
    names = ["h_values", "partition_counts", "divisor_targets", "eq_4_53_constants", "cross_engine_M1"]
    sets = {str(n): low[str(n)]["sectors"] for n in (2, 3, 4)}
    sets["5"] = {k: v["z"] for k, v in high["N5"]["sectors"].items()}
    if high["N6"].get("complete"):
        sets["6"] = {k: v["z"] for k, v in high["N6"]["sectors"].items()}
    for n, secs in sets.items():
        items = ",\n      ".join(f"{pair(v)} /- {k} -/" for k, v in secs.items())
        body.append(f"theorem sum{n} :\n    qeq (qsum [\n      {items}]) (divisorTarget {n}) := by decide\n")
        names.append(f"sum{n}")
    tail = "\n".join(f"#print axioms {nm}" for nm in names) + "\n\nend X17DAudit\n"
    with open(os.path.join(HERE, "X17DAudit.lean"), "w") as fh:
        fh.write(HEADER + "\n" + "\n".join(body) + "\n" + tail)
    print("theorems:", names)


if __name__ == "__main__":
    main()
