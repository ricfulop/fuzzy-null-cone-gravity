import Init

set_option warningAsError true

/-!
Wave 15 Track 15A audit: character arithmetic of the (3,4,4) five-sector under both twist rules.

This file is arithmetic only.  The sign of the twist is settled outside Lean, by the exact
equivariant computation in probe_cohomology.py (one convention end to end); this file records
what each rule implies, so neither rule can be silently swapped.

Convention: a character n means multiplication by exp(i pi n / 6); duals negate characters;
tensor and wedge products add them.  The raw kernel of the 18 -> 21 map for wedge^2 V_u* is
{10, 11} (BCDD Sec. 4.4, recomputed exactly in probe_cohomology.py).
-/

namespace Wave15Gate4Audit

def shift (s : Nat) (cs : List Nat) : List Nat := cs.map fun n => (s + n) % 12

def invariants (w : Nat) (cs : List Nat) : Nat := (shift w cs |>.filter (· == 0)).length

def n1 : Nat := 3
def n2 : Nat := 4
def k : Nat := 4
def ntilde : Nat := (7 * (n1 + n2)) % 12
def rawKernel : List Nat := [10, 11]

/-- det V_u carries n1 + n2 (12-cycle sign 6 plus the Euler-character sum 6, see report);
    V = V_u (x) chi_ntilde is then an SU(5) bundle. -/
theorem su5_twist : (n1 + n2 + 5 * ntilde) % 12 = 0 := by decide

/-- wedge^2 V* = wedge^2 V_u* (x) chi_(-2 ntilde); -2 ntilde = 10 (mod 12) here. -/
def minusTwist : Nat := (12 - (2 * ntilde) % 12) % 12
def plusTwist : Nat := (2 * ntilde) % 12

theorem twists : ntilde = 1 ∧ minusTwist = 10 ∧ plusTwist = 2 := by decide

def wedgeMinus : List Nat := shift minusTwist rawKernel
def wedgePlus : List Nat := shift plusTwist rawKernel

/-- Doublet Wilson charge 3k, triplet 10k (Gate 4 / BCDD Table 1 normalisation). -/
theorem plus_rule_counts :
    wedgePlus = [0, 1] ∧ invariants (3 * k) wedgePlus = 1 ∧ invariants (10 * k) wedgePlus = 0 := by
  decide

theorem minus_rule_counts :
    wedgeMinus = [8, 9] ∧ invariants (3 * k) wedgeMinus = 0 ∧ invariants (10 * k) wedgeMinus = 1 := by
  decide

/-- The two rules give different visible spectra at k = 4: the sign is physical. -/
theorem rules_disagree : invariants (3 * k) wedgePlus ≠ invariants (3 * k) wedgeMinus := by decide

def splitKs (cs : List Nat) : List Nat :=
  (List.range 12).filter fun kk => invariants (3 * kk) cs == 1 && invariants (10 * kk) cs == 0

/-- Wilson-line choices with one doublet pair and no triplet pair from this kernel alone.
    The plus rule puts k = 4 among them; the minus rule moves them to k = 1, 5, 9, where the
    rest of the spectrum fails (no Table 3 model under the minus rule, probe_cohomology.py). -/
theorem split_ks : splitKs wedgePlus = [4, 8] ∧ splitKs wedgeMinus = [1, 5, 9] := by decide

end Wave15Gate4Audit

#print axioms Wave15Gate4Audit.su5_twist
#print axioms Wave15Gate4Audit.twists
#print axioms Wave15Gate4Audit.plus_rule_counts
#print axioms Wave15Gate4Audit.minus_rule_counts
#print axioms Wave15Gate4Audit.rules_disagree
#print axioms Wave15Gate4Audit.split_ks
