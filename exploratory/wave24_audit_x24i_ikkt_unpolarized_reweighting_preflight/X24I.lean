import Init

/-! X24I audit arithmetic (pure Init, Lean 4.36.0).

Covers exactly: the adjoint dimension d = N^2 - 1; the Weyl fermion matrix size 16 d and the
Pfaffian degree 8 d; the radial scaling count 10 d (Jacobian) + 8 d (Pfaffian modulus) = 18 d and
the Ward targets 4 <S_B> = 54 / 144 / 270 at N = 2 / 3 / 4; Gram-rank caps min(10, d); 24I's
projection exponent 12/5 = (16 - 4)/(9 - 4); integer brackets on the cubic matrix-cost ratios
(16 d_N / 16 d_4)^3 at N = 5, 6, 8, 12; and the audit stage caps. The observed CPU ledger is
checked in X24IBudget.lean, generated from results/cpu_ledger.jsonl by lean_verify.py.

Not covered: any statistical estimate, the Ward identity's analytic derivation (only its degree
count), the Pfaffian phase, or any physics claim. -/

def adjDim (n : Nat) : Nat := n * n - 1
def weylSize (n : Nat) : Nat := 16 * adjDim n
def pfDegree (n : Nat) : Nat := 8 * adjDim n
def wardTarget (n : Nat) : Nat := 18 * adjDim n
def rankCap (n : Nat) : Nat := min 10 (adjDim n)

theorem adj_dims : adjDim 2 = 3 ∧ adjDim 3 = 8 ∧ adjDim 4 = 15 ∧ adjDim 5 = 24 ∧
    adjDim 6 = 35 ∧ adjDim 8 = 63 ∧ adjDim 12 = 143 := by decide

theorem weyl_sizes : weylSize 2 = 48 ∧ weylSize 3 = 128 ∧ weylSize 4 = 240 ∧
    weylSize 5 = 384 ∧ weylSize 6 = 560 ∧ weylSize 8 = 1008 := by decide

theorem pf_degree_half (n : Nat) : weylSize n = 2 * pfDegree n := by
  unfold weylSize pfDegree
  omega

theorem radial_degree (n : Nat) : 10 * adjDim n + pfDegree n = wardTarget n := by
  unfold pfDegree wardTarget
  omega

theorem ward_targets : wardTarget 2 = 54 ∧ wardTarget 3 = 144 ∧ wardTarget 4 = 270 := by decide

theorem rank_caps : rankCap 2 = 3 ∧ rankCap 3 = 8 ∧ rankCap 4 = 10 ∧ rankCap 5 = 10 := by decide

theorem rank_cap_le (n r : Nat) (h10 : r ≤ 10) (hd : r ≤ adjDim n) : r ≤ rankCap n :=
  Nat.le_min.mpr ⟨h10, hd⟩

-- 24I projection: log m = -a (N^2 - 4) through m(2) = 1 gives m4 = m3^(12/5).
theorem projection_exponent : (4 * 4 - 4) * 5 = (3 * 3 - 4) * 12 := by decide

-- Cubic dense-LU cost ratio (d_N / d_4)^3 bracketed by integers: 4 < SU(5) < 5, 12 < SU(6) < 13,
-- 74 < SU(8) < 75, 866 < SU(12) < 867.
theorem cost_ratio_su5 : 4 * 15 ^ 3 < 24 ^ 3 ∧ 24 ^ 3 < 5 * 15 ^ 3 := by decide
theorem cost_ratio_su6 : 12 * 15 ^ 3 < 35 ^ 3 ∧ 35 ^ 3 < 13 * 15 ^ 3 := by decide
theorem cost_ratio_su8 : 74 * 15 ^ 3 < 63 ^ 3 ∧ 63 ^ 3 < 75 * 15 ^ 3 := by decide
theorem cost_ratio_su12 : 866 * 15 ^ 3 < 143 ^ 3 ∧ 143 ^ 3 < 867 * 15 ^ 3 := by decide

-- Audit stage caps (CPU seconds): kernel 1800, SU(3) 3600, SU(4) 7200, analysis remainder.
def stageCaps : List Nat := [1800, 3600, 7200]
theorem stage_caps_leave_analysis : stageCaps.foldl (· + ·) 0 + 1800 = 14400 := by decide
theorem chunk_under_30_min : 1500 < 30 * 60 ∧ 700 < 30 * 60 := by decide

#print axioms adj_dims
#print axioms weyl_sizes
#print axioms pf_degree_half
#print axioms radial_degree
#print axioms ward_targets
#print axioms rank_caps
#print axioms rank_cap_le
#print axioms projection_exponent
#print axioms cost_ratio_su5
#print axioms cost_ratio_su6
#print axioms cost_ratio_su8
#print axioms cost_ratio_su12
#print axioms stage_caps_leave_analysis
#print axioms chunk_under_30_min
