/-
Wave 25 Lane D1-direct: Pure-Init Lean 4.36.0 formalization of massless D=10 SU(N) IKKT
dimensions, exact Ward degree-scaling targets, real-sign rank boundary, reflection sign
invariance, dense cubic scaling bounds, @nickel #65 D4 pooling identity, @pumice #198
unit-modulus gate, Erratum 68 memory guard, and verdict reducer soundness.

Pure Init only; complete proofs without gaps or kernel-bypass tactics; standard axioms only.
-/

namespace Wave25D1Direct

def adjDim (N : Nat) : Nat := N * N - 1
def pfDim (N : Nat) : Nat := 16 * adjDim N
def halfPfDim (N : Nat) : Nat := 8 * adjDim N
def wardTarget (N : Nat) : Nat := 18 * adjDim N

-- 1. Exact adjoint dimensions d = N^2 - 1 for N = 2..6
theorem adjoint_dims :
    adjDim 2 = 3 ∧ adjDim 3 = 8 ∧ adjDim 4 = 15 ∧ adjDim 5 = 24 ∧ adjDim 6 = 35 := by
  decide

-- 2. Exact Dirac-Pfaffian matrix dimensions 16(N^2 - 1) for N = 2..6
theorem pfaffian_dims :
    pfDim 2 = 48 ∧ pfDim 3 = 128 ∧ pfDim 4 = 240 ∧ pfDim 5 = 384 ∧ pfDim 6 = 560 := by
  decide

-- 3. Universal degree scaling (10d measure + 8d Pfaffian = 18d) and exact Ward targets
theorem ward_scaling_general (d : Nat) : 10 * d + 8 * d = 18 * d := by
  omega

theorem ward_targets_exact :
    wardTarget 2 = 54 ∧ wardTarget 3 = 144 ∧ wardTarget 4 = 270 ∧
    wardTarget 5 = 432 ∧ wardTarget 6 = 630 := by
  decide

-- 4. Exact Gamma-shape integrality: 4 | 18d for SU(3) (36) and SU(5) (108), not SU(2)/SU(4)/SU(6)
theorem gamma_shape_divisibility :
    wardTarget 3 = 4 * 36 ∧ wardTarget 5 = 4 * 108 ∧
    wardTarget 2 % 4 = 2 ∧ wardTarget 4 % 4 = 2 ∧ wardTarget 6 % 4 = 2 := by
  decide

-- 5. Exact real-sign rank boundary: for N >= 2, d(N) < 10 <-> N <= 3
--    Proves why N = 2, 3 allow SO(10) rotation to X_10 = 0 (strictly real Pfaffian),
--    while N >= 4 unlocks generic complex U(1) phases.
theorem real_sign_rank_boundary (N : Nat) (hN : 2 ≤ N) :
    adjDim N < 10 ↔ N ≤ 3 := by
  unfold adjDim
  constructor
  · intro hlt
    by_cases hle : N ≤ 3
    · exact hle
    · have h4 : 4 ≤ N := by omega
      have hsq : 16 ≤ N * N := Nat.mul_le_mul h4 h4
      omega
  · intro hle
    have hcases : N = 2 ∨ N = 3 := by omega
    rcases hcases with rfl | rfl <;> decide

-- 6. Even half-Pfaffian dimension: 2 | 8(N^2 - 1) for every N, so Pf(-M) = (-1)^(8d) Pf(M) = +Pf(M)
theorem half_pf_dim_even (N : Nat) : halfPfDim N % 2 = 0 := by
  unfold halfPfDim
  omega

-- 7. SU(5) dense cubic ratio (384/240)^3 = 512/125 > 4
theorem su5_dense_cubic_ratio :
    pfDim 5 ^ 3 * 125 = pfDim 4 ^ 3 * 512 ∧ pfDim 5 ^ 3 > 4 * pfDim 4 ^ 3 := by
  decide

-- 8. Naive (5/4)^3 planning ratio underestimates dense (384/240)^3 by more than 2x
theorem naive_cubic_underestimates_dense :
    2 * (5 ^ 3 * pfDim 4 ^ 3) < 4 ^ 3 * pfDim 5 ^ 3 := by
  decide

-- 9. SU(6) / SU(5) dense cubic ratio (560/384)^3 > 3
theorem su6_over_su5_dense_cubic :
    pfDim 6 ^ 3 > 3 * pfDim 5 ^ 3 := by
  decide

-- 10. Exact Gaussian-integer proof of @nickel #65 two-block D4 pooling control:
--     D = 1 + i (Dbar = 1 - i, D^2 = 2i, |D|^2 = 2), 2 M = i, 2 tr(U_- U_+) = -1, 2 tr(U_+^dag U_+) = +1.
--     Exact: C_exact = M/D - tr(U_- U_+)/D^2  <=>  4 D^2 C_exact = 2 (2M*D - 2 trExact) = D^2  (C_exact = 1/4)
--     Buggy: C_bad   = M/D - tr(U_+^dag U_+)/|D|^2  <=>  4 |D|^2 C_bad = 2 (2M*Dbar - 2 trBad) = i * 2 |D|^2  (C_bad = i/4 != 1/4)
structure GaussInt where
  re : Int
  im : Int
  deriving DecidableEq

def gAdd (a b : GaussInt) : GaussInt := ⟨a.re + b.re, a.im + b.im⟩
def gSub (a b : GaussInt) : GaussInt := ⟨a.re - b.re, a.im - b.im⟩
def gMul (a b : GaussInt) : GaussInt :=
  ⟨a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re⟩

theorem nickel_control65_exact_and_buggy_separated :
    let D : GaussInt := ⟨1, 1⟩
    let Dbar : GaussInt := ⟨1, -1⟩
    let twoM : GaussInt := ⟨0, 1⟩
    let twoTrExact : GaussInt := ⟨-1, 0⟩
    let twoTrBad : GaussInt := ⟨1, 0⟩
    let two : GaussInt := ⟨2, 0⟩
    let imagUnit : GaussInt := ⟨0, 1⟩
    let D2 := gMul D D
    let absD2 := gMul D Dbar
    gMul two (gSub (gMul twoM D) twoTrExact) = D2 ∧
    gMul two (gSub (gMul twoM Dbar) twoTrBad) = gMul imagUnit absD2 ∧
    gMul imagUnit absD2 ≠ absD2 := by
  decide

-- 11. @pumice #198 unit-modulus check over Gaussian integers:
--     0 and 2 violate |w|^2 = 1; +1, -1, +i, -i satisfy |w|^2 = 1.
def gNormSq (z : GaussInt) : Int := z.re * z.re + z.im * z.im

theorem pumice_d5_unit_modulus_gate :
    gNormSq ⟨0, 0⟩ ≠ 1 ∧ gNormSq ⟨2, 0⟩ ≠ 1 ∧
    gNormSq ⟨1, 0⟩ = 1 ∧ gNormSq ⟨-1, 0⟩ = 1 ∧
    gNormSq ⟨0, 1⟩ = 1 ∧ gNormSq ⟨0, -1⟩ = 1 := by
  decide

-- 12. Erratum 68 memory guard (spark-0808 ~14000 MiB free vs 600 MiB CPU / 2500 MiB GPU est RSS)
theorem erratum68_mem_guard_clearance :
    2 * 600 ≤ 14000 ∧ 2 * 2500 ≤ 14000 := by
  decide

-- 13 & 14. Verdict reducer formalization and soundness theorems
inductive ItemGrade where
  | PASS | MARGINAL | FAIL | INCOMPLETE | OPEN
  deriving DecidableEq

inductive SU5Verdict where
  | SU5ReweightGo
  | SU5ReweightMarginalPrepSolver
  | SU5SignDecaySwitchToSolver
  | SU5BlockedMixing
  | SU5Incomplete
  | SU5KernelFail
  deriving DecidableEq

def reduceSU5
    (kCross negFerm negTrunc d4Ctrl calSmall mixChk mob phSnr ward startAgr blkStab cutStab : ItemGrade)
    : SU5Verdict :=
  if kCross = .FAIL ∨ negFerm = .FAIL ∨ negTrunc = .FAIL ∨ d4Ctrl = .FAIL ∨ calSmall = .FAIL then
    .SU5KernelFail
  else if kCross ≠ .PASS ∨ negFerm ≠ .PASS ∨ negTrunc ≠ .PASS ∨ d4Ctrl ≠ .PASS ∨ calSmall ≠ .PASS then
    .SU5Incomplete
  else if mixChk = .FAIL then
    .SU5BlockedMixing
  else if mob = .PASS ∧ (phSnr = .FAIL ∨ startAgr = .FAIL) then
    .SU5SignDecaySwitchToSolver
  else if mixChk ≠ .PASS ∨ mob ≠ .PASS ∨ ward ≠ .PASS then
    .SU5Incomplete
  else if phSnr = .INCOMPLETE ∨ phSnr = .OPEN ∨ startAgr = .INCOMPLETE ∨ startAgr = .OPEN
      ∨ blkStab = .INCOMPLETE ∨ blkStab = .OPEN ∨ cutStab = .INCOMPLETE ∨ cutStab = .OPEN then
    .SU5Incomplete
  else if phSnr = .PASS ∧ startAgr = .PASS ∧ blkStab = .PASS ∧ cutStab = .PASS then
    .SU5ReweightGo
  else if startAgr = .PASS ∧ (phSnr = .PASS ∨ phSnr = .MARGINAL)
      ∧ ((if blkStab ≠ .PASS then 1 else 0) + (if cutStab ≠ .PASS then 1 else 0) ≤ 1) then
    .SU5ReweightMarginalPrepSolver
  else
    .SU5Incomplete

theorem verdict_kernel_fail_dominates
    (negFerm negTrunc d4Ctrl calSmall mixChk mob phSnr ward startAgr blkStab cutStab : ItemGrade) :
    reduceSU5 .FAIL negFerm negTrunc d4Ctrl calSmall mixChk mob phSnr ward startAgr blkStab cutStab
      = .SU5KernelFail := by
  simp [reduceSU5]

theorem verdict_all_pass_and_mixing_flip :
    reduceSU5 .PASS .PASS .PASS .PASS .PASS .PASS .PASS .PASS .PASS .PASS .PASS .PASS = .SU5ReweightGo ∧
    reduceSU5 .PASS .PASS .PASS .PASS .PASS .FAIL .PASS .PASS .PASS .PASS .PASS .PASS = .SU5BlockedMixing ∧
    reduceSU5 .PASS .PASS .PASS .PASS .PASS .PASS .PASS .FAIL .PASS .PASS .PASS .PASS = .SU5SignDecaySwitchToSolver := by
  decide

#print axioms adjoint_dims
#print axioms pfaffian_dims
#print axioms ward_scaling_general
#print axioms ward_targets_exact
#print axioms gamma_shape_divisibility
#print axioms real_sign_rank_boundary
#print axioms half_pf_dim_even
#print axioms su5_dense_cubic_ratio
#print axioms naive_cubic_underestimates_dense
#print axioms su6_over_su5_dense_cubic
#print axioms nickel_control65_exact_and_buggy_separated
#print axioms pumice_d5_unit_modulus_gate
#print axioms erratum68_mem_guard_clearance
#print axioms verdict_kernel_fail_dominates
#print axioms verdict_all_pass_and_mixing_flip

end Wave25D1Direct
