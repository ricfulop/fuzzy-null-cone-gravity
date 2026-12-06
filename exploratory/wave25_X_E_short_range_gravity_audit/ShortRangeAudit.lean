/-
  Pure-Init Lean 4.36.0 formalization for Wave 25 Cross-Family Audit
  of Link 4 Short-Range Gravity Inverse Filter (X25-E-SRG).

  Pure Init formalization without placeholders or unverified tactics.
-/

namespace ShortRangeAudit

/-- 1. Fierz-Pauli static spin-2 trace-factor ratio (1 - 1/3)/(1 - 1/2) = 4/3
    and +-n degeneracy doubling gives 8/3 (cleared denominators). -/
theorem fierz_pauli_first_shell_alpha :
    2 * (2 * (3 - 1)) = 8 /\ 3 * (2 - 1) = 3 := by
  decide

/-- 2. Exact KK radial-force tail algebraic identity (cleared denominators):
    q*(1 - q) + x*q*(2 - q) = q*(1 + x)*(1 - q) + x*q for all Int x, q. -/
theorem kk_force_tail_identity (x q : Int) :
    q * (1 - q) + x * q * (2 - q) = q * (1 + x) * (1 - q) + x * q := by
  have lhs_exp : q * (1 - q) + x * q * (2 - q) =
      (q - q * q) + (x * q * 2 - x * q * q) := by
    rw [Int.mul_sub, Int.mul_one, Int.mul_sub]
  have rhs_exp : q * (1 + x) * (1 - q) + x * q =
      ((q - q * q) + (q * x - q * x * q)) + x * q := by
    rw [Int.mul_add, Int.mul_one, Int.add_mul]
    rw [Int.mul_sub, Int.mul_one, Int.mul_sub, Int.mul_one]
  rw [lhs_exp, rhs_exp]
  have hcomm : q * x = x * q := Int.mul_comm q x
  have h2 : x * q * 2 = x * q + x * q := by omega
  rw [hcomm, h2]
  omega

/-- 3. Exact positivity of the termwise force-ratio log-derivative numerator:
    for x > 0 and n >= 1, (1 + n*x)*(1 + x) > 1. -/
theorem force_tail_log_deriv_pos (n x : Nat) (hn : n >= 1) (hx : x >= 1) :
    (1 + n * x) * (1 + x) > 1 := by
  have hnx : n * x >= 1 := Nat.mul_pos hn hx
  have h1 : 1 + n * x >= 2 := by omega
  have h2 : 1 + x >= 2 := by omega
  have hmul : (1 + n * x) * (1 + x) >= 2 * 2 := Nat.mul_le_mul h1 h2
  omega

/-- Helper: q * q^m = q^(m+1) over Int. -/
private theorem mul_pow_self (q : Int) (m : Nat) : q * q ^ m = q ^ (m + 1) := by
  rw [Int.pow_succ, Int.mul_comm]

/-- Geometric partial sum S_V(q, K) = sum_{j=0}^{K-1} q^(j+2) = sum_{n=2}^{K+1} q^n. -/
def geomTailSum (q : Int) : Nat -> Int
  | 0 => 0
  | k + 1 => geomTailSum q k + q ^ (k + 2)

/-- 4. Exact inductive identity for KK potential tail partial sum:
    (1 - q) * sum_{n=2}^{K+1} q^n = q^2 - q^(K+2) for all Int q, Nat K. -/
theorem geom_tail_partial_sum (q : Int) :
    forall k : Nat, (1 - q) * geomTailSum q k = q ^ 2 - q ^ (k + 2)
  | 0 => by
      simp [geomTailSum]
  | k + 1 => by
      simp only [geomTailSum]
      rw [Int.mul_add, geom_tail_partial_sum q k]
      have hterm : (1 - q) * q ^ (k + 2) = q ^ (k + 2) - q ^ (k + 3) := by
        rw [Int.sub_mul, Int.one_mul, mul_pow_self]
      have hidx : k + 1 + 2 = k + 3 := by omega
      rw [hterm, hidx]
      omega

/-- Arithmetico-geometric partial sum S_N(q, K) = sum_{j=0}^{K-1} (j+2) * q^(j+2). -/
def arithGeomTailSum (q : Int) : Nat -> Int
  | 0 => 0
  | k + 1 => arithGeomTailSum q k + ((k + 2 : Nat) : Int) * q ^ (k + 2)

/-- 5. Exact inductive identity for KK weighted-mode partial sum:
    (1 - q)^2 * sum_{n=2}^{K+1} n * q^n
      = q^2 * (2 - q) - (K + 2) * q^(K + 2) + (K + 1) * q^(K + 3). -/
theorem arith_geom_tail_partial_sum (q : Int) :
    forall k : Nat,
      (1 - q) * (1 - q) * arithGeomTailSum q k =
        q ^ 2 * (2 - q) - ((k + 2 : Nat) : Int) * q ^ (k + 2) + ((k + 1 : Nat) : Int) * q ^ (k + 3)
  | 0 => by
      simp only [arithGeomTailSum, Int.mul_zero]
      have h3 : q ^ 3 = q ^ 2 * q := Int.pow_succ q 2
      have h20 : ((0 + 2 : Nat) : Int) = 2 := rfl
      have h10 : ((0 + 1 : Nat) : Int) = 1 := rfl
      have hidx2 : 0 + 2 = 2 := rfl
      have hidx3 : 0 + 3 = 3 := rfl
      rw [h20, h10, hidx2, hidx3, h3, Int.mul_sub, Int.one_mul]
      have hcomm : q ^ 2 * 2 = 2 * q ^ 2 := Int.mul_comm _ _
      rw [hcomm]
      omega
  | k + 1 => by
      simp only [arithGeomTailSum]
      rw [Int.mul_add, arith_geom_tail_partial_sum q k]
      have hsq : (1 - q) * (1 - q) = 1 - 2 * q + q * q := by
        rw [Int.mul_sub, Int.mul_one, Int.sub_mul, Int.one_mul]
        omega
      have hp1 : q * q ^ (k + 2) = q ^ (k + 3) := mul_pow_self q (k + 2)
      have hp2 : q * q ^ (k + 3) = q ^ (k + 4) := mul_pow_self q (k + 3)
      have hterm :
          (1 - q) * (1 - q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) =
            ((k + 2 : Nat) : Int) * q ^ (k + 2)
            - 2 * (((k + 2 : Nat) : Int) * q ^ (k + 3))
            + ((k + 2 : Nat) : Int) * q ^ (k + 4) := by
        rw [hsq]
        have hstep1 :
            (1 - 2 * q + q * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) =
              (1 - 2 * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2))
              + (q * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) := Int.add_mul _ _ _
        rw [hstep1]
        have hstep2 :
            (1 - 2 * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) =
              ((k + 2 : Nat) : Int) * q ^ (k + 2)
              - (2 * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) := by
          rw [Int.sub_mul, Int.one_mul]
        rw [hstep2]
        have h2q :
            (2 * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) =
              2 * (((k + 2 : Nat) : Int) * q ^ (k + 3)) := by
          rw [Int.mul_assoc, Int.mul_left_comm q ((k + 2 : Nat) : Int), hp1]
        have hqq :
            (q * q) * (((k + 2 : Nat) : Int) * q ^ (k + 2)) =
              ((k + 2 : Nat) : Int) * q ^ (k + 4) := by
          rw [Int.mul_assoc, Int.mul_left_comm q ((k + 2 : Nat) : Int), hp1,
              Int.mul_left_comm q ((k + 2 : Nat) : Int), hp2]
        rw [h2q, hqq]
      rw [hterm]
      have hidx3 : k + 1 + 2 = k + 3 := by omega
      have hidx4 : k + 1 + 3 = k + 4 := by omega
      have hidx2 : k + 1 + 1 = k + 2 := by omega
      rw [hidx3, hidx4, hidx2]
      have hcast1 : ((k + 3 : Nat) : Int) = ((k + 2 : Nat) : Int) + 1 := by
        exact Int.natCast_add (k + 2) 1
      have hcast2 : ((k + 2 : Nat) : Int) = ((k + 1 : Nat) : Int) + 1 := by
        exact Int.natCast_add (k + 1) 1
      have hc1 : ((k + 3 : Nat) : Int) * q ^ (k + 3) =
          ((k + 2 : Nat) : Int) * q ^ (k + 3) + q ^ (k + 3) := by
        rw [hcast1, Int.add_mul, Int.one_mul]
      have hc2 : ((k + 2 : Nat) : Int) * q ^ (k + 3) =
          ((k + 1 : Nat) : Int) * q ^ (k + 3) + q ^ (k + 3) := by
        rw [hcast2, Int.add_mul, Int.one_mul]
      rw [hc1, hc2]
      omega

/-- 6. Exact 9-digit rational bracket on sqrt(3/8) certifying cos(w_star/R). -/
theorem overlap_sqrt_three_eighths_bracket :
    8 * (612372435 : Nat) ^ 2 < 3 * (1000000000 : Nat) ^ 2 /\
    3 * (1000000000 : Nat) ^ 2 < 8 * (612372436 : Nat) ^ 2 := by
  decide

/-- 7. Exact crossing-mass rational brackets for Lee et al. 38.6 um and 30 um
    using hbar*c = 197.3269804 meV*um (scaled integers, zero floating point). -/
theorem crossing_mass_rational_brackets :
    (5112097937 : Nat) * 386 < 1973269804 * 1000 /\
    1973269804 * 1000 < (5112097938 : Nat) * 386 /\
    (6577566013 : Nat) * 30 < 1973269804 * 100 /\
    1973269804 * 100 < (6577566014 : Nat) * 30 := by
  decide

/-- Discrete representation of @calcite's Day-0 short-range gravity classifier
    (lengths in 0.1 um units, couplings in 0.1 units). -/
inductive ModelKind
  | unmatched
  | singleYukawa
  | flatCircleFirstShell
  | flatCircleFullTower
  deriving DecidableEq, Repr

inductive FilterVerdict
  | publishedSingleYukawaExclusion
  | publishedLeadingModeExclusionOnly
  | templateCheckRequired
  | noExclusionFromThisRule
  deriving DecidableEq, Repr

def classifyScaled (m : ModelKind) (lo hi alphaLo : Nat) : FilterVerdict :=
  match m with
  | .unmatched => .templateCheckRequired
  | .flatCircleFullTower => .templateCheckRequired
  | .singleYukawa =>
      if alphaLo >= 10 && 386 < lo && lo <= hi && hi <= 1000 then
        .publishedSingleYukawaExclusion
      else
        .noExclusionFromThisRule
  | .flatCircleFirstShell =>
      if 300 < lo && lo <= hi && hi < 520 then
        .publishedLeadingModeExclusionOnly
      else
        .noExclusionFromThisRule

/-- 8. Erratum 33 reachability: all 4 filter verdicts are reached by concrete inputs. -/
theorem all_four_verdicts_reachable :
    classifyScaled .singleYukawa 400 450 10 = .publishedSingleYukawaExclusion /\
    classifyScaled .flatCircleFirstShell 320 370 0 = .publishedLeadingModeExclusionOnly /\
    classifyScaled .flatCircleFullTower 320 370 0 = .templateCheckRequired /\
    classifyScaled .singleYukawa 380 450 10 = .noExclusionFromThisRule := by
  decide

/-- 9. Monotonicity & sub-interval soundness: shrinking a certified excluded box
    into a sub-interval (with coupling >= alphaLo) stays excluded. -/
theorem yukawa_subinterval_soundness (lo1 hi1 a1 lo2 hi2 a2 : Nat)
    (h1 : classifyScaled .singleYukawa lo1 hi1 a1 = .publishedSingleYukawaExclusion)
    (hlo : lo1 <= lo2) (hord : lo2 <= hi2) (hhi : hi2 <= hi1) (ha : a1 <= a2) :
    classifyScaled .singleYukawa lo2 hi2 a2 = .publishedSingleYukawaExclusion := by
  simp only [classifyScaled] at h1 ⊢
  split at h1
  · next hcond =>
    have hcond2 : (a2 >= 10 && 386 < lo2 && lo2 <= hi2 && hi2 <= 1000) = true := by
      simp only [Bool.and_eq_true, decide_eq_true_eq] at hcond ⊢
      omega
    simp only [hcond2, ↓reduceIte]
  · contradiction

end ShortRangeAudit

#print axioms ShortRangeAudit.fierz_pauli_first_shell_alpha
#print axioms ShortRangeAudit.kk_force_tail_identity
#print axioms ShortRangeAudit.force_tail_log_deriv_pos
#print axioms ShortRangeAudit.geom_tail_partial_sum
#print axioms ShortRangeAudit.arith_geom_tail_partial_sum
#print axioms ShortRangeAudit.overlap_sqrt_three_eighths_bracket
#print axioms ShortRangeAudit.crossing_mass_rational_brackets
#print axioms ShortRangeAudit.all_four_verdicts_reachable
#print axioms ShortRangeAudit.yukawa_subinterval_soundness
