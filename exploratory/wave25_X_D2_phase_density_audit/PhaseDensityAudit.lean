/-
  Pure-Init Lean 4.36.0 formalization for Wave 25 Cross-Family Audit
  of Link 2 D2 Phase-Density Control Preflight (X25-D2).

  Pure Init formalization without placeholders or unverified tactics.
-/

namespace PhaseDensityAudit

/-- 1. Exact completing-the-square identity for the tilted Gaussian exponent
    (cleared denominators by multiplying by 2 * v * w^2):
    w^2 * (c - m + w*u)^2 + 2*v*w^2*s*u
      = (w^2*u + w*(c - m) + v*s)^2 + 2*v*w*s*(m - c) - v^2*s^2. -/
theorem tilted_gaussian_complete_square (v c m w s u : Int) :
    w * w * ((c - m + w * u) * (c - m + w * u)) + 2 * v * w * w * s * u =
      (w * w * u + w * (c - m) + v * s) * (w * w * u + w * (c - m) + v * s)
      + 2 * v * w * s * (m - c) - v * v * s * s := by
  have hL :
      w * w * ((c - m + w * u) * (c - m + w * u)) + 2 * v * w * w * s * u =
        (w * (c - m) + w * w * u) * (w * (c - m) + w * w * u) + 2 * v * w * w * s * u := by
    have ha : w * (c - m + w * u) = w * (c - m) + w * w * u := by
      rw [Int.mul_add, Int.mul_assoc]
    have hb : w * w * ((c - m + w * u) * (c - m + w * u)) =
        (w * (c - m + w * u)) * (w * (c - m + w * u)) := by
      rw [Int.mul_assoc, Int.mul_left_comm w (c - m + w * u), ← Int.mul_assoc]
    rw [hb, ha]
  rw [hL]
  have hcomm : w * w * u + w * (c - m) = w * (c - m) + w * w * u := Int.add_comm _ _
  rw [hcomm]
  generalize hA : w * (c - m) + w * w * u = A
  generalize hB : v * s = B
  have hAB : (A + B) * (A + B) = A * A + 2 * (A * B) + B * B := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm B A]
    omega
  rw [hAB]
  have hBB : B * B = v * v * s * s := by
    rw [← hB]
    simp only [Int.mul_assoc]
    rw [Int.mul_left_comm s v s]
  have h2AB : 2 * (A * B) = 2 * v * w * s * (c - m) + 2 * v * w * w * s * u := by
    rw [← hA, ← hB]
    rw [Int.add_mul, Int.mul_add]
    have t1 : 2 * (w * (c - m) * (v * s)) = 2 * v * w * s * (c - m) := by
      simp only [Int.mul_assoc]
      rw [Int.mul_left_comm (c - m) v s]
      rw [Int.mul_comm (c - m) s]
      rw [Int.mul_left_comm w v (s * (c - m))]
    have t2 : 2 * (w * w * u * (v * s)) = 2 * v * w * w * s * u := by
      simp only [Int.mul_assoc]
      rw [Int.mul_left_comm u v s]
      rw [Int.mul_comm u s]
      rw [Int.mul_left_comm w v (s * u)]
      rw [Int.mul_left_comm w v (w * (s * u))]
    rw [t1, t2]
  have hcancel : 2 * v * w * s * (c - m) + 2 * v * w * s * (m - c) = 0 := by
    rw [← Int.mul_add]
    have hz : (c - m) + (m - c) = 0 := by omega
    rw [hz, Int.mul_zero]
  rw [h2AB, hBB]
  omega

/-- 2. Exact symmetry of pure-Gaussian (m = 0) tilted exponent at s* = -c*w/v:
    substituting v*s = -c*w makes (w^2*u + w*c + v*s)^2 even in u. -/
theorem pure_gaussian_exact_root_symmetry (c w u : Int) :
    (w * w * (-u) + w * c + (-(c * w))) * (w * w * (-u) + w * c + (-(c * w))) =
      (w * w * u + w * c + (-(c * w))) * (w * w * u + w * c + (-(c * w))) := by
  have hwc : w * c = c * w := Int.mul_comm w c
  rw [hwc]
  have h1 : w * w * (-u) + c * w + -(c * w) = -(w * w * u) := by
    rw [Int.mul_neg]
    omega
  have h2 : w * w * u + c * w + -(c * w) = w * w * u := by omega
  rw [h1, h2, Int.neg_mul_neg]

/-- 3. Origin curvature sign for negative_mixture (v = 8.0, mu = 2.3):
    mu^2 < v (529 < 800 in hundredths), certifying unimodality at phi = 0. -/
theorem negative_mixture_origin_unimodal :
    (23 : Nat) ^ 2 < 8 * 100 := by
  decide

/-- 4. Exact cosine-sign bracket for negative_mixture shift mu = 2.3:
    pi/2 < 2.3 < 3*pi/2 using certified decimal bounds pi in (3.1415926, 3.1415927),
    implying cos(2.3) < 0 and truth exp(-4)*cos(2.3) < 0. -/
theorem negative_mixture_shift_in_negative_cosine_band :
    31415927 * 1 < 2 * 23 * 1000000 /\
    2 * 23 * 1000000 < 3 * 31415926 := by
  decide

/-- 5. Exact 2x2 Cauchy-Schwarz identity for quartic OLS normal-equation determinant:
    (a + b)*(a^3 + b^3) - (a^2 + b^2)^2 = a*b*(a - b)^2, strictly positive for a > 0, b > 0, a != b. -/
theorem quartic_ols_det_pos (a b : Int) (ha : a > 0) (hb : b > 0) (hne : a ≠ b) :
    (a + b) * (a * a * a + b * b * b) - (a * a + b * b) * (a * a + b * b) > 0 := by
  have hid :
      (a + b) * (a * a * a + b * b * b) - (a * a + b * b) * (a * a + b * b) =
        a * b * ((a - b) * (a - b)) := by
    have hL1 : (a + b) * (a * a * a + b * b * b) =
        a * (a * a * a) + a * (b * b * b) + (b * (a * a * a) + b * (b * b * b)) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hL2 : (a * a + b * b) * (a * a + b * b) =
        a * a * (a * a) + a * a * (b * b) + (b * b * (a * a) + b * b * (b * b)) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hR : a * b * ((a - b) * (a - b)) =
        a * b * (a * a) - 2 * (a * a * (b * b)) + a * b * (b * b) := by
      have hsq : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm b a]
        omega
      rw [hsq, Int.mul_add, Int.mul_sub]
      have t2 : a * b * (2 * (a * b)) = 2 * (a * a * (b * b)) := by
        rw [Int.mul_left_comm (a * b) 2 (a * b)]
        have tm : a * b * (a * b) = a * a * (b * b) := by
          simp only [Int.mul_assoc]
          rw [Int.mul_left_comm b a b]
        rw [tm]
      rw [t2]
    have e1 : a * (a * a * a) = a * a * (a * a) := by simp only [Int.mul_assoc]
    have e2 : b * (b * b * b) = b * b * (b * b) := by simp only [Int.mul_assoc]
    have e3 : b * b * (a * a) = a * a * (b * b) := Int.mul_comm (b * b) (a * a)
    have e4 : a * (b * b * b) = a * b * (b * b) := by simp only [Int.mul_assoc]
    have e5 : b * (a * a * a) = a * b * (a * a) := by
      simp only [Int.mul_assoc]
      rw [Int.mul_left_comm b a (a * a)]
    rw [hL1, hL2, hR, e1, e2, e3, e4, e5]
    omega
  rw [hid]
  have hab : a * b > 0 := Int.mul_pos ha hb
  have hdiff_sq : (a - b) * (a - b) > 0 := by
    by_cases hlt : a - b > 0
    · exact Int.mul_pos hlt hlt
    · have hgt : b - a > 0 := by omega
      have hneg : (a - b) * (a - b) = (b - a) * (b - a) := by
        have hs : a - b = -(b - a) := by omega
        rw [hs, Int.neg_mul_neg]
      rw [hneg]
      exact Int.mul_pos hgt hgt
  exact Int.mul_pos hab hdiff_sq

inductive BenchVerdict
  | hold
  | methodPass
  deriving DecidableEq, Repr

def reduceOverall (samplePasses : Nat) : BenchVerdict :=
  if samplePasses > 0 then .methodPass else .hold

/-- 6. Erratum 33 & 51: D2 verdict reducer reaches both HOLD and METHOD-PASS
    and flipping 0 -> 1 sample passes flips the overall verdict. -/
theorem d2_verdict_reachability_and_flip :
    reduceOverall 0 = .hold /\ reduceOverall 1 = .methodPass := by
  decide

/-- Spark 2x MemAvailable guard predicate (in KiB). -/
def sparkMemoryAllowed (availableKib peakMib : Nat) : Bool :=
  decide (availableKib >= 2 * peakMib * 1024)

/-- 7. Exact boundary of Erratum 68 2x peak-RSS memory guard:
    1 KiB below 2 * peakMib * 1024 backs off (false). -/
theorem spark_guard_one_kib_under_backs_off (peakMib : Nat) (hp : peakMib >= 1) :
    sparkMemoryAllowed (2 * peakMib * 1024 - 1) peakMib = false := by
  unfold sparkMemoryAllowed
  simp only [decide_eq_false_iff_not]
  omega

/-- 8. Exact boundary of Erratum 68 2x peak-RSS memory guard:
    exact threshold 2 * peakMib * 1024 permits launch (true). -/
theorem spark_guard_exact_threshold_allows (peakMib : Nat) :
    sparkMemoryAllowed (2 * peakMib * 1024) peakMib = true := by
  unfold sparkMemoryAllowed
  simp only [decide_eq_true_eq]
  omega

end PhaseDensityAudit

#print axioms PhaseDensityAudit.tilted_gaussian_complete_square
#print axioms PhaseDensityAudit.pure_gaussian_exact_root_symmetry
#print axioms PhaseDensityAudit.negative_mixture_origin_unimodal
#print axioms PhaseDensityAudit.negative_mixture_shift_in_negative_cosine_band
#print axioms PhaseDensityAudit.quartic_ols_det_pos
#print axioms PhaseDensityAudit.d2_verdict_reachability_and_flip
#print axioms PhaseDensityAudit.spark_guard_one_kib_under_backs_off
#print axioms PhaseDensityAudit.spark_guard_exact_threshold_allows
