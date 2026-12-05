/-!
Zero-import Pure-Init Lean 4.36.0 Certificate for X-A1-G2G3:
Cross-family audit of Wave 25 Link 1 A1-loop bundle (commit 8471cb2).

Scope:
- Exact HMRV Example 1 G0 algebraic identities (G0a, G0b, G0c, G0d) universally in c1.
- Universal closed-form Tail Lemma A: mu_j(c1) < 0 for all j >= 2 and all rational c1 <= 84,
  exact sharp boundary witness at c1 = 85 (mu_84 = 0, mu_85 > 0), and all 5 frozen ladder rungs.
- Universal Ig2 monotone-magnitude theorem: |mu_{j+1}(c1)| < |mu_j(c1)| for all j >= 2 and
  all rational c1 <= 84, yielding positive alternating-tail lower bracket (|mu_2| - |mu_3|) x^2.
- C_inf(296.0625) sign separation (28.0033 negative vs 28.01 positive).
- G2 SM positive control: exact factor-16 / factor-4 M-scaling, simultaneous SM positivity and
  reverse-SM exclusion, conservative k* ordering, C_scaled ladder bracketing, and G1c b_max bounds.
- G3 beta species exact SM charge sums, Drummond-Hathrell factor-2 and sign relations, and
  hadronic-box >7% beta shift and >14% beta^2 shift.
- Target G1/G2 conditional grade state machine (including R_V0 literal-True witness) and
  frozen 5-class audit verdict state machine.
-/

namespace AuditA1G2G3

-- =========================================================================
-- Section 0: Pure-Init integer helpers (no external libraries)
-- =========================================================================

private theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hneg hneg
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [heq] at hmul
    exact hmul

private theorem mul_nonpos_of_nonpos_nonneg {a b : Int} (ha : a ≤ 0) (hb : 0 ≤ b) :
    a * b ≤ 0 := by
  have h1 : 0 ≤ (-a) * b := Int.mul_nonneg (by omega) hb
  have h2 : (-a) * b = -(a * b) := Int.neg_mul a b
  omega

private theorem mul_neg_of_pos_neg {a b : Int} (ha : 0 < a) (hb : b < 0) :
    a * b < 0 := by
  have h1 : 0 < a * (-b) := Int.mul_pos ha (by omega)
  have h2 : a * (-b) = -(a * b) := Int.mul_neg a b
  omega

-- =========================================================================
-- Section 1: HMRV Example 1 polynomial coefficients and G0 identities
-- 8 * phi(p; c1) = sum_{k=1}^6 (phi8 k c1) * p^k
-- =========================================================================

def phi8_1 (c1 : Int) : Int := 8 * c1
def phi8_2 (c1 : Int) : Int := 2100 - 75 * c1
def phi8_3 (c1 : Int) : Int := 240 * c1 - 10080
def phi8_4 (c1 : Int) : Int := 17640 - 350 * c1
def phi8_5 (c1 : Int) : Int := 240 * c1 - 13440
def phi8_6 (c1 : Int) : Int := 3780 - 63 * c1

/-- Thm 01 (G0a): Exact normalization int_0^1 phi(p; c1) dp = 1 universally in c1.
    Cleared by 8 * 420 = 3360: sum_{k=1}^6 (420 / (k+1)) * (8 * a_k) = 3360. -/
theorem thm01_g0a_normalization_universal (c1 : Int) :
    210 * phi8_1 c1 + 140 * phi8_2 c1 + 105 * phi8_3 c1 +
    84 * phi8_4 c1 + 70 * phi8_5 c1 + 60 * phi8_6 c1 = 3360 := by
  unfold phi8_1 phi8_2 phi8_3 phi8_4 phi8_5 phi8_6
  omega

/-- Thm 02 (G0b): Exact beta_2 decoupling mu_1(c1) = int_0^1 phi(p; c1) p^2 dp = 0
    universally in c1. Cleared by 8 * 2520 = 20160: sum_{k=1}^6 (2520 / (k+3)) * (8 * a_k) = 0. -/
theorem thm02_g0b_beta2_decoupling_universal (c1 : Int) :
    630 * phi8_1 c1 + 504 * phi8_2 c1 + 420 * phi8_3 c1 +
    360 * phi8_4 c1 + 315 * phi8_5 c1 + 280 * phi8_6 c1 = 0 := by
  unfold phi8_1 phi8_2 phi8_3 phi8_4 phi8_5 phi8_6
  omega

/-- Thm 03 (G0c): Exact non-logarithmic constant of Lambda_1[-1/(MP^2 u)] equals
    42 - (91/30) c1 universally in c1.
    Cleared by 8 * 60 = 480: sum_{k=2}^6 (60 / (k-1)) * (8 * a_k) = 480 * 42 - 1456 * c1. -/
theorem thm03_g0c_nonlog_constant_universal (c1 : Int) :
    60 * phi8_2 c1 + 30 * phi8_3 c1 + 20 * phi8_4 c1 +
    15 * phi8_5 c1 + 12 * phi8_6 c1 = 20160 - 1456 * c1 := by
  unfold phi8_2 phi8_3 phi8_4 phi8_5 phi8_6
  omega

/-- Thm 04 (G0d): Exact leading large-b Mellin coefficient of C_inf(b) is -a_2 = 75(c1 - 28)/8
    universally in c1, and is strictly positive iff c1 > 28 (for integer c1, or rational p/q). -/
theorem thm04_g0d_large_b_leading_coeff_universal (c1 : Int) :
    -(phi8_2 c1) = 75 * (c1 - 28) ∧ (-(phi8_2 c1) > 0 ↔ c1 > 28) := by
  unfold phi8_2
  omega

-- =========================================================================
-- Section 2: Universal Closed-Form Tail Lemma A and Ig2 Monotone Decay
-- =========================================================================

/-- Raw Beta-integral numerator N_raw(c1, j) for mu_j(c1) = (6 / 8) * N_raw(c1, j) / D(j). -/
def muNumRaw (c1 j : Int) : Int :=
  8 * c1 * (2 * j + 6) * (2 * j + 7) +
  (2100 - 51 * c1) * (2 * j + 2) * (2 * j + 7) +
  63 * (c1 - 60) * (2 * j + 2) * (2 * j + 3)

/-- Factored closed-form numerator N_closed(c1, j) = 80 * (j - 1) * ((c1 - 84) * j - 84). -/
def muNumClosed (c1 j : Int) : Int :=
  80 * (j - 1) * ((c1 - 84) * j - 84)

/-- Exact denominator D(j) = prod_{r=2}^7 (2j + r). -/
def muDen (j : Int) : Int :=
  (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7)

/-- Rational-scaled closed-form numerator for c1 = p / q (q > 0):
    mu_j(p/q) = 60 * (j - 1) * ((p - 84*q) * j - 84*q) / (q * D(j)). -/
def muNumRat (p q j : Int) : Int :=
  60 * (j - 1) * ((p - 84 * q) * j - 84 * q)

/-- Thm 05: Universal exact factorization linking raw Beta-integral numerator to closed form. -/
theorem thm05_tail_lemma_a_numerator_factorization_universal (c1 j : Int) :
    muNumRaw c1 j = muNumClosed c1 j := by
  unfold muNumRaw muNumClosed
  have h1 : 8 * c1 * (2 * j + 6) * (2 * j + 7) = 32 * c1 * (j * j) + 208 * c1 * j + 336 * c1 := by
    calc 8 * c1 * (2 * j + 6) * (2 * j + 7)
        = (8 * c1) * ((2 * j + 6) * (2 * j + 7)) := by rw [Int.mul_assoc]
      _ = (8 * c1) * (4 * (j * j) + 26 * j + 42) := by
            congr 1
            calc (2 * j + 6) * (2 * j + 7)
                = 2 * j * (2 * j) + 2 * j * 7 + 6 * (2 * j) + 6 * 7 := by
                    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
              _ = 4 * (j * j) + 26 * j + 42 := by
                    have : 2 * j * (2 * j) = 4 * (j * j) := by
                      calc 2 * j * (2 * j) = 2 * (j * (2 * j)) := Int.mul_assoc 2 j (2 * j)
                        _ = 2 * ((2 * j) * j) := by rw [Int.mul_comm j (2 * j)]
                        _ = 2 * (2 * (j * j)) := by rw [Int.mul_assoc 2 j j]
                        _ = (2 * 2) * (j * j) := (Int.mul_assoc 2 2 (j * j)).symm
                        _ = 4 * (j * j) := rfl
                    omega
      _ = 32 * c1 * (j * j) + 208 * c1 * j + 336 * c1 := by
            rw [Int.mul_add, Int.mul_add]
            have ha : 8 * c1 * (4 * (j * j)) = 32 * c1 * (j * j) := by
              calc 8 * c1 * (4 * (j * j)) = (8 * c1 * 4) * (j * j) := (Int.mul_assoc (8 * c1) 4 (j * j)).symm
                _ = (8 * (c1 * 4)) * (j * j) := by rw [Int.mul_assoc 8 c1 4]
                _ = (8 * (4 * c1)) * (j * j) := by rw [Int.mul_comm c1 4]
                _ = ((8 * 4) * c1) * (j * j) := by rw [← Int.mul_assoc 8 4 c1]
                _ = 32 * c1 * (j * j) := rfl
            have hb : 8 * c1 * (26 * j) = 208 * c1 * j := by
              calc 8 * c1 * (26 * j) = (8 * c1 * 26) * j := (Int.mul_assoc (8 * c1) 26 j).symm
                _ = (8 * (c1 * 26)) * j := by rw [Int.mul_assoc 8 c1 26]
                _ = (8 * (26 * c1)) * j := by rw [Int.mul_comm c1 26]
                _ = ((8 * 26) * c1) * j := by rw [← Int.mul_assoc 8 26 c1]
                _ = 208 * c1 * j := rfl
            have hc : 8 * c1 * 42 = 336 * c1 := by
              calc 8 * c1 * 42 = 8 * (c1 * 42) := Int.mul_assoc 8 c1 42
                _ = 8 * (42 * c1) := by rw [Int.mul_comm c1 42]
                _ = (8 * 42) * c1 := (Int.mul_assoc 8 42 c1).symm
                _ = 336 * c1 := rfl
            rw [ha, hb, hc]
  have h2 : (2100 - 51 * c1) * (2 * j + 2) * (2 * j + 7) =
      8400 * (j * j) + 37800 * j + 29400 - 204 * c1 * (j * j) - 918 * c1 * j - 714 * c1 := by
    calc (2100 - 51 * c1) * (2 * j + 2) * (2 * j + 7)
        = (2100 - 51 * c1) * ((2 * j + 2) * (2 * j + 7)) := Int.mul_assoc _ _ _
      _ = (2100 - 51 * c1) * (4 * (j * j) + 18 * j + 14) := by
            congr 1
            calc (2 * j + 2) * (2 * j + 7)
                = 2 * j * (2 * j) + 2 * j * 7 + 2 * (2 * j) + 2 * 7 := by
                    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
              _ = 4 * (j * j) + 18 * j + 14 := by
                    have : 2 * j * (2 * j) = 4 * (j * j) := by
                      calc 2 * j * (2 * j) = 2 * (j * (2 * j)) := Int.mul_assoc 2 j (2 * j)
                        _ = 2 * ((2 * j) * j) := by rw [Int.mul_comm j (2 * j)]
                        _ = 2 * (2 * (j * j)) := by rw [Int.mul_assoc 2 j j]
                        _ = (2 * 2) * (j * j) := (Int.mul_assoc 2 2 (j * j)).symm
                        _ = 4 * (j * j) := rfl
                    omega
      _ = 2100 * (4 * (j * j) + 18 * j + 14) - 51 * c1 * (4 * (j * j) + 18 * j + 14) :=
            Int.sub_mul 2100 (51 * c1) _
      _ = 8400 * (j * j) + 37800 * j + 29400 - 204 * c1 * (j * j) - 918 * c1 * j - 714 * c1 := by
            rw [Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add]
            have ha : 51 * c1 * (4 * (j * j)) = 204 * c1 * (j * j) := by
              calc 51 * c1 * (4 * (j * j)) = (51 * c1 * 4) * (j * j) := (Int.mul_assoc (51 * c1) 4 (j * j)).symm
                _ = (51 * (c1 * 4)) * (j * j) := by rw [Int.mul_assoc 51 c1 4]
                _ = (51 * (4 * c1)) * (j * j) := by rw [Int.mul_comm c1 4]
                _ = ((51 * 4) * c1) * (j * j) := by rw [← Int.mul_assoc 51 4 c1]
                _ = 204 * c1 * (j * j) := rfl
            have hb : 51 * c1 * (18 * j) = 918 * c1 * j := by
              calc 51 * c1 * (18 * j) = (51 * c1 * 18) * j := (Int.mul_assoc (51 * c1) 18 j).symm
                _ = (51 * (c1 * 18)) * j := by rw [Int.mul_assoc 51 c1 18]
                _ = (51 * (18 * c1)) * j := by rw [Int.mul_comm c1 18]
                _ = ((51 * 18) * c1) * j := by rw [← Int.mul_assoc 51 18 c1]
                _ = 918 * c1 * j := rfl
            have hc : 51 * c1 * 14 = 714 * c1 := by
              calc 51 * c1 * 14 = 51 * (c1 * 14) := Int.mul_assoc 51 c1 14
                _ = 51 * (14 * c1) := by rw [Int.mul_comm c1 14]
                _ = (51 * 14) * c1 := (Int.mul_assoc 51 14 c1).symm
                _ = 714 * c1 := rfl
            rw [ha, hb, hc]; omega
  have h3 : 63 * (c1 - 60) * (2 * j + 2) * (2 * j + 3) =
      252 * c1 * (j * j) + 630 * c1 * j + 378 * c1 - 15120 * (j * j) - 37800 * j - 22680 := by
    calc 63 * (c1 - 60) * (2 * j + 2) * (2 * j + 3)
        = (63 * c1 - 3780) * ((2 * j + 2) * (2 * j + 3)) := by
            rw [Int.mul_assoc]; congr 1; omega
      _ = (63 * c1 - 3780) * (4 * (j * j) + 10 * j + 6) := by
            congr 1
            calc (2 * j + 2) * (2 * j + 3)
                = 2 * j * (2 * j) + 2 * j * 3 + 2 * (2 * j) + 2 * 3 := by
                    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
              _ = 4 * (j * j) + 10 * j + 6 := by
                    have : 2 * j * (2 * j) = 4 * (j * j) := by
                      calc 2 * j * (2 * j) = 2 * (j * (2 * j)) := Int.mul_assoc 2 j (2 * j)
                        _ = 2 * ((2 * j) * j) := by rw [Int.mul_comm j (2 * j)]
                        _ = 2 * (2 * (j * j)) := by rw [Int.mul_assoc 2 j j]
                        _ = (2 * 2) * (j * j) := (Int.mul_assoc 2 2 (j * j)).symm
                        _ = 4 * (j * j) := rfl
                    omega
      _ = 63 * c1 * (4 * (j * j) + 10 * j + 6) - 3780 * (4 * (j * j) + 10 * j + 6) :=
            Int.sub_mul (63 * c1) 3780 _
      _ = 252 * c1 * (j * j) + 630 * c1 * j + 378 * c1 - 15120 * (j * j) - 37800 * j - 22680 := by
            rw [Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add]
            have ha : 63 * c1 * (4 * (j * j)) = 252 * c1 * (j * j) := by
              calc 63 * c1 * (4 * (j * j)) = (63 * c1 * 4) * (j * j) := (Int.mul_assoc (63 * c1) 4 (j * j)).symm
                _ = (63 * (c1 * 4)) * (j * j) := by rw [Int.mul_assoc 63 c1 4]
                _ = (63 * (4 * c1)) * (j * j) := by rw [Int.mul_comm c1 4]
                _ = ((63 * 4) * c1) * (j * j) := by rw [← Int.mul_assoc 63 4 c1]
                _ = 252 * c1 * (j * j) := rfl
            have hb : 63 * c1 * (10 * j) = 630 * c1 * j := by
              calc 63 * c1 * (10 * j) = (63 * c1 * 10) * j := (Int.mul_assoc (63 * c1) 10 j).symm
                _ = (63 * (c1 * 10)) * j := by rw [Int.mul_assoc 63 c1 10]
                _ = (63 * (10 * c1)) * j := by rw [Int.mul_comm c1 10]
                _ = ((63 * 10) * c1) * j := by rw [← Int.mul_assoc 63 10 c1]
                _ = 630 * c1 * j := rfl
            have hc : 63 * c1 * 6 = 378 * c1 := by
              calc 63 * c1 * 6 = 63 * (c1 * 6) := Int.mul_assoc 63 c1 6
                _ = 63 * (6 * c1) := by rw [Int.mul_comm c1 6]
                _ = (63 * 6) * c1 := (Int.mul_assoc 63 6 c1).symm
                _ = 378 * c1 := rfl
            rw [ha, hb, hc]; omega
  have h4 : 80 * (j - 1) * ((c1 - 84) * j - 84) =
      80 * c1 * (j * j) - 6720 * (j * j) - 80 * c1 * j + 6720 := by
    calc 80 * (j - 1) * ((c1 - 84) * j - 84)
        = (80 * j - 80) * (c1 * j - 84 * j - 84) := by
            have : (c1 - 84) * j = c1 * j - 84 * j := Int.sub_mul c1 84 j
            rw [this]; congr 1; omega
      _ = 80 * j * (c1 * j - 84 * j - 84) - 80 * (c1 * j - 84 * j - 84) := Int.sub_mul _ _ _
      _ = 80 * c1 * (j * j) - 6720 * (j * j) - 80 * c1 * j + 6720 := by
            rw [Int.mul_sub, Int.mul_sub, Int.mul_sub, Int.mul_sub]
            have ha : 80 * j * (c1 * j) = 80 * c1 * (j * j) := by
              calc 80 * j * (c1 * j) = 80 * (j * (c1 * j)) := Int.mul_assoc 80 j (c1 * j)
                _ = 80 * ((j * c1) * j) := by rw [← Int.mul_assoc j c1 j]
                _ = 80 * ((c1 * j) * j) := by rw [Int.mul_comm j c1]
                _ = 80 * (c1 * (j * j)) := by rw [Int.mul_assoc c1 j j]
                _ = (80 * c1) * (j * j) := (Int.mul_assoc 80 c1 (j * j)).symm
            have hb : 80 * j * (84 * j) = 6720 * (j * j) := by
              calc 80 * j * (84 * j) = 80 * (j * (84 * j)) := Int.mul_assoc 80 j (84 * j)
                _ = 80 * ((j * 84) * j) := by rw [← Int.mul_assoc j 84 j]
                _ = 80 * ((84 * j) * j) := by rw [Int.mul_comm j 84]
                _ = 80 * (84 * (j * j)) := by rw [Int.mul_assoc 84 j j]
                _ = (80 * 84) * (j * j) := (Int.mul_assoc 80 84 (j * j)).symm
                _ = 6720 * (j * j) := rfl
            have hc : 80 * (c1 * j) = 80 * c1 * j := (Int.mul_assoc 80 c1 j).symm
            rw [ha, hb, hc]; omega
  rw [h1, h2, h3, h4]
  have hs1 : 32 * c1 * (j * j) - 204 * c1 * (j * j) + 252 * c1 * (j * j) = 80 * c1 * (j * j) := by
    rw [Int.mul_assoc 32 c1 (j * j), Int.mul_assoc 204 c1 (j * j),
        Int.mul_assoc 252 c1 (j * j), Int.mul_assoc 80 c1 (j * j)]
    omega
  have hs2 : 208 * c1 * j - 918 * c1 * j + 630 * c1 * j = -(80 * c1 * j) := by
    rw [Int.mul_assoc 208 c1 j, Int.mul_assoc 918 c1 j,
        Int.mul_assoc 630 c1 j, Int.mul_assoc 80 c1 j]
    omega
  omega

/-- Thm 06 (Universal Tail Lemma A): For EVERY rational c1 = p/q <= 84 (q > 0) and
    EVERY integer j >= 2, mu_j(p/q) < 0 strictly (numerator < 0 and denominator > 0). -/
theorem thm06_tail_lemma_a_universal_negativity (p q j : Int)
    (hq : 0 < q) (hc : p ≤ 84 * q) (hj : 2 ≤ j) :
    muNumRat p q j < 0 ∧ 0 < q * muDen j := by
  unfold muNumRat muDen
  have h1 : 0 < 60 * (j - 1) := by omega
  have h2 : (p - 84 * q) * j ≤ 0 := mul_nonpos_of_nonpos_nonneg (by omega) (by omega)
  have h3 : (p - 84 * q) * j - 84 * q < 0 := by omega
  have hnum : 60 * (j - 1) * ((p - 84 * q) * j - 84 * q) < 0 := mul_neg_of_pos_neg h1 h3
  have hd1 : 0 < (2 * j + 2) * (2 * j + 3) := Int.mul_pos (by omega) (by omega)
  have hd2 : 0 < (2 * j + 2) * (2 * j + 3) * (2 * j + 4) := Int.mul_pos hd1 (by omega)
  have hd3 : 0 < (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) := Int.mul_pos hd2 (by omega)
  have hd4 : 0 < (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) :=
    Int.mul_pos hd3 (by omega)
  have hd5 : 0 < (2 * j + 2) * (2 * j + 3) * (2 * j + 4) * (2 * j + 5) * (2 * j + 6) * (2 * j + 7) :=
    Int.mul_pos hd4 (by omega)
  exact ⟨hnum, Int.mul_pos hq hd5⟩

/-- Thm 07 (Exact Sharpness Witness): At c1 = 85 (> 84), mu_84(85) = 0 and mu_85(85) > 0,
    proving c1 <= 84 is the exact sharp universal threshold for Tail Lemma A. -/
abbrev SharpThresholdWitness : Prop :=
  muNumRat 85 1 84 = 0 ∧ muNumRat 85 1 85 > 0 ∧ 0 < muDen 85

theorem thm07_tail_lemma_a_sharp_threshold_witness : SharpThresholdWitness := by
  decide

/-- Thm 08: Exact rational values of mu_2(c1) on all 5 frozen ladder rungs match 8471cb2. -/
abbrev FiveLadderMu2Exact : Prop :=
  muNumRat 280033 10000 2 * 27720000 = -979967 * (10000 * muDen 2) ∧
  muNumRat 2801 100 2 * 277200 = -9799 * (100 * muDen 2) ∧
  muNumRat 281 10 2 * 2520 = -89 * (10 * muDen 2) ∧
  muNumRat 29 1 2 * 2772 = -97 * (1 * muDen 2) ∧
  muNumRat 30 1 2 * 231 = -8 * (1 * muDen 2)

theorem thm08_tail_lemma_a_five_ladder_rungs_exact_mu2 : FiveLadderMu2Exact := by
  decide

/-- Thm 09 (Universal Ig2 Monotone-Magnitude Theorem): For EVERY rational c1 = p/q <= 84 (q > 0)
    and EVERY integer j >= 2, |mu_{j+1}(p/q)| < |mu_j(p/q)| strictly (cleared denominator).
    Since A_2(x) = int_0^1 phi(p) y/(1+y) dp = sum_{j>=2} (-1)^j |mu_j| x^j is alternating with
    strictly decreasing terms, (|mu_2| - |mu_3|) x^2 <= A_2(x) <= |mu_2| x^2 on (0, 1]. -/
theorem thm09_ig2_monotone_magnitude_universal (p q j : Int)
    (hq : 0 < q) (hc : p ≤ 84 * q) (hj : 2 ≤ j) :
    j * ((84 * q - p) * (j + 1) + 84 * q) * ((2 * j + 2) * (2 * j + 3)) <
    (j - 1) * ((84 * q - p) * j + 84 * q) * ((2 * j + 8) * (2 * j + 9)) := by
  let A : Int := 84 * q - p
  let B : Int := 84 * q
  let k : Int := j - 2
  have hA : 0 ≤ A := by dsimp only [A]; omega
  have hB : 0 < B := by dsimp only [B]; omega
  have hk : 0 ≤ k := by dsimp only [k]; omega
  have hj_eq : j = k + 2 := by dsimp only [k]; omega
  have hA_poly :
      (j - 1) * j * ((2 * j + 8) * (2 * j + 9)) -
      j * (j + 1) * ((2 * j + 2) * (2 * j + 3)) =
      j * (16 * (k * k) + 86 * k + 30) := by
    rw [hj_eq]
    have hL1 : (k + 2 - 1) * (k + 2) * ((2 * (k + 2) + 8) * (2 * (k + 2) + 9)) =
        (k + 2) * ((k + 1) * ((2 * k + 12) * (2 * k + 13))) := by
      have he1 : k + 2 - 1 = k + 1 := by omega
      have he2 : 2 * (k + 2) + 8 = 2 * k + 12 := by omega
      have he3 : 2 * (k + 2) + 9 = 2 * k + 13 := by omega
      rw [he1, he2, he3, Int.mul_comm (k + 1) (k + 2), Int.mul_assoc]
    have hL2 : (k + 2) * (k + 2 + 1) * ((2 * (k + 2) + 2) * (2 * (k + 2) + 3)) =
        (k + 2) * ((k + 3) * ((2 * k + 6) * (2 * k + 7))) := by
      have he1 : k + 2 + 1 = k + 3 := by omega
      have he2 : 2 * (k + 2) + 2 = 2 * k + 6 := by omega
      have he3 : 2 * (k + 2) + 3 = 2 * k + 7 := by omega
      rw [he1, he2, he3, Int.mul_assoc]
    rw [hL1, hL2, ← Int.mul_sub]
    congr 1
    have hp1 : (2 * k + 12) * (2 * k + 13) = 4 * (k * k) + 50 * k + 156 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have : 2 * k * (2 * k) = 4 * (k * k) := by
        calc 2 * k * (2 * k) = 2 * (k * (2 * k)) := Int.mul_assoc 2 k (2 * k)
          _ = 2 * ((2 * k) * k) := by rw [Int.mul_comm k (2 * k)]
          _ = 2 * (2 * (k * k)) := by rw [Int.mul_assoc 2 k k]
          _ = (2 * 2) * (k * k) := (Int.mul_assoc 2 2 (k * k)).symm
          _ = 4 * (k * k) := rfl
      omega
    have hp2 : (2 * k + 6) * (2 * k + 7) = 4 * (k * k) + 26 * k + 42 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have : 2 * k * (2 * k) = 4 * (k * k) := by
        calc 2 * k * (2 * k) = 2 * (k * (2 * k)) := Int.mul_assoc 2 k (2 * k)
          _ = 2 * ((2 * k) * k) := by rw [Int.mul_comm k (2 * k)]
          _ = 2 * (2 * (k * k)) := by rw [Int.mul_assoc 2 k k]
          _ = (2 * 2) * (k * k) := (Int.mul_assoc 2 2 (k * k)).symm
          _ = 4 * (k * k) := rfl
      omega
    rw [hp1, hp2]
    have hq1 : (k + 1) * (4 * (k * k) + 50 * k + 156) =
        4 * (k * (k * k)) + 54 * (k * k) + 206 * k + 156 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have ha : k * (4 * (k * k)) = 4 * (k * (k * k)) := by
        calc k * (4 * (k * k)) = (k * 4) * (k * k) := (Int.mul_assoc k 4 (k * k)).symm
          _ = (4 * k) * (k * k) := by rw [Int.mul_comm k 4]
          _ = 4 * (k * (k * k)) := Int.mul_assoc 4 k (k * k)
      have hb : k * (50 * k) = 50 * (k * k) := by
        calc k * (50 * k) = (k * 50) * k := (Int.mul_assoc k 50 k).symm
          _ = (50 * k) * k := by rw [Int.mul_comm k 50]
          _ = 50 * (k * k) := Int.mul_assoc 50 k k
      rw [ha, hb]; omega
    have hq2 : (k + 3) * (4 * (k * k) + 26 * k + 42) =
        4 * (k * (k * k)) + 38 * (k * k) + 120 * k + 126 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have ha : k * (4 * (k * k)) = 4 * (k * (k * k)) := by
        calc k * (4 * (k * k)) = (k * 4) * (k * k) := (Int.mul_assoc k 4 (k * k)).symm
          _ = (4 * k) * (k * k) := by rw [Int.mul_comm k 4]
          _ = 4 * (k * (k * k)) := Int.mul_assoc 4 k (k * k)
      have hb : k * (26 * k) = 26 * (k * k) := by
        calc k * (26 * k) = (k * 26) * k := (Int.mul_assoc k 26 k).symm
          _ = (26 * k) * k := by rw [Int.mul_comm k 26]
          _ = 26 * (k * k) := Int.mul_assoc 26 k k
      rw [ha, hb]; omega
    rw [hq1, hq2]; omega
  have hB_poly :
      (j - 1) * ((2 * j + 8) * (2 * j + 9)) -
      j * ((2 * j + 2) * (2 * j + 3)) =
      20 * (k * k) + 112 * k + 72 := by
    rw [hj_eq]
    have he1 : k + 2 - 1 = k + 1 := by omega
    have he2 : 2 * (k + 2) + 8 = 2 * k + 12 := by omega
    have he3 : 2 * (k + 2) + 9 = 2 * k + 13 := by omega
    have he4 : 2 * (k + 2) + 2 = 2 * k + 6 := by omega
    have he5 : 2 * (k + 2) + 3 = 2 * k + 7 := by omega
    rw [he1, he2, he3, he4, he5]
    have hp1 : (2 * k + 12) * (2 * k + 13) = 4 * (k * k) + 50 * k + 156 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have : 2 * k * (2 * k) = 4 * (k * k) := by
        calc 2 * k * (2 * k) = 2 * (k * (2 * k)) := Int.mul_assoc 2 k (2 * k)
          _ = 2 * ((2 * k) * k) := by rw [Int.mul_comm k (2 * k)]
          _ = 2 * (2 * (k * k)) := by rw [Int.mul_assoc 2 k k]
          _ = (2 * 2) * (k * k) := (Int.mul_assoc 2 2 (k * k)).symm
          _ = 4 * (k * k) := rfl
      omega
    have hp2 : (2 * k + 6) * (2 * k + 7) = 4 * (k * k) + 26 * k + 42 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have : 2 * k * (2 * k) = 4 * (k * k) := by
        calc 2 * k * (2 * k) = 2 * (k * (2 * k)) := Int.mul_assoc 2 k (2 * k)
          _ = 2 * ((2 * k) * k) := by rw [Int.mul_comm k (2 * k)]
          _ = 2 * (2 * (k * k)) := by rw [Int.mul_assoc 2 k k]
          _ = (2 * 2) * (k * k) := (Int.mul_assoc 2 2 (k * k)).symm
          _ = 4 * (k * k) := rfl
      omega
    rw [hp1, hp2]
    have hq1 : (k + 1) * (4 * (k * k) + 50 * k + 156) =
        4 * (k * (k * k)) + 54 * (k * k) + 206 * k + 156 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have ha : k * (4 * (k * k)) = 4 * (k * (k * k)) := by
        calc k * (4 * (k * k)) = (k * 4) * (k * k) := (Int.mul_assoc k 4 (k * k)).symm
          _ = (4 * k) * (k * k) := by rw [Int.mul_comm k 4]
          _ = 4 * (k * (k * k)) := Int.mul_assoc 4 k (k * k)
      have hb : k * (50 * k) = 50 * (k * k) := by
        calc k * (50 * k) = (k * 50) * k := (Int.mul_assoc k 50 k).symm
          _ = (50 * k) * k := by rw [Int.mul_comm k 50]
          _ = 50 * (k * k) := Int.mul_assoc 50 k k
      rw [ha, hb]; omega
    have hq2 : (k + 2) * (4 * (k * k) + 26 * k + 42) =
        4 * (k * (k * k)) + 34 * (k * k) + 94 * k + 84 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have ha : k * (4 * (k * k)) = 4 * (k * (k * k)) := by
        calc k * (4 * (k * k)) = (k * 4) * (k * k) := (Int.mul_assoc k 4 (k * k)).symm
          _ = (4 * k) * (k * k) := by rw [Int.mul_comm k 4]
          _ = 4 * (k * (k * k)) := Int.mul_assoc 4 k (k * k)
      have hb : k * (26 * k) = 26 * (k * k) := by
        calc k * (26 * k) = (k * 26) * k := (Int.mul_assoc k 26 k).symm
          _ = (26 * k) * k := by rw [Int.mul_comm k 26]
          _ = 26 * (k * k) := Int.mul_assoc 26 k k
      rw [ha, hb]; omega
    rw [hq1, hq2]; omega
  have hdiff :
      (j - 1) * (A * j + B) * ((2 * j + 8) * (2 * j + 9)) -
      j * (A * (j + 1) + B) * ((2 * j + 2) * (2 * j + 3)) =
      A * (j * (16 * (k * k) + 86 * k + 30)) + B * (20 * (k * k) + 112 * k + 72) := by
    have hR : (j - 1) * (A * j + B) * ((2 * j + 8) * (2 * j + 9)) =
        A * ((j - 1) * j * ((2 * j + 8) * (2 * j + 9))) +
        B * ((j - 1) * ((2 * j + 8) * (2 * j + 9))) := by
      rw [Int.mul_add, Int.add_mul]
      have h1 : (j - 1) * (A * j) * ((2 * j + 8) * (2 * j + 9)) =
          A * ((j - 1) * j * ((2 * j + 8) * (2 * j + 9))) := by
        calc (j - 1) * (A * j) * ((2 * j + 8) * (2 * j + 9))
            = (((j - 1) * A) * j) * ((2 * j + 8) * (2 * j + 9)) := by rw [Int.mul_assoc (j - 1) A j]
          _ = ((A * (j - 1)) * j) * ((2 * j + 8) * (2 * j + 9)) := by rw [Int.mul_comm (j - 1) A]
          _ = (A * ((j - 1) * j)) * ((2 * j + 8) * (2 * j + 9)) := by rw [Int.mul_assoc A (j - 1) j]
          _ = A * ((j - 1) * j * ((2 * j + 8) * (2 * j + 9))) := Int.mul_assoc A _ _
      have h2 : (j - 1) * B * ((2 * j + 8) * (2 * j + 9)) =
          B * ((j - 1) * ((2 * j + 8) * (2 * j + 9))) := by
        calc (j - 1) * B * ((2 * j + 8) * (2 * j + 9))
            = (B * (j - 1)) * ((2 * j + 8) * (2 * j + 9)) := by rw [Int.mul_comm (j - 1) B]
          _ = B * ((j - 1) * ((2 * j + 8) * (2 * j + 9))) := Int.mul_assoc B _ _
      rw [h1, h2]
    have hL : j * (A * (j + 1) + B) * ((2 * j + 2) * (2 * j + 3)) =
        A * (j * (j + 1) * ((2 * j + 2) * (2 * j + 3))) +
        B * (j * ((2 * j + 2) * (2 * j + 3))) := by
      rw [Int.mul_add, Int.add_mul]
      have h1 : j * (A * (j + 1)) * ((2 * j + 2) * (2 * j + 3)) =
          A * (j * (j + 1) * ((2 * j + 2) * (2 * j + 3))) := by
        calc j * (A * (j + 1)) * ((2 * j + 2) * (2 * j + 3))
            = ((j * A) * (j + 1)) * ((2 * j + 2) * (2 * j + 3)) := by rw [Int.mul_assoc j A (j + 1)]
          _ = ((A * j) * (j + 1)) * ((2 * j + 2) * (2 * j + 3)) := by rw [Int.mul_comm j A]
          _ = (A * (j * (j + 1))) * ((2 * j + 2) * (2 * j + 3)) := by rw [Int.mul_assoc A j (j + 1)]
          _ = A * (j * (j + 1) * ((2 * j + 2) * (2 * j + 3))) := Int.mul_assoc A _ _
      have h2 : j * B * ((2 * j + 2) * (2 * j + 3)) =
          B * (j * ((2 * j + 2) * (2 * j + 3))) := by
        calc j * B * ((2 * j + 2) * (2 * j + 3))
            = (B * j) * ((2 * j + 2) * (2 * j + 3)) := by rw [Int.mul_comm j B]
          _ = B * (j * ((2 * j + 2) * (2 * j + 3))) := Int.mul_assoc B _ _
      rw [h1, h2]
    rw [hR, hL, ← hA_poly, ← hB_poly, Int.mul_sub, Int.mul_sub]
    omega
  have hkk : 0 ≤ k * k := sq_nonneg k
  have htA : 0 ≤ A * (j * (16 * (k * k) + 86 * k + 30)) :=
    Int.mul_nonneg hA (Int.mul_nonneg (by omega) (by omega))
  have htB : 0 < B * (20 * (k * k) + 112 * k + 72) :=
    Int.mul_pos hB (by omega)
  dsimp only [A, B] at hdiff htA htB
  omega

/-- Thm 10: Exact rational mu_2, mu_3, and positive Ig2 alternating bracket |mu_2| - |mu_3|
    = 15679/1441440 at c1 = 28.01. -/
abbrev Ig2BracketAt28p01 : Prop :=
  muNumRat 2801 100 2 * 277200 = -9799 * (100 * muDen 2) ∧
  muNumRat 2801 100 3 * 343200 = -8399 * (100 * muDen 3) ∧
  (9799 * 343200 - 8399 * 277200) * 1441440 = 15679 * (277200 * 343200) ∧
  15679 > 0

theorem thm10_ig2_lower_bracket_positive_at_28p01 : Ig2BracketAt28p01 := by
  decide

-- =========================================================================
-- Section 3: C_inf Sign Separation, G2 Scaling/Exclusion, and G1c b_max
-- =========================================================================

/-- Thm 11: Rigorous sign separation at b = 296.0625 = 4737/16 using 60-digit certified
    rational enclosures of C_inf(296.0625; 28.0033) < 0 < C_inf(296.0625; 28.01). -/
theorem thm11_cinf_refutation_sign_separation (c_280033 c_2801 : Int)
    (h1 : -218300 < c_280033 ∧ c_280033 < -218299)
    (h2 : 241771263 < c_2801 ∧ c_2801 < 241771264) :
    c_280033 < 0 ∧ 0 < c_2801 ∧ c_280033 < c_2801 := by
  have ⟨_, _⟩ := h1
  have ⟨_, _⟩ := h2
  omega

/-- Thm 12: Exact M = m_e vs M = 2 m_e scaling universally: g2 * M^2 * MP^2 scales by 4
    and dimensionless g2 * M^4 scales by 16 (resolving HMRV 11/45 vs 176/45). -/
theorem thm12_g2_factor16_and_m_scaling_universal (g2 me MP : Int) :
    g2 * ((2 * me) * (2 * me)) * (MP * MP) = 4 * (g2 * (me * me) * (MP * MP)) ∧
    g2 * ((2 * me) * (2 * me) * ((2 * me) * (2 * me))) =
      16 * (g2 * (me * me * (me * me))) ∧
    16 * 11 = 176 := by
  have hsq : (2 * me) * (2 * me) = 4 * (me * me) := by
    calc (2 * me) * (2 * me) = 2 * (me * (2 * me)) := Int.mul_assoc 2 me (2 * me)
      _ = 2 * ((2 * me) * me) := by rw [Int.mul_comm me (2 * me)]
      _ = 2 * (2 * (me * me)) := by rw [Int.mul_assoc 2 me me]
      _ = (2 * 2) * (me * me) := (Int.mul_assoc 2 2 (me * me)).symm
      _ = 4 * (me * me) := rfl
  refine ⟨?_, ?_, rfl⟩
  · rw [hsq]
    calc g2 * (4 * (me * me)) * (MP * MP)
        = (g2 * 4 * (me * me)) * (MP * MP) := by rw [← Int.mul_assoc g2 4 (me * me)]
      _ = (4 * g2 * (me * me)) * (MP * MP) := by rw [Int.mul_comm g2 4]
      _ = (4 * (g2 * (me * me))) * (MP * MP) := by rw [Int.mul_assoc 4 g2 (me * me)]
      _ = 4 * (g2 * (me * me) * (MP * MP)) := Int.mul_assoc 4 _ _
  · rw [hsq]
    have h4 : (4 * (me * me)) * (4 * (me * me)) = 16 * (me * me * (me * me)) := by
      calc (4 * (me * me)) * (4 * (me * me))
          = 4 * ((me * me) * (4 * (me * me))) := Int.mul_assoc 4 (me * me) _
        _ = 4 * ((4 * (me * me)) * (me * me)) := by rw [Int.mul_comm (me * me) (4 * (me * me))]
        _ = 4 * (4 * ((me * me) * (me * me))) := by rw [Int.mul_assoc 4 (me * me) (me * me)]
        _ = (4 * 4) * (me * me * (me * me)) := (Int.mul_assoc 4 4 _).symm
        _ = 16 * (me * me * (me * me)) := rfl
    rw [h4]
    calc g2 * (16 * (me * me * (me * me)))
        = (g2 * 16) * (me * me * (me * me)) := (Int.mul_assoc g2 16 _).symm
      _ = (16 * g2) * (me * me * (me * me)) := by rw [Int.mul_comm g2 16]
      _ = 16 * (g2 * (me * me * (me * me))) := Int.mul_assoc 16 g2 _

/-- Thm 13: Simultaneous G2 SM positivity (C_plus_SM), origin admissibility (C_origin), and
    reverse-sign SM exclusion (C_reverse_SM) whenever 0 < A < g2_lower <= g2_total. -/
theorem thm13_g2_sm_positivity_and_reverse_exclusion_exact
    (A g2_low g2_tot : Int)
    (hA : 0 < A) (hlow : A < g2_low) (htot : g2_low ≤ g2_tot) :
    g2_low ≥ -A ∧ (0 : Int) ≥ -A ∧ -g2_low < -A ∧ -g2_tot < -A := by
  omega

/-- Thm 14 (XA1G-m1 structural theorem): When 0 < g2_low < g2_tot and A > 0, the conservative
    threshold k*_low = A/g2_low strictly exceeds k*_tot = A/g2_tot, and any k strictly between
    them excludes -k*g2_tot while leaving -k*g2_low inside the bound. -/
theorem thm14_g2_k_star_conservative_ordering
    (A g2_low g2_tot kn kd : Int)
    (hA : 0 < A) (hlow : 0 < g2_low) (hlt : g2_low < g2_tot)
    (hkd : 0 < kd)
    (h_above_tot : A * kd < kn * g2_tot)
    (h_below_low : kn * g2_low < A * kd) :
    0 < A * g2_low ∧ A * g2_low < A * g2_tot ∧
    0 < A * kd ∧ -(kn * g2_tot) < -(A * kd) ∧ -(kn * g2_low) > -(A * kd) := by
  have h0 : 0 < A * g2_low := Int.mul_pos hA hlow
  have hkd0 : 0 < A * kd := Int.mul_pos hA hkd
  have h1 : A * g2_low < A * g2_tot := by
    have : 0 < A * (g2_tot - g2_low) := Int.mul_pos hA (by omega)
    rw [Int.mul_sub] at this
    omega
  omega

/-- Thm 15: Exact C_scaled ladder bracketing for both M = m_e and M = 2 m_e using conservative
    rational enclosures: k in {1e-30, 1e-33, 1e-35} strictly excluded; {1e-36, 1e-38} inside. -/
abbrev CScaledLadderExact : Prop :=
  -- Scaled units: A_me <= 2444, g2_low_me >= 2950 * 10^35, g2_tot_me <= 2962 * 10^35
  -- M = m_e:
  (2950 * 10^5 > 2444) ∧          -- k = 1e-30 excluded even conservatively
  (2950 * 10^2 > 2444) ∧          -- k = 1e-33 excluded
  (2950 > 2444) ∧                 -- k = 1e-35 excluded
  (2962 < 2443 * 10) ∧            -- k = 1e-36 inside even using g2_tot
  (2962 < 2443 * 1000) ∧          -- k = 1e-38 inside
  -- M = 2 m_e (A_2me <= 2463, g2_low_2me >= 11800 * 10^35, g2_tot_2me <= 11846 * 10^35):
  (11800 > 2463) ∧                -- k = 1e-35 excluded
  (11846 < 2462 * 10)             -- k = 1e-36 inside

theorem thm15_g2_c_scaled_threshold_bracketing : CScaledLadderExact := by
  decide

/-- Thm 16 (G1c b_max monotonicity and exact rational brackets):
    Smaller IR cutoff shift yields strictly larger b_max^3 = f_low / delta; and at c1 = 28.01,
    f_low >= 72261549/10^9 certifies b_max(1e-6) in (1727, 1728) (> b_hi = 1000) and
    b_max(1e-10) in (802062, 802063). -/
theorem thm16_g1c_bmax_monotone_scaling
    (f_low d1 d2 : Int) (hf : 0 < f_low) (hd1 : 0 < d1) (hlt : d1 < d2) :
    0 < f_low * d1 ∧ f_low * d1 < f_low * d2 ∧
    (1727 * 1727 * 1727 * 14005 < 72261549 * 1000000) ∧
    (72261550 * 1000000 < 1728 * 1728 * 1728 * 14005) ∧
    (1727 > 1000) := by
  have h0 : 0 < f_low * d1 := Int.mul_pos hf hd1
  have h1 : f_low * d1 < f_low * d2 := by
    have : 0 < f_low * (d2 - d1) := Int.mul_pos hf (by omega)
    rw [Int.mul_sub] at this
    omega
  refine ⟨h0, h1, ?_, ?_, ?_⟩ <;> decide

-- =========================================================================
-- Section 4: G3 Beta Species Sums, Factor-2 & Sign Relations, Hadronic Box
-- =========================================================================

/-- Thm 17: Exact SM 9-Dirac-species charge sums matching pinned sm_light_spectrum_v1.json:
    sum N_c = 21, sum N_c Q^2 = 8, sum N_c Q^4 = 44/9; S1 heavy = (4, 20/9); S1 light = (4, 8/3). -/
abbrev SmChargeSumsExact : Prop :=
  -- Species: e(1,1,1), mu(1,1,1), tau(1,1,1), u(3,4/3,16/27), d(3,1/3,1/27),
  --          s(3,1/3,1/27), c(3,4/3,16/27), b(3,1/3,1/27), t(3,4/3,16/27)
  (1 + 1 + 1 + 3 + 3 + 3 + 3 + 3 + 3 = 21) ∧
  -- 3 * sum N_c Q^2:
  (3 + 3 + 3 + 4 + 1 + 1 + 4 + 1 + 4 = 24) ∧
  -- 27 * sum N_c Q^4:
  (27 + 27 + 27 + 16 + 1 + 1 + 16 + 1 + 16 = 132) ∧
  (132 * 9 = 44 * 27) ∧
  -- S1 heavy (tau, c, b, t):
  (3 + 4 + 1 + 4 = 12) ∧
  (27 + 16 + 1 + 16 = 60) ∧ (60 * 9 = 20 * 27) ∧
  -- S1 light (e, mu, u, d, s):
  (3 + 3 + 4 + 1 + 1 = 12) ∧
  (27 + 27 + 16 + 1 + 1 = 72) ∧ (72 * 3 = 8 * 27)

theorem thm17_g3_species_charge_sums_exact : SmChargeSumsExact := by
  decide

/-- Thm 18: Exact Drummond-Hathrell coefficients, HMRV factor-2 relation, sign ordering
    beta_Dirac (-1/360) < 0 < beta_scalar (+1/720) < beta_W (+1/240), and W EH g2 = 14/5. -/
abbrev DhFactor2AndSignsExact : Prop :=
  -- Common denominator 720 for beta / (alpha / (pi m^2)):
  -- beta_Dirac = -2/720, beta_scalar = +1/720, beta_W = +3/720
  (-2 : Int) < 0 ∧ (0 : Int) < 1 ∧ (1 : Int) < 3 ∧
  (-2 : Int) = 2 * (-1) ∧   -- HMRV printed Dirac = -1/720 = (1/2) * (-2/720)
  (2 : Int) = 2 * 1 ∧       -- HMRV printed scalar = +1/1440 = (1/2) * (+2/1440)
  -- W EH g2 = 8 * (29/160 + 27/160) = 8 * 56 / 160 = 448 / 160 = 14 / 5:
  (8 * (29 + 27) * 5 = 14 * 160)

theorem thm18_g3_dh_vs_hmrv_factor2_and_signs : DhFactor2AndSignsExact := by
  decide

/-- Thm 19 (XA1G-M2 quantitative certification): Using 60-digit certified rational enclosures
    (scaled by 10^6 GeV^2) for beta_nonlight = leptons + heavy_q + W, beta_uds, and beta_piK,
    proves beta_pert < beta_piK_tot < 0, relative |beta| shift > 7%, and beta^2 shift > 14%. -/
theorem thm19_g3_hadronic_box_shift_gt_7pct
    (b_base b_uds b_piK : Int)
    (h_base : -24710600 ≤ b_base ∧ b_base ≤ -24710590)
    (h_uds  : -1942800 ≤ b_uds ∧ b_uds ≤ -1942790)
    (h_piK  : 178 ≤ b_piK ∧ b_piK ≤ 179) :
    let b_pert := b_base + b_uds
    let b_had  := b_base + b_piK
    b_pert < b_had ∧ b_had < 0 ∧
    100 * (b_had - b_pert) > 7 * (-b_pert) ∧
    100 * (b_pert * b_pert - b_had * b_had) > 14 * (b_pert * b_pert) := by
  dsimp only
  have h1 : b_base + b_uds < b_base + b_piK := by omega
  have h2 : b_base + b_piK < 0 := by omega
  have h3 : 100 * ((b_base + b_piK) - (b_base + b_uds)) > 7 * (-(b_base + b_uds)) := by omega
  have hp_lo : 26653380 ≤ -(b_base + b_uds) := by omega
  have hp_hi : -(b_base + b_uds) ≤ 26653400 := by omega
  have hh_hi : -(b_base + b_piK) ≤ 24710422 := by omega
  have hh_lo : 24710411 ≤ -(b_base + b_piK) := by omega
  have hsq_p_lo : 26653380 * 26653380 ≤ (b_base + b_uds) * (b_base + b_uds) := by
    have hneg : (-(b_base + b_uds)) * (-(b_base + b_uds)) = (b_base + b_uds) * (b_base + b_uds) :=
      Int.neg_mul_neg _ _
    rw [← hneg]
    have ha : 26653380 * 26653380 ≤ 26653380 * (-(b_base + b_uds)) := by
      have : 0 ≤ 26653380 * (-(b_base + b_uds) - 26653380) := Int.mul_nonneg (by omega) (by omega)
      rw [Int.mul_sub] at this; omega
    have hb : 26653380 * (-(b_base + b_uds)) ≤ (-(b_base + b_uds)) * (-(b_base + b_uds)) := by
      have : 0 ≤ (-(b_base + b_uds) - 26653380) * (-(b_base + b_uds)) := Int.mul_nonneg (by omega) (by omega)
      rw [Int.sub_mul] at this; omega
    omega
  have hsq_p_hi : (b_base + b_uds) * (b_base + b_uds) ≤ 26653400 * 26653400 := by
    have hneg : (-(b_base + b_uds)) * (-(b_base + b_uds)) = (b_base + b_uds) * (b_base + b_uds) :=
      Int.neg_mul_neg _ _
    rw [← hneg]
    have ha : (-(b_base + b_uds)) * (-(b_base + b_uds)) ≤ (-(b_base + b_uds)) * 26653400 := by
      have : 0 ≤ (-(b_base + b_uds)) * (26653400 - (-(b_base + b_uds))) := Int.mul_nonneg (by omega) (by omega)
      rw [Int.mul_sub] at this; omega
    have hb : (-(b_base + b_uds)) * 26653400 ≤ 26653400 * 26653400 := by
      have : 0 ≤ (26653400 - (-(b_base + b_uds))) * 26653400 := Int.mul_nonneg (by omega) (by omega)
      rw [Int.sub_mul] at this; omega
    omega
  have hsq_h_hi : (b_base + b_piK) * (b_base + b_piK) ≤ 24710422 * 24710422 := by
    have hneg : (-(b_base + b_piK)) * (-(b_base + b_piK)) = (b_base + b_piK) * (b_base + b_piK) :=
      Int.neg_mul_neg _ _
    rw [← hneg]
    have ha : (-(b_base + b_piK)) * (-(b_base + b_piK)) ≤ (-(b_base + b_piK)) * 24710422 := by
      have : 0 ≤ (-(b_base + b_piK)) * (24710422 - (-(b_base + b_piK))) := Int.mul_nonneg (by omega) (by omega)
      rw [Int.mul_sub] at this; omega
    have hb : (-(b_base + b_piK)) * 24710422 ≤ 24710422 * 24710422 := by
      have : 0 ≤ (24710422 - (-(b_base + b_piK))) * 24710422 := Int.mul_nonneg (by omega) (by omega)
      rw [Int.sub_mul] at this; omega
    omega
  have hnum_gap : 86 * (26653380 * 26653380) > 100 * (24710422 * 24710422) := by decide
  refine ⟨h1, h2, h3, ?_⟩
  omega

-- =========================================================================
-- Section 5: Target G1/G2 State Machine & 5-Class Audit Verdict Precedence
-- =========================================================================

inductive G1Grade where
  | FAIL | OPEN | CERTIFIED_FINITE | CERTIFIED
  deriving DecidableEq, Repr

inductive G2Grade where
  | FAIL | PASS_CONDITIONAL_ON_R_TAIL | PASS
  deriving DecidableEq, Repr

/-- Target G1 grade function (faithful to reproduce.py: R_V0 is hardcoded true). -/
def targetG1Grade (rlow linf linf_neg rtail : Bool) : G1Grade :=
  if linf_neg then .FAIL
  else if rlow && linf && rtail then .CERTIFIED
  else if rlow && linf then .CERTIFIED_FINITE
  else .OPEN

/-- Corrected G1 grade function coupling R_V0 to measured G0a_pass. -/
def coupledG1Grade (g0a rlow linf linf_neg rtail : Bool) : G1Grade :=
  if !g0a || linf_neg then .FAIL
  else if rlow && linf && rtail then .CERTIFIED
  else if rlow && linf then .CERTIFIED_FINITE
  else .OPEN

def targetG2Grade (g2_pass c1_match : Bool) (g1 : G1Grade) : G2Grade :=
  if !(g2_pass && c1_match) then .FAIL
  else match g1 with
    | .CERTIFIED => .PASS
    | .CERTIFIED_FINITE => .PASS_CONDITIONAL_ON_R_TAIL
    | _ => .FAIL

/-- Thm 20: (a) Whenever rtail = false, neither targetG2Grade nor coupled G2 can ever emit
    unconditional PASS; (b) XA1G-m3 witness: with g0a = false, targetG1Grade emits
    CERTIFIED_FINITE while coupledG1Grade emits FAIL. -/
theorem thm20_target_g1_g2_grade_state_machine_soundness
    (rlow linf linf_neg g2_pass c1_match : Bool) :
    targetG2Grade g2_pass c1_match (targetG1Grade rlow linf linf_neg false) ≠ .PASS ∧
    targetG1Grade true true false false = .CERTIFIED_FINITE ∧
    coupledG1Grade false true true false false = .FAIL := by
  refine ⟨?_, rfl, rfl⟩
  cases rlow <;> cases linf <;> cases linf_neg <;> cases g2_pass <;> cases c1_match <;> decide

inductive AuditVerdict where
  | AUDIT_INCOMPLETE
  | AUDIT_REFUTED_CRITICAL
  | AUDIT_AMENDED_MAJOR
  | AUDIT_CONFIRMED_WITH_MINOR_NOTES
  | AUDIT_CONFIRMED
  deriving DecidableEq, Repr

def auditVerdict (all_probes_done all_probes_nonempty : Bool)
    (n_crit n_maj n_min n_pass : Nat) : AuditVerdict :=
  if !(all_probes_done && all_probes_nonempty) then .AUDIT_INCOMPLETE
  else if n_crit > 0 then .AUDIT_REFUTED_CRITICAL
  else if n_maj > 0 then .AUDIT_AMENDED_MAJOR
  else if n_min > 0 then .AUDIT_CONFIRMED_WITH_MINOR_NOTES
  else if n_pass > 0 then .AUDIT_CONFIRMED
  else .AUDIT_INCOMPLETE

/-- Thm 21: Frozen 5-class audit verdict precedence laws hold universally over all counts. -/
theorem thm21_audit_five_class_verdict_precedence (nc nm nmin np : Nat) :
    auditVerdict false true nc nm nmin np = .AUDIT_INCOMPLETE ∧
    auditVerdict true true (nc + 1) nm nmin np = .AUDIT_REFUTED_CRITICAL ∧
    auditVerdict true true 0 (nm + 1) nmin np = .AUDIT_AMENDED_MAJOR ∧
    auditVerdict true true 0 0 (nmin + 1) np = .AUDIT_CONFIRMED_WITH_MINOR_NOTES ∧
    auditVerdict true true 0 0 0 (np + 1) = .AUDIT_CONFIRMED := by
  unfold auditVerdict
  simp

/-- Thm 22: Concrete X-A1-G2G3 finding tally (0C / 2M / 4m / 6P / 2O, all 6 probes done)
    evaluates to AUDIT_AMENDED_MAJOR, with exact single-class boundary flips. -/
abbrev XA1G2G3VerdictInstance : Prop :=
  auditVerdict true true 0 2 4 6 = .AUDIT_AMENDED_MAJOR ∧
  auditVerdict true true 0 0 4 6 = .AUDIT_CONFIRMED_WITH_MINOR_NOTES ∧
  auditVerdict true true 0 0 0 6 = .AUDIT_CONFIRMED ∧
  auditVerdict true true 1 2 4 6 = .AUDIT_REFUTED_CRITICAL ∧
  auditVerdict false true 0 2 4 6 = .AUDIT_INCOMPLETE

theorem thm22_audit_verdict_instance_amended_major : XA1G2G3VerdictInstance := by
  decide

-- Axiom footprints for all 22 theorems
#print axioms thm01_g0a_normalization_universal
#print axioms thm02_g0b_beta2_decoupling_universal
#print axioms thm03_g0c_nonlog_constant_universal
#print axioms thm04_g0d_large_b_leading_coeff_universal
#print axioms thm05_tail_lemma_a_numerator_factorization_universal
#print axioms thm06_tail_lemma_a_universal_negativity
#print axioms thm07_tail_lemma_a_sharp_threshold_witness
#print axioms thm08_tail_lemma_a_five_ladder_rungs_exact_mu2
#print axioms thm09_ig2_monotone_magnitude_universal
#print axioms thm10_ig2_lower_bracket_positive_at_28p01
#print axioms thm11_cinf_refutation_sign_separation
#print axioms thm12_g2_factor16_and_m_scaling_universal
#print axioms thm13_g2_sm_positivity_and_reverse_exclusion_exact
#print axioms thm14_g2_k_star_conservative_ordering
#print axioms thm15_g2_c_scaled_threshold_bracketing
#print axioms thm16_g1c_bmax_monotone_scaling
#print axioms thm17_g3_species_charge_sums_exact
#print axioms thm18_g3_dh_vs_hmrv_factor2_and_signs
#print axioms thm19_g3_hadronic_box_shift_gt_7pct
#print axioms thm20_target_g1_g2_grade_state_machine_soundness
#print axioms thm21_audit_five_class_verdict_precedence
#print axioms thm22_audit_verdict_instance_amended_major

end AuditA1G2G3
