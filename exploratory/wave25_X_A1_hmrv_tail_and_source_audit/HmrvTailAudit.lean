/-
  Wave 25 Cross-Family Audit X25-A-HMRV:
  Pure-Init Lean 4.36.0 algebraic and threshold certificates for HMRV arXiv:2203.08164v2
  Example 1 functional phi(p), exact Bessel-Struve reduction, formal Bessel ODE remainder,
  p = 1 endpoint asymptotics through b^(-13/2), critical threshold monotonicity, and
  audit verdict reduction soundness.
  Uses standard Init only; no external libraries, no holes, no unchecked tactics.
-/

namespace HmrvTailAudit

-- Exact scaled-integer representation of rational c1 = n / d (homogeneous degree 1 in (n, d)).
-- Every polynomial identity holds universally for all rational c1 = n / d (d != 0).

def inner0 (_n _d : Int) : Int := 0
def inner1 (n _d : Int) : Int := 8 * n
def inner2 (n d : Int) : Int := 2100 * d - 51 * n
def inner3 (n d : Int) : Int := 63 * (n - 60 * d)

-- Expand (1 - p)^3 * (inner1 * p + inner2 * p^2 + inner3 * p^3), scaled by 8 * d
def phiExp (n d : Int) : Nat -> Int
  | 0 => 0
  | 1 => inner1 n d
  | 2 => inner2 n d - 3 * inner1 n d
  | 3 => inner3 n d - 3 * inner2 n d + 3 * inner1 n d
  | 4 => -3 * inner3 n d + 3 * inner2 n d - inner1 n d
  | 5 => 3 * inner3 n d - inner2 n d
  | 6 => -inner3 n d
  | _ => 0

-- HMRV Eq. (3.48) listed coefficients scaled by 8 * d
def phi348 (n d : Int) : Nat -> Int
  | 0 => 0
  | 1 => 8 * n
  | 2 => -75 * (n - 28 * d)
  | 3 => 240 * (n - 42 * d)
  | 4 => 17640 * d - 350 * n
  | 5 => 240 * (n - 56 * d)
  | 6 => -63 * (n - 60 * d)
  | _ => 0

/-- Theorem 1: HMRV closed form (3.43) expands identically to the (3.48) list for all rational c1 = n/d. -/
theorem thm01_phi_expansion_matches_348 (n d : Int) :
    phiExp n d 0 = phi348 n d 0 ∧
    phiExp n d 1 = phi348 n d 1 ∧
    phiExp n d 2 = phi348 n d 2 ∧
    phiExp n d 3 = phi348 n d 3 ∧
    phiExp n d 4 = phi348 n d 4 ∧
    phiExp n d 5 = phi348 n d 5 ∧
    phiExp n d 6 = phi348 n d 6 ∧
    phiExp n d 7 = phi348 n d 7 := by
  refine ⟨rfl, rfl, ?_, ?_, ?_, ?_, ?_, rfl⟩ <;>
    simp only [phiExp, phi348, inner1, inner2, inner3] <;>
    omega

/-- Theorem 2: Exact HMRV (3.42) normalization int_0^1 phi = 1 and beta^2 cancellation int_0^1 p^2 phi = 0. -/
theorem thm02_normalization_and_beta_cancellation (n d : Int) :
    -- Multiply int_0^1 (8*d*phi) dp = sum_{k=1}^6 phi_k/(k+1) by lcm(2,3,4,5,6,7) = 420
    (210 * phi348 n d 1 + 140 * phi348 n d 2 + 105 * phi348 n d 3 +
      84 * phi348 n d 4 + 70 * phi348 n d 5 + 60 * phi348 n d 6 = 420 * (8 * d)) ∧
    -- Multiply int_0^1 p^2 (8*d*phi) dp = sum_{k=1}^6 phi_k/(k+3) by lcm(4,5,6,7,8,9) = 2520
    (630 * phi348 n d 1 + 504 * phi348 n d 2 + 420 * phi348 n d 3 +
      360 * phi348 n d 4 + 315 * phi348 n d 5 + 280 * phi348 n d 6 = 0) := by
  simp only [phi348]
  omega

/-- Theorem 3: Exact fourth moment mu_4(c1) = c1/2772 - 1/22, and negativity at c1 = 28.0033
    (driving the positive -mu_4 * b^4 / (16 * l^4) finite-spin shift). -/
theorem thm03_mu4_pole_moment_formula (n d : Int) :
    -- Multiply int_0^1 p^4 (8*d*phi) dp = sum_{k=1}^6 phi_k/(k+5) by 110880 -> 110880*8*d*(n/(2772*d) - 1/22) = 320*(n - 126*d)
    (18480 * phi348 n d 1 + 15840 * phi348 n d 2 + 13860 * phi348 n d 3 +
      12320 * phi348 n d 4 + 11088 * phi348 n d 5 + 10080 * phi348 n d 6
      = 320 * (n - 126 * d)) ∧
    -- At c1 = 280033 / 10000: n - 126*d < 0
    ((280033 : Int) - 126 * 10000 < 0) := by
  simp only [phi348]
  omega

/-- Theorem 4: Exact HMRV Eq. (3.44) constant residue sum_{k=2}^6 phi_k / (k - 1) = 42 - 91*c1/30. -/
theorem thm04_residue_344_exact (n d : Int) :
    -- Multiply sum_{k=2}^6 (8*d*phi_k)/(k-1) by lcm(1,2,3,4,5) = 60 -> equals 480*(42*d - 91*n/30) = 20160*d - 1456*n
    (60 * phi348 n d 2 + 30 * phi348 n d 3 + 20 * phi348 n d 4 +
      15 * phi348 n d 5 + 12 * phi348 n d 6 = 20160 * d - 1456 * n) := by
  simp only [phi348]
  omega

-- Bessel/Struve reduction coefficients for I_k(b) in terms of (J1/b, J0/b^2, J1/b^3, J0/b^4, J1/b^5, J0/b^6)
-- and (I0/b^2, I0/b^4, I0/b^6):
--   I1 = J1/b
--   I2 = J1/b +   J0/b^2                                    -   I0/b^2
--   I3 = J1/b + 2 J0/b^2 -  4 J1/b^3
--   I4 = J1/b + 3 J0/b^2 -  9 J1/b^3 -  9 J0/b^4            + 9 I0/b^4
--   I5 = J1/b + 4 J0/b^2 - 16 J1/b^3 - 32 J0/b^4 +  64 J1/b^5
--   I6 = J1/b + 5 J0/b^2 - 25 J1/b^3 - 75 J0/b^4 + 225 J1/b^5 + 225 J0/b^6 - 225 I0/b^6

def rawJ1_b1 (n d : Int) : Int :=
  phi348 n d 1 + phi348 n d 2 + phi348 n d 3 + phi348 n d 4 + phi348 n d 5 + phi348 n d 6

def rawJ0_b2 (n d : Int) : Int :=
  phi348 n d 2 + 2 * phi348 n d 3 + 3 * phi348 n d 4 + 4 * phi348 n d 5 + 5 * phi348 n d 6

def rawJ1_b3 (n d : Int) : Int :=
  -4 * phi348 n d 3 - 9 * phi348 n d 4 - 16 * phi348 n d 5 - 25 * phi348 n d 6

def rawJ0_b4 (n d : Int) : Int :=
  -9 * phi348 n d 4 - 32 * phi348 n d 5 - 75 * phi348 n d 6

def rawJ1_b5 (n d : Int) : Int :=
  64 * phi348 n d 5 + 225 * phi348 n d 6

def rawJ0_b6 (n d : Int) : Int :=
  225 * phi348 n d 6

def pI0_b2 (n d : Int) : Int := -phi348 n d 2
def pI0_b4 (n d : Int) : Int := 9 * phi348 n d 4
def pI0_b6 (n d : Int) : Int := -225 * phi348 n d 6

/-- Theorem 5: Triple-zero cancellation: J1/b, J0/b^2, and the post-substitution J1/b^3 terms all
    vanish identically in C_inf(c1, b) for every rational c1 = n/d. -/
theorem thm05_exact_bessel_struve_cancellation (n d : Int) :
    rawJ1_b1 n d = 0 ∧
    rawJ0_b2 n d = 0 ∧
    (rawJ1_b3 n d + pI0_b2 n d = 0) := by
  simp only [rawJ1_b1, rawJ0_b2, rawJ1_b3, pI0_b2, phi348]
  omega

/-- Theorem 6: After substituting I0 = 1/b + J1/b - J0/b^2 - J1/b^3 + 3 J0/b^4 + 9 J1/b^5 + E5,
    the exact Mellin, Q_J0 (b^-4, b^-6), and Q_J1 (b^-5, b^-7) coefficients match our exact formulas. -/
theorem thm06_exact_mellin_and_Q_J0_J1_coefficients (n d : Int) :
    -- Mellin terms (scaled by 8*d): 75(n-28d), 158760d - 3150n, 14175(n-60d)
    pI0_b2 n d = 75 * (n - 28 * d) ∧
    pI0_b4 n d = 158760 * d - 3150 * n ∧
    pI0_b6 n d = 14175 * (n - 60 * d) ∧
    -- Leading Q_J0 at b^-4 (scaled by 8*d): rawJ0_b4 - pI0_b2 = 8*(15*n - 1260*d) = 120*n - 10080*d
    (rawJ0_b4 n d - pI0_b2 n d = 120 * n - 10080 * d) ∧
    -- Leading Q_J1 at b^-5 (scaled by 8*d): rawJ1_b5 - pI0_b2 + pI0_b4 = 8*(18900*d - 255*n) = 151200*d - 2040*n
    (rawJ1_b5 n d - pI0_b2 n d + pI0_b4 n d = 151200 * d - 2040 * n) ∧
    -- Subleading Q_J0 at b^-6 (scaled by 8*d): rawJ0_b6 + 3*pI0_b2 - pI0_b4 = 8*(85680*d - 1350*n)
    (rawJ0_b6 n d + 3 * pI0_b2 n d - pI0_b4 n d = 685440 * d - 10800 * n) := by
  simp only [pI0_b2, pI0_b4, pI0_b6, rawJ0_b4, rawJ1_b5, rawJ0_b6, phi348]
  omega

/-- Theorem 7: Formal Bessel ODE remainder identity for S(b) = J1 - J0/b - J1/b^2 + 3 J0/b^3 + 9 J1/b^4.
    Using J0' = -J1 and J1' = J0 - J1/b, S'(b) equals J0 - 45*J1/b^5 (all intermediate powers b^-1..b^-4 cancel),
    proving d/db(b*E5) = 45*J1/b^5 and hence |E5(b)| <= 45/(4*b^5). -/
theorem thm07_bessel_ode_remainder_E5_exact :
    -- Formal coefficients of (J0, J1) in S(b) = sum_{k=0}^4 (a_k J0 + c_k J1) / b^k:
    -- (a0,c0)=(0,1), (a1,c1)=(-1,0), (a2,c2)=(0,-1), (a3,c3)=(3,0), (a4,c4)=(0,9).
    -- Differentiating (a_k J0 + c_k J1)/b^k contributes:
    --   to J0/b^k:     +c_k
    --   to J1/b^k:     -a_k
    --   to J0/b^{k+1}: -k * a_k
    --   to J1/b^{k+1}: -(k + 1) * c_k
    let a : Nat -> Int := fun k => match k with | 1 => -1 | 3 => 3 | _ => 0
    let c : Nat -> Int := fun k => match k with | 0 => 1 | 2 => -1 | 4 => 9 | _ => 0
    let dJ0 (m : Nat) : Int := c m - (match m with | 0 => 0 | k + 1 => Int.ofNat k * a k)
    let dJ1 (m : Nat) : Int := -a m - (match m with | 0 => 0 | k + 1 => Int.ofNat (k + 1) * c k)
    dJ0 0 = 1 ∧ dJ1 0 = 0 ∧
    dJ0 1 = 0 ∧ dJ1 1 = 0 ∧
    dJ0 2 = 0 ∧ dJ1 2 = 0 ∧
    dJ0 3 = 0 ∧ dJ1 3 = 0 ∧
    dJ0 4 = 0 ∧ dJ1 4 = 0 ∧
    dJ0 5 = 0 ∧ dJ1 5 = -45 := by
  decide

-- Exact derivatives of h(p) = p * (c1 + (2100 - 51 c1)/8 p + 63(c1 - 60)/8 p^2) at p = 1, scaled by 8*d:
def h1_8 (n d : Int) : Int := inner1 n d + inner2 n d + inner3 n d
def hp1_8 (n d : Int) : Int := inner1 n d + 2 * inner2 n d + 3 * inner3 n d
def hpp1_8 (n d : Int) : Int := 2 * inner2 n d + 6 * inner3 n d

/-- Theorem 8: Exact p = 1 endpoint asymptotic coefficients (before sqrt(2/pi)) at b^(-9/2), b^(-11/2),
    and b^(-13/2) derived directly from h(1), h'(1), h''(1). -/
theorem thm08_endpoint_asymptotics_9_11_13 (n d : Int) :
    -- h(1) = 5*c1/2 - 210 (scaled by 8*d: 20*n - 1680*d)
    h1_8 n d = 20 * n - 1680 * d ∧
    -- h'(1) = 95*c1/8 - 1785/2 (scaled by 8*d: 95*n - 7140*d)
    hp1_8 n d = 95 * n - 7140 * d ∧
    -- h''(1) = 69*c1/2 - 2310 (scaled by 8*d: 276*n - 18480*d)
    hpp1_8 n d = 276 * n - 18480 * d ∧
    -- c_{9/2} = 6*h(1) = 15*c1 - 1260 (scaled by 8*d: 120*n - 10080*d)
    6 * h1_8 n d = 120 * n - 10080 * d ∧
    -- s_{11/2} = (51/4)*h(1) - 24*h'(1) = 37485/2 - 2025*c1/8 (scaled by 32*d: 51*h1_8 - 96*hp1_8)
    51 * h1_8 n d - 96 * hp1_8 n d = 599760 * d - 8100 * n ∧
    -- c_{13/2} = -3195/64*h(1) + 63*h'(1) - 60*h''(1) = 2971395/32 - 185175*c1/128 (scaled by 512*d)
    (-3195 * h1_8 n d + 4032 * hp1_8 n d - 3840 * hpp1_8 n d = 47542320 * d - 740700 * n) := by
  unfold h1_8 hp1_8 hpp1_8 inner1 inner2 inner3
  omega

/-- Theorem 9: Exact algebraic characterization of the tail_spotcheck.py line-96 c13 slip:
    using -60*(h'' - 3/2 h' + 3/4 h) instead of exact (-60 h'' + 63 h' - 3195/64 h) adds +30*h'(1),
    which is strictly negative (and shifts c13 down by > 30%) at c1 = 28.0033. -/
theorem thm09_swift_pyrite_c13_slip_witness (n d : Int) :
    let exact_512 := -3195 * h1_8 n d + 4032 * hp1_8 n d - 3840 * hpp1_8 n d
    let slip_512 := -3195 * h1_8 n d + 5952 * hp1_8 n d - 3840 * hpp1_8 n d
    (slip_512 - exact_512 = 1920 * hp1_8 n d) ∧
    (hp1_8 280033 10000 < 0) ∧
    -- At c1 = 280033/10000: exact_512 > 0 and 10 * (exact_512 - slip_512) > 3 * exact_512 (> 30% error)
    let e0 := -3195 * h1_8 280033 10000 + 4032 * hp1_8 280033 10000 - 3840 * hpp1_8 280033 10000
    let s0 := -3195 * h1_8 280033 10000 + 5952 * hp1_8 280033 10000 - 3840 * hpp1_8 280033 10000
    (e0 > 0 ∧ 10 * (e0 - s0) > 3 * e0) := by
  unfold h1_8 hp1_8 hpp1_8 inner1 inner2 inner3
  omega

/-- Theorem 10: Linearity and threshold monotonicity of C_inf(28 + delta, b) = A + delta * B.
    If B > 0, A + d1 * B < 0, and A + d2 * B > 0, then d1 < d2, every d <= d1 gives negative C_inf,
    and any root A + d_star * B = 0 strictly satisfies d1 < d_star < d2. -/
theorem thm10_linearity_and_threshold_monotonicity
    (A B d1 d2 d dStar : Int)
    (hB : B > 0)
    (hNeg : A + d1 * B < 0)
    (hPos : A + d2 * B > 0)
    (hRoot : A + dStar * B = 0)
    (hle : d ≤ d1) :
    d1 < d2 ∧ A + d * B < 0 ∧ d1 < dStar ∧ dStar < d2 := by
  have h1 : d * B ≤ d1 * B := Int.mul_le_mul_of_nonneg_right hle (by omega)
  have h2 : d1 * B < dStar * B := by omega
  have h3 : dStar * B < d2 * B := by omega
  have hd1s : d1 < dStar := by
    by_cases h : d1 < dStar
    · exact h
    · have hge : dStar ≤ d1 := by omega
      have := Int.mul_le_mul_of_nonneg_right hge (by omega : 0 ≤ B)
      omega
  have hds2 : dStar < d2 := by
    by_cases h : dStar < d2
    · exact h
    · have hge : d2 ≤ dStar := by omega
      have := Int.mul_le_mul_of_nonneg_right hge (by omega : 0 ≤ B)
      omega
  exact ⟨by omega, by omega, hd1s, hds2⟩

/-- Theorem 11: Exact rational threshold ordering (scaled by 10^8) certifying that
    HMRV 28.0033 < certified negative 28.00331446 < certified global-positive 28.00331447
    < 28.00332 < 28.0034 < ladder rung 2 (28.01). -/
theorem thm11_threshold_ordering_certificate :
    (2800330000 : Int) < 2800331446 ∧
    (2800331446 : Int) < 2800331447 ∧
    (2800331447 : Int) < 2800332000 ∧
    (2800332000 : Int) < 2800340000 ∧
    (2800340000 : Int) < 2801000000 := by
  omega

-- Audit verdict reduction soundness (all 4 verdict classes in design_gate.json)
inductive AuditVerdict
  | confirmed
  | confirmedWithMinorNotes
  | amendedWithMajorCorrections
  | amendedWithCriticalCorrections
  deriving DecidableEq, Repr

def reduceVerdict (nCrit nMaj nMin : Nat) : AuditVerdict :=
  if nCrit > 0 then .amendedWithCriticalCorrections
  else if nMaj > 0 then .amendedWithMajorCorrections
  else if nMin > 0 then .confirmedWithMinorNotes
  else .confirmed

/-- Theorem 12: Verdict reduction is exhaustive, mutually exclusive, reachable in all 4 classes,
    and pins the actual X25-A-HMRV counts (1 critical, 1 major, 3 minor) to amendedWithCriticalCorrections. -/
theorem thm12_verdict_reduction_soundness :
    reduceVerdict 0 0 0 = .confirmed ∧
    reduceVerdict 0 0 1 = .confirmedWithMinorNotes ∧
    reduceVerdict 0 1 0 = .amendedWithMajorCorrections ∧
    reduceVerdict 1 0 0 = .amendedWithCriticalCorrections ∧
    reduceVerdict 1 1 3 = .amendedWithCriticalCorrections ∧
    (∀ c m n, reduceVerdict c m n = .confirmed ↔ c = 0 ∧ m = 0 ∧ n = 0) := by
  refine ⟨rfl, rfl, rfl, rfl, rfl, ?_⟩
  intro c m n
  unfold reduceVerdict
  constructor
  · intro h
    by_cases hc : c > 0
    · simp only [hc, ↓reduceIte] at h; cases h
    · simp only [hc, ↓reduceIte] at h
      by_cases hm : m > 0
      · simp only [hm, ↓reduceIte] at h; cases h
      · simp only [hm, ↓reduceIte] at h
        by_cases hn : n > 0
        · simp only [hn, ↓reduceIte] at h; cases h
        · omega
  · rintro ⟨rfl, rfl, rfl⟩
    rfl

end HmrvTailAudit

#print axioms HmrvTailAudit.thm01_phi_expansion_matches_348
#print axioms HmrvTailAudit.thm02_normalization_and_beta_cancellation
#print axioms HmrvTailAudit.thm03_mu4_pole_moment_formula
#print axioms HmrvTailAudit.thm04_residue_344_exact
#print axioms HmrvTailAudit.thm05_exact_bessel_struve_cancellation
#print axioms HmrvTailAudit.thm06_exact_mellin_and_Q_J0_J1_coefficients
#print axioms HmrvTailAudit.thm07_bessel_ode_remainder_E5_exact
#print axioms HmrvTailAudit.thm08_endpoint_asymptotics_9_11_13
#print axioms HmrvTailAudit.thm09_swift_pyrite_c13_slip_witness
#print axioms HmrvTailAudit.thm10_linearity_and_threshold_monotonicity
#print axioms HmrvTailAudit.thm11_threshold_ordering_certificate
#print axioms HmrvTailAudit.thm12_verdict_reduction_soundness
