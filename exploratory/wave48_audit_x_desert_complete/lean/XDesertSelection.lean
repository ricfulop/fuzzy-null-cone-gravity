/-!
W48-XDESERT Probe 2c: pure-Init Lean 4.36.0 certificate for the operator selection rules
audited in the W47 desert lane. No imports, no sorry.

Charges are integers: 6Y (hypercharge), 3B (baryon number) and L_tot (lepton number with
the flavon sigma carrying L = 2). Field order in every list:
  Q, uc, dc, L, ec, nuc, H, sig.
A field content is a list of net counts; a negative count is the Hermitian conjugate
(a right-handed spinor for the six fermion types).

Selection rules (integer Delta B of a colour singlet, Delta L_tot):
  U(1)_{B-L} x Z_3^lep : Delta B - Delta L = 0      and 3 | Delta L
  Z_6^{B-L}  x Z_3^lep : 6 | Delta B - Delta L      and 3 | Delta L
-/

namespace XDesertSelection

/-! ## T1: Z_6^{B-L} x Z_3^lep forces Delta B = 0 mod 3 -/

/-- T1. For all integers b, l: 6 | (b - l) and 3 | l imply 3 | b. -/
theorem t1_z6z3_dB_mod3 (b l : Int) (h6 : 6 ∣ b - l) (h3 : 3 ∣ l) : 3 ∣ b := by
  omega

/-- T1 corollary: Delta B is never +1, -1, +2 or -2 under Z_6^{B-L} x Z_3^lep
    (no proton decay, no n-nbar oscillation, at any operator dimension). -/
theorem t1_z6z3_dB_not_pm1_pm2 (b l : Int) (h6 : 6 ∣ b - l) (h3 : 3 ∣ l) :
    b ≠ 1 ∧ b ≠ -1 ∧ b ≠ 2 ∧ b ≠ -2 := by
  omega

/-- T1 sharpness: the conclusion cannot be strengthened to 6 | b, and Z_6 admits a
    Delta B = -3 content that U(1)_{B-L} forbids (Delta L = +3, so b - l = -6 ≠ 0). -/
theorem t1_sharp_z6_only_dB3 :
    ∃ b l : Int, 6 ∣ b - l ∧ 3 ∣ l ∧ b = -3 ∧ ¬ (6 ∣ b) ∧ b - l ≠ 0 :=
  ⟨-3, 3, by omega, by omega, rfl, by omega, by omega⟩

/-- T1 residual: post-VEV Delta(B - L) parity is even under Z_6^{B-L}. -/
theorem t1_z6_residual_BL_even (b l : Int) (h6 : 6 ∣ b - l) : 2 ∣ b - l := by
  omega

/-! ## T2: U(1)_{B-L} x Z_3^lep analogue -/

/-- T2. b = l and 3 | l imply 3 | b. -/
theorem t2_u1z3_dB_mod3 (b l : Int) (hBL : b = l) (h3 : 3 ∣ l) : 3 ∣ b := by
  omega

/-- T2 corollary: Delta B not in {+1, -1, +2, -2} under U(1)_{B-L} x Z_3^lep. -/
theorem t2_u1z3_dB_not_pm1_pm2 (b l : Int) (hBL : b = l) (h3 : 3 ∣ l) :
    b ≠ 1 ∧ b ≠ -1 ∧ b ≠ 2 ∧ b ≠ -2 := by
  omega

/-! ## T3: minimal-dimension lower bounds for |Delta B| = 3 -/

/-- Under Z_6^{B-L}, |Delta B| = 3 already forces 3 | Delta L (Delta L = 3 mod 6),
    so the Z_3^lep condition adds nothing to the T3 bound. -/
theorem t3_z3_implied (b l : Int) (hb : b = 3 ∨ b = -3) (h6 : 6 ∣ b - l) : 3 ∣ l := by
  omega

/-- T3 (integer abstraction over field counts). Let q be the number of quark fields
    (Q, uc, dc or conjugates; each |3B| = 1 and 2*dim = 3), nl the number of lepton
    fermion fields (L, ec, nuc or conjugates; each |L| = 1 and 2*dim = 3) and ns the number
    of sigma insertions (|L| = 2 and 2*dim = 2). Then |3 Delta B| <= q, |Delta L| <= nl + 2 ns,
    and Lorentz invariance needs q + nl even. Higgs fields, derivatives, field strengths and
    cancelled field/conjugate pairs carry no B or L and only add a nonnegative amount to
    2*dim, so the conclusion bounds 2*dim_UV >= 3q + 3nl + 2ns >= 32 and
    2*dim_postVEV >= 3q + 3nl >= 30. The abstraction keeps no hypercharge, SU(2), colour or
    Lorentz-parity condition beyond fermion-count parity; it is a lower bound only, and
    t3_sharp shows that it is attained. -/
theorem t3_min_dim_z6z3 (q nl ns : Nat) (b l : Int)
    (hb : b = 3 ∨ b = -3)
    (h6 : 6 ∣ b - l)
    (hq1 : 3 * b ≤ q) (hq2 : -(3 * b) ≤ q)
    (hl1 : l ≤ nl + 2 * ns) (hl2 : -l ≤ nl + 2 * ns)
    (hpar : (q + nl) % 2 = 0) :
    32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by
  omega

/-- T3 for U(1)_{B-L} x Z_3^lep (b = l): the same bounds. -/
theorem t3_min_dim_u1z3 (q nl ns : Nat) (b l : Int)
    (hb : b = 3 ∨ b = -3)
    (hBL : b = l)
    (hq1 : 3 * b ≤ q) (hq2 : -(3 * b) ≤ q)
    (hl1 : l ≤ nl + 2 * ns) (hl2 : -l ≤ nl + 2 * ns)
    (hpar : (q + nl) % 2 = 0) :
    32 ≤ 3 * q + 3 * nl + 2 * ns ∧ 30 ≤ 3 * q + 3 * nl := by
  omega

/-- T3 sharpness: q = 9, nl = 1, ns = 1, Delta B = Delta L = -3 meets every hypothesis
    with 2*dim_UV = 32 and 2*dim_postVEV = 30 (content sigma^dag (uc dc dc)^3 nuc). -/
theorem t3_sharp :
    ∃ q nl ns : Nat, ∃ b l : Int,
      b = -3 ∧ 6 ∣ b - l ∧ b - l = 0 ∧ 3 ∣ l ∧ 3 * b ≤ q ∧ -(3 * b) ≤ q ∧
      l ≤ nl + 2 * ns ∧ -l ≤ nl + 2 * ns ∧ (q + nl) % 2 = 0 ∧
      3 * q + 3 * nl + 2 * ns = 32 ∧ 3 * q + 3 * nl = 30 :=
  ⟨9, 1, 1, -3, -3, by decide⟩

/-! ## T4: exact charge sums for the witnesses -/

def y6 : List Int := [1, -4, 2, -3, 6, 0, 3, 0]
def b3 : List Int := [1, -1, -1, 0, 0, 0, 0, 0]
def lt : List Int := [0, 0, 0, 1, -1, -1, 0, 2]

def dot : List Int → List Int → Int
  | a :: as, c :: cs => a * c + dot as cs
  | _, _ => 0

def posSum : List Int → Int
  | [] => 0
  | a :: as => (if 0 < a then a else 0) + posSum as

def negSum : List Int → Int
  | [] => 0
  | a :: as => (if a < 0 then -a else 0) + negSum as

def absSum : List Int → Int
  | [] => 0
  | a :: as => (if a < 0 then -a else a) + absSum as

/-- Left-handed fermion count n_L (positive net counts among the six fermion types). -/
def nL (c : List Int) : Int := posSum (c.take 6)
/-- Right-handed fermion count n_R (conjugated fermions). -/
def nR (c : List Int) : Int := negSum (c.take 6)

/-- 2*dim under the design-gate rule: 3 per fermion, 2 per scalar, plus 2 for one
    derivative when n_L and n_R are both odd. -/
def twoDim (c : List Int) : Int :=
  3 * absSum (c.take 6) + 2 * absSum (c.drop 6) +
    (if nL c % 2 = 1 ∧ nR c % 2 = 1 then 2 else 0)

/-- W47 witness sigma^dag (uc dc dc)^3 nuc (stated UV dim 16, post-VEV 15). -/
def w16 : List Int := [0, 3, 6, 0, 0, 1, 0, -1]

/-- T4. Exact charge sums for the UV dim-16 witness: 6Y = 0, triality 0, 3B = 3 * (-3),
    Delta L_tot = -3 obeying both rule sets, n_L = 10 and n_R = 0 (no derivative),
    an even fermion count and 2*dim = 32 (post-VEV 2*dim = 30). -/
theorem t4_w16_charges :
    dot y6 w16 = 0 ∧ dot b3 w16 % 3 = 0 ∧ dot b3 w16 = 3 * (-3) ∧ dot lt w16 = -3 ∧
    dot b3 w16 / 3 - dot lt w16 = 0 ∧ dot lt w16 % 3 = 0 ∧
    (dot b3 w16 / 3 - dot lt w16) % 6 = 0 ∧
    nL w16 = 10 ∧ nR w16 = 0 ∧ absSum (w16.take 6) % 2 = 0 ∧
    twoDim w16 = 32 ∧ twoDim w16 - 2 * absSum (w16.drop 7) = 30 := by
  decide

/-- W47 witness sigma^dag (uc dc dc)^3 L^dag H^dag (stated UV dim 17, post-VEV 16). -/
def w17 : List Int := [0, 3, 6, -1, 0, 0, -1, -1]

/-- T4b. The W47 dim-17 witness is gauge- and selection-allowed, but n_L = 9 and n_R = 1
    are both odd, so the gate rule charges one derivative: 2*dim = 36 (UV dim 18,
    post-VEV dim 17), not the stated 34. -/
theorem t4b_w17_needs_derivative :
    dot y6 w17 = 0 ∧ dot b3 w17 = 3 * (-3) ∧ dot lt w17 = -3 ∧
    dot b3 w17 / 3 - dot lt w17 = 0 ∧ dot lt w17 % 3 = 0 ∧
    nL w17 = 9 ∧ nR w17 = 1 ∧ twoDim w17 = 36 := by
  decide

/-- Pure-SM-external (no nuc) Delta B = -3 content sigma^dag uc^4 dc^5 ec. -/
def wsm : List Int := [0, 4, 5, 0, 1, 0, 0, -1]

/-- T4c. A content without nuc reaches the same minimum as w16: 6Y = 0, Delta B = -3,
    Delta L_tot = -3 under both rule sets, n_L = 10, n_R = 0 and 2*dim = 32
    (post-VEV dim 15, one below W47's stated pure-SM dim 16). -/
theorem t4c_sm_only_dim16 :
    dot y6 wsm = 0 ∧ dot b3 wsm = 3 * (-3) ∧ dot lt wsm = -3 ∧
    dot b3 wsm / 3 - dot lt wsm = 0 ∧ dot lt wsm % 3 = 0 ∧
    nL wsm = 10 ∧ nR wsm = 0 ∧ twoDim wsm = 32 := by
  decide

/-! ## T5: Majorana perturbativity arithmetic for the N2 lead -/

/-- T5a. With M_3 = 3e12 GeV and <sigma> = 3e11 GeV, (M_3 / <sigma>)^2 = 100, so
    y_3^2 = (M_3 / (kappa <sigma>))^2 = 100 / kappa^2. -/
theorem t5_ratio_sq :
    (3000000000000 : Nat) * 3000000000000 = 100 * ((300000000000 : Nat) * 300000000000) := by
  decide

/-- T5b. For kappa^2 in {1, 2, 4}, y_3^2 = 100 / kappa^2 is 100, 50 or 25. -/
theorem t5_values (k2 y2 : Nat) (hk : k2 = 1 ∨ k2 = 2 ∨ k2 = 4) (hy : y2 * k2 = 100) :
    (k2 = 1 ∧ y2 = 100) ∨ (k2 = 2 ∧ y2 = 50) ∨ (k2 = 4 ∧ y2 = 25) := by
  rcases hk with h | h | h <;> subst h <;> omega

/-- T5c. Hypothesis (stated explicitly, not proved): pi < 22/7, written for a rational
    pi = pn / pd as 7 pn < 22 pd (this already forces pd > 0). Then for kappa^2 in {1, 2, 4}, y_3^2 = 100 / kappa^2
    exceeds 4 pi: 4 pn < y2 pd. Nat cross-multiplication only. -/
theorem t5_exceeds_four_pi (pn pd : Nat) (hpi : 7 * pn < 22 * pd)
    (k2 y2 : Nat) (hk : k2 = 1 ∨ k2 = 2 ∨ k2 = 4) (hy : y2 * k2 = 100) :
    4 * pn < y2 * pd := by
  rcases hk with h | h | h <;> subst h
  · have e : y2 = 100 := by omega
    subst e; omega
  · have e : y2 = 50 := by omega
    subst e; omega
  · have e : y2 = 25 := by omega
    subst e; omega

/-- T5d. The pi hypothesis is not vacuous: pi = 314/100 satisfies 7 pn < 22 pd with
    pn / pd >= 3.14. -/
theorem t5_pi_hyp_consistent :
    ∃ pn pd : Nat, 0 < pd ∧ 7 * pn < 22 * pd ∧ 314 * pd ≤ 100 * pn :=
  ⟨314, 100, by decide, by decide, by decide⟩

/-- T5e. The smallest value, y_3^2 = 25 at kappa^2 = 4, still exceeds the 4 pi bound
    88/7 by the margin 25 - 88/7 = 87/7 (in sevenths: 175 - 88 = 87). -/
theorem t5_margin : 25 * 7 - 88 * 1 = (87 : Int) ∧ 88 * 4 < 7 * 100 := by
  decide

end XDesertSelection
