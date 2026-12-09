set_option warningAsError true

namespace Desert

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

-- The scalar and Dirac a_1, a_2 are the weak-field proper-time coefficients.
-- Use exact cross multiplication, with no floating-point arithmetic.
abbrev heisenbergG (a b d : Int) (n q : Int) : Prop := 8 * (a + b) * q = d * n
abbrev heisenbergF (a b d : Int) (n q : Int) : Prop := 8 * (a - b) * q = d * n

theorem scalar_g : heisenbergG 7 1 1440 2 45 := by decide
theorem scalar_f : heisenbergF 7 1 1440 1 30 := by decide
theorem scalar_beta : (-1 : Int) * 4 * 720 = -1 * 180 * 16 := by decide
theorem dirac_g : heisenbergG 4 7 360 11 45 := by decide
theorem dirac_f : heisenbergF 4 7 360 (-1) 15 := by decide
theorem dirac_beta : (2 : Int) * 4 * 360 = 1 * 180 * 16 := by decide

-- Use d_i T_i conventions for a Dirac multiplet: 4/3 T_i. Hypercharge is GUT
-- normalized. Q and D hypercharge Dynkin indices are 1/10 and 1/5.
theorem vectorlike_b1 : (2 : Int) * 4 * (1 + 2) * 5 = 4 * 3 * 10 := by decide
theorem vectorlike_b2 : (2 : Int) * 4 * 3 = 4 * 3 * 2 := by decide
theorem vectorlike_b3 : (2 : Int) * 4 * (2 + 1) = 4 * 3 * 2 := by decide

-- T and C are scaled by 60. Off-diagonal pieces are 4 T_i C_j.
-- Diagonal pieces add (20/3) C_A T_i. Scale by 3600 * 3.
def tQ : List Int := [6, 90, 60]
def tD : List Int := [12, 0, 30]
def cQ : List Int := [1, 45, 80]
def cD : List Int := [4, 0, 80]
def cAdj : List Int := [0, 120, 180]

def shiftB2 (i j : Nat) : Int :=
  let t := tQ[i]! + tD[i]!
  let product := tQ[i]! * cQ[j]! + tD[i]! * cD[j]!
  2 * (12 * product + (if i = j then 20 * cAdj[i]! * t else 0))

theorem vectorlike_b11 : shiftB2 0 0 = 1296 := by decide
theorem vectorlike_b12 : shiftB2 0 1 = 6480 := by decide
theorem vectorlike_b13 : shiftB2 0 2 = 34560 := by decide
theorem vectorlike_b21 : shiftB2 1 0 = 2160 := by decide
theorem vectorlike_b22 : shiftB2 1 1 = 529200 := by decide
theorem vectorlike_b23 : shiftB2 1 2 = 172800 := by decide
theorem vectorlike_b31 : shiftB2 2 0 = 4320 := by decide
theorem vectorlike_b32 : shiftB2 2 1 = 64800 := by decide
theorem vectorlike_b33 : shiftB2 2 2 = 820800 := by decide

theorem witness_post_vev : twoDim wsm - 2 * absSum (wsm.drop 7) = 30 := by decide

end Desert
