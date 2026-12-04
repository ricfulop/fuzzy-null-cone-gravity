/-
Audit X22A certificates.  Lean 4.36.0, pure Init (no imports).

Scope (exactly what this file checks, all finite integer or rational arithmetic):
* Wilson lines: the 81 order-three torus elements commuting with SU(3) x SU(2), parametrised
  by the characters s (of the triplet T) and h (of the doublet H_u); spinor characters from the
  unique order-three lift (half = 2 mod 3) applied to the Spin(10) weights; the printed tables of
  hep-th/0512177 Eqs. (24) and (28); the cohomology module of Eq. (27); D5 roots.
* Charges: (6Y, 3(B-L)) read off from the weights; operator charges; the exhaustive search of
  colourless, charge-neutral states of 1, 45, 16, 16bar, 10 for nonzero 3(B-L); remnant-lattice
  facts.
* Topology: triple numbers of the Schoen cover, the index -27, Proposition-1 slopes at the
  published Kahler class, the printed-Eq.-(34) typo, Ext and moduli bookkeeping from published
  versus corrected pushdowns, the S17 c2 numbers, the hidden five-brane class and indices, and the
  exact one-loop FI witness of 22A.
Not covered: any algebraic geometry (cohomology modules, pushdowns, stability exhaustion, the
existence of the Serre bundles), the proton estimate, or any EFT matching.  The cohomology inputs
are hypotheses encoded as data.
-/

abbrev Ch := Int × Int

def red (c : Ch) : Ch := (c.1 % 3, c.2 % 3)
def cadd (a b : Ch) : Ch := red (a.1 + b.1, a.2 + b.2)
def cneg (a : Ch) : Ch := red (-a.1, -a.2)
def csc (k : Int) (a : Ch) : Ch := red (k * a.1, k * a.2)

def allChars : List Ch := [(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2)]
def lines81 : List (Ch × Ch) := allChars.flatMap (fun s => allChars.map (fun h => (s, h)))

/-- Weights of Spin(10) in doubled units: vector weights are +-2 e_i, spinor weights have
entries +-1 (16: even number of minus signs; 16bar: odd). -/
def signs5 : List (List Int) :=
  [1, -1].flatMap fun a => [1, -1].flatMap fun b => [1, -1].flatMap fun c =>
  [1, -1].flatMap fun d => [1, -1].map fun e => [a, b, c, d, e]
def minusCount (w : List Int) : Nat := (w.filter (fun x => decide (x < 0))).length
def spinor16 : List (List Int) := signs5.filter (fun w => minusCount w % 2 == 0)
def spinor16bar : List (List Int) := signs5.filter (fun w => minusCount w % 2 == 1)
def unit5 (i : Nat) (v : Int) : List Int := (List.range 5).map (fun j => if j == i then v else 0)
def vector10 : List (List Int) := (List.range 5).flatMap (fun i => [unit5 i 2, unit5 i (-2)])
def addW (a b : List Int) : List Int := List.zipWith (· + ·) a b
def isZeroW (w : List Int) : Bool := w.all (· == 0)
/-- D5 roots: sums of two distinct, non-opposite vector weights (still in doubled units). -/
def roots : List (List Int) :=
  ((List.range 10).flatMap fun p => (List.range 10).filterMap fun q =>
    if p < q then
      let w := addW (vector10.getD p []) (vector10.getD q [])
      if isZeroW w then none else some w
    else none)
def adjoint45 : List (List Int) := roots ++ List.replicate 5 [0, 0, 0, 0, 0]

/-- Character of the basis direction e_i: e_i (i < 3) has character -s, e_4, e_5 have h. -/
def basisChar (s h : Ch) (i : Nat) : Ch := if i < 3 then cneg s else h
/-- Unique order-3 lift: a weight with doubled entries d has character 2 * sum d_i b_i (mod 3). -/
def wchar (s h : Ch) (w : List Int) : Ch :=
  csc 2 ((List.range 5).foldl (fun acc i => cadd acc (csc (w.getD i 0) (basisChar s h i))) (0, 0))

def xOf (w : List Int) : Int := w.getD 0 0 + w.getD 1 0 + w.getD 2 0
def sixYOf (w : List Int) : Int := (3 * (w.getD 3 0 + w.getD 4 0) + 2 * xOf w) / 2

/-- Fields by (6Y, 3(B-L)). -/
def fQ : Ch := (1, 1)
def fu : Ch := (-4, -1)
def fd : Ch := (2, -1)
def fL : Ch := (-3, -3)
def fe : Ch := (6, 3)
def fN : Ch := (0, 3)
def fHu : Ch := (3, 0)
def fHd : Ch := (-3, 0)
def fT : Ch := (-2, -2)
def fTbar : Ch := (2, 2)
def spinorFields : List Ch := [fQ, fu, fd, fL, fe, fN]
def vectorFields : List Ch := [fHu, fHd, fT, fTbar]
def chargeOf (w : List Int) : Ch := (sixYOf w, xOf w)

def fieldChar (rep : List (List Int)) (s h : Ch) (f : Ch) : Ch :=
  match rep.find? (fun w => chargeOf w == f) with
  | some w => wchar s h w
  | none => (9, 9)
def table16 (l : Ch × Ch) : List Ch := spinorFields.map (fieldChar spinor16 l.1 l.2)
def table10 (l : Ch × Ch) : List Ch := vectorFields.map (fieldChar vector10 l.1 l.2)

/-- Every weight of a field carries the same character (the lift is well defined). -/
def wellDefined (l : Ch × Ch) : Bool :=
  spinor16.all (fun w => wchar l.1 l.2 w == fieldChar spinor16 l.1 l.2 (chargeOf w)) &&
  vector10.all (fun w => wchar l.1 l.2 w == fieldChar vector10 l.1 l.2 (chargeOf w))

theorem lift_well_defined : lines81.all wellDefined = true := by decide +kernel
theorem spinor_fields_complete : (spinor16.map chargeOf).all (spinorFields.contains ·) = true := by
  decide +kernel

/-- hep-th/0512177v3 Eq. (24) (spinor) and Eq. (28) (vector), in the order Q,u,d,L,e,N and
Hu,Hd,T,Tbar. -/
def printed16 : List Ch := [(1,2), (2,2), (2,0), (0,0), (0,2), (0,1)]
def printed10 : List Ch := [(0,2), (0,1), (2,2), (1,1)]

theorem printed16_realised_once : (lines81.filter (fun l => table16 l == printed16)).length = 1 := by
  decide +kernel
theorem printed10_realised_once : (lines81.filter (fun l => table10 l == printed10)).length = 1 := by
  decide +kernel
theorem printed_pair_never_joint :
    (lines81.filter (fun l => table16 l == printed16 && table10 l == printed10)).length = 0 := by
  decide +kernel
/-- The QQT component of 16.16.10: 2 q_Q + q_T = (1,0) for the printed tables. -/
theorem printed_QQT_sum : cadd (cadd (printed16.getD 0 (0,0)) (printed16.getD 0 (0,0)))
    (printed10.getD 2 (0,0)) = (1, 0) := by decide

/-- The cohomology module of Eq. (27) (H^1(wedge^2 V), cover; one copy each), self-conjugate. -/
def wedgeModule : List Ch := [(0,1), (0,2), (1,2), (2,1)]
def modes (c : Ch) : Nat := if wedgeModule.contains (cneg c) then 1 else 0
def unbroken (l : Ch × Ch) : Nat := (roots.filter (fun r => wchar l.1 l.2 r == (0, 0))).length
def mssmLine (l : Ch × Ch) : Bool :=
  let t := table10 l
  modes (t.getD 0 (9,9)) == 1 && modes (t.getD 1 (9,9)) == 1 &&
  modes (t.getD 2 (9,9)) == 0 && modes (t.getD 3 (9,9)) == 0 && unbroken l == 8

theorem module_self_conjugate : wedgeModule.all (fun c => wedgeModule.contains (cneg c)) = true := by
  decide
theorem sixteen_mssm_lines : (lines81.filter mssmLine).length = 16 := by decide +kernel

def vectorRetained : Ch × Ch := ((2,2), (0,2))     -- s = printed T, h = printed Hu
def canonical1203 : Ch × Ch := ((1,0), (0,1))      -- 1203.1325 translated (22A canonical control)
theorem vector_retained_is_printed10 : table10 vectorRetained = printed10 := by decide +kernel
theorem vector_retained_mssm : mssmLine vectorRetained = true := by decide +kernel
theorem vector_retained_spinor :
    table16 vectorRetained = [(2,2), (1,2), (1,0), (0,0), (0,2), (0,1)] := by decide +kernel
theorem canonical_mssm : mssmLine canonical1203 = true := by decide +kernel
/-- The line realising the printed spinor table has one triplet pair (T and Tbar modes). -/
def printed16Line : Ch × Ch := ((1,2), (0,2))
theorem printed16_line_is_it : table16 printed16Line = printed16 := by decide +kernel
theorem printed16_line_has_triplets :
    modes ((table10 printed16Line).getD 2 (9,9)) = 1 ∧ modes ((table10 printed16Line).getD 3 (9,9)) = 1 := by
  decide +kernel

/-! ## Charges, operators and the tier A search -/

def opX (fs : List Ch) : Int := (fs.map (·.2)).foldl (· + ·) 0
def opY (fs : List Ch) : Int := (fs.map (·.1)).foldl (· + ·) 0
theorem rpv_charges :
    (opY [fL, fQ, fd], opX [fL, fQ, fd]) = (0, -3) ∧ (opY [fL, fL, fe], opX [fL, fL, fe]) = (0, -3) ∧
    (opY [fu, fd, fd], opX [fu, fd, fd]) = (0, -3) ∧ (opY [fL, fHu], opX [fL, fHu]) = (0, -3) := by decide
theorem dressed_and_dim5_neutral :
    (opY [fN, fu, fd, fd], opX [fN, fu, fd, fd]) = (0, 0) ∧ (opY [fQ, fQ, fQ, fL], opX [fQ, fQ, fQ, fL]) = (0, 0) ∧
    (opY [fu, fu, fd, fe], opX [fu, fu, fd, fe]) = (0, 0) := by decide

/-- Colour-zero (d1 = d2 = d3) and Q_em = 0 (6 Q = 3 d4 + x = 0) states of 1 + 45 + 16 + 16bar + 10. -/
def neutralColourless (w : List Int) : Bool :=
  w.getD 0 0 == w.getD 1 0 && w.getD 1 0 == w.getD 2 0 && 3 * w.getD 3 0 + xOf w == 0
def allStates : List (List Int) := [[0,0,0,0,0]] ++ adjoint45 ++ spinor16 ++ spinor16bar ++ vector10
theorem neutral_states_odd_or_zero :
    (allStates.filter neutralColourless).all (fun w => xOf w == 0 || xOf w == 3 || xOf w == -3) = true := by
  decide +kernel
theorem no_even_nonzero_x :
    (allStates.filter neutralColourless).all (fun w => xOf w == 0 || xOf w % 2 != 0) = true := by
  decide +kernel

/-- With Higgs VEVs (2T3, 6Y, 3(B-L)) = (-1,3,0), (1,-3,0) and an even-charge field (0,0,6), the
RPV character (0,0,-3) is not in the VEV lattice (a Z2 remnant would survive); with the sneutrino
(0,0,3) or nu_L (1,-3,-3) it is. -/
theorem even_field_would_protect :
    ∀ a b c : Int, (-a + b, 3 * a - 3 * b, 6 * c) ≠ ((0 : Int), (0 : Int), (-3 : Int)) := by
  intro a b c h
  simp only [Prod.mk.injEq] at h
  omega
theorem sneutrino_allows : (-1 : Int) * 3 = -3 := by decide
theorem nuL_allows : ((1 : Int) - 1, (-3 : Int) + 3, (-3 : Int) - 0) = (0, 0, -3) := by decide

/-! ## Topology of the Schoen cover (basis tau1, tau2, phi) -/

abbrev V3 := Int × Int × Int
def tri (u v w : V3) : Int :=
  let (u0, u1, u2) := u
  let (v0, v1, v2) := v
  let (w0, w1, w2) := w
  3 * (u0*v0*w1 + u0*v1*w0 + u1*v0*w0) + 3 * (u0*v1*w1 + u1*v0*w1 + u1*v1*w0)
  + 9 * (u0*v1*w2 + u0*v2*w1 + u1*v0*w2 + u1*v2*w0 + u2*v0*w1 + u2*v1*w0)
def tau1 : V3 := (1, 0, 0)
def tau2 : V3 := (0, 1, 0)
def phiD : V3 := (0, 0, 1)
def lenW1 : Int := 3
def lenW2 : Int := 6
def Dtw : V3 := (-1, 1, 0)
def nDtw : V3 := (1, -1, 0)
/-- 6 ch3(V) = 2 D^3 - 6 len1 D.tau1^2 + 2 (-D)^3 - 6 len2 (-D).tau2^2. -/
def sixCh3 : Int :=
  2 * tri Dtw Dtw Dtw - 6 * lenW1 * tri Dtw tau1 tau1 + 2 * tri nDtw nDtw nDtw - 6 * lenW2 * tri nDtw tau2 tau2
theorem index_minus_27 : sixCh3 = 6 * (-27) := by decide

def omega36 : V3 := (6, 9, 3)
def prop1 : List V3 := [(-1,-2,2), (2,-2,-1), (2,-5,1), (-4,1,2), (-1,1,-1), (-2,2,0), (-2,-1,2), (1,-4,2), (1,-1,-1)]
theorem slopes_eq36 :
    prop1.map (fun d => tri d omega36 omega36) = [-621, -378, -702, -1512, -1269, -594, -918, -27, -675] := by decide
/-- Eq. (34) as printed is cubic in the Kahler parameters; it disagrees with the intersection
slope at (x1, x2, y) = (2, 1, 1) for O(tau1). -/
def slopePrinted (a x : V3) : Int :=
  let (a1, a2, b) := a
  let (x1, x2, y) := x
  3 * (x1 * x2 + 6 * y) * (a1 * x2 + a2 * x1) + x1 * x2 * (3 * a1 + 3 * a2 + 18 * b)
def slopeFixed (a x : V3) : Int :=
  let (a1, a2, b) := a
  let (x1, x2, y) := x
  3 * (x1 + x2 + 6 * y) * (a1 * x2 + a2 * x1) + x1 * x2 * (3 * a1 + 3 * a2 + 18 * b)
theorem eq34_printed_typo : slopePrinted (1,0,0) (2,1,1) ≠ tri (1,0,0) (2,1,1) (2,1,1) := by decide
theorem eq34_fixed (a1 a2 b x1 x2 y : Int) :
    slopeFixed (a1, a2, b) (x1, x2, y) = tri (a1, a2, b) (x1, x2, y) (x1, x2, y) := by
  simp only [slopeFixed, tri]; grind

/-! ## Extension groups and moduli (0602073 Eqs. 14, 15, 65, 66; 0512177 Eq. 30) -/

def h0P1 (d : Int) : Int := if d ≥ 0 then d + 1 else 0
def h1P1 (d : Int) : Int := if d ≤ -2 then -d - 1 else 0
def pushW1pub : List Int := List.replicate 6 (-1) ++ List.replicate 3 0 ++ List.replicate 3 1
def pushW1fix : List Int := List.replicate 3 (-1) ++ List.replicate 9 0
def pushW2 : List Int := List.replicate 6 (-1) ++ List.replicate 6 0
def extTot (pw1 : List Int) (f : Int → Int) : Int :=
  (pw1.flatMap fun d1 => pushW2.map fun d2 => f (-(d1 + 1) + d2)).foldl (· + ·) 0
theorem ext_published : extTot pushW1pub h0P1 = 9 * 4 ∧ extTot pushW1pub h1P1 = 9 * 8 := by decide +kernel
theorem ext_corrected : extTot pushW1fix h0P1 = 9 * 2 ∧ extTot pushW1fix h1P1 = 9 * 6 := by decide +kernel
theorem same_rank_and_degree :
    pushW1pub.length = pushW1fix.length ∧ pushW1pub.foldl (· + ·) 0 = pushW1fix.foldl (· + ·) 0 := by decide
/-- Moduli bound (Ext1(V2,V1) - 1) + h1(End V1) + h1(End V2) + Ext1(V1,V2), invariant parts. -/
theorem moduli_13_vs_9 : (4 - 1) + 1 + 1 + 8 = (13 : Int) ∧ (2 - 1) + 1 + 1 + 6 = (9 : Int) := by decide
/-- S17 numbers on dP9: (2h - f)^2 = -8, c2(W1(2h - f)) = 3 - 8 = -5, and removing |S| exceptional
sections gives c2 = |S| - 5, nonnegative only for |S| >= 5. -/
theorem s17_c2 : lenW1 + (2 * 2 * 1 - 2 * 2 * 1 * 3) = -5 := by decide
theorem s17_sections (k : Int) : lenW1 + (-8 + k) ≥ 0 ↔ k ≥ 5 := by
  simp only [lenW1]; omega
/-- chi(O(2h - 2f)) = 1 + D.(D - K)/2 = 1 + (-20 + 6)/2 = -6 with h0 = h2 = 0, so h1 = 6. -/
theorem s17_subline_chi : 1 + ((4 - 24) + 6) / 2 = (-6 : Int) := by decide

/-! ## Hidden L + L^-1 with c1(L) = tau1 + 2 tau2 + 3 phi (1301.6767) -/

def Lh : V3 := (1, 2, 3)
/-- Five-brane class W = c2(T) - c2(V) + c1(L)^2 paired with tau1, tau2, phi on the cover.
c2(T) = 12(tau1^2 + tau2^2); c2(V) = tau1^2 + 4 tau1 tau2 + 4 tau2^2. -/
def pairC2T (d : V3) : Int := 12 * tri tau1 tau1 d + 12 * tri tau2 tau2 d
def pairC2V (d : V3) : Int := tri tau1 tau1 d + 4 * tri tau1 tau2 d + 4 * tri tau2 tau2 d
def pairW (d : V3) : Int := pairC2T d - pairC2V d + tri Lh Lh d
theorem fivebrane_16_10_0 : (pairW tau1, pairW tau2, pairW phiD) = (9 * 16, 9 * 10, 9 * 0) := by decide
theorem bianchi_remainder_minus3 : pairC2T (1,1,1) - pairC2V (1,1,1) = -3 := by decide
theorem chi_L_8_and_58 :
    tri Lh Lh Lh = 9 * 42 ∧ pairC2T Lh = 9 * 12 ∧ 2 * 42 + 12 = 12 * 8 ∧ 2 * 8 * 42 + 2 * 12 = 12 * 58 := by
  decide

/-- Exact rational FI witness of 22A (a1, a2, lambda) = (109/100, 28/25, 62/125); quotient d_ijk =
cover triple / 9; W = (16, 10, 0).  Eq. (61) for a3, (56b) residual, (56c), (56d) margins. -/
def triQ (u v w : Rat × Rat × Rat) : Rat :=
  let (u0, u1, u2) := u
  let (v0, v1, v2) := v
  let (w0, w1, w2) := w
  (3 * (u0*v0*w1 + u0*v1*w0 + u1*v0*w0) + 3 * (u0*v1*w1 + u1*v0*w1 + u1*v1*w0)
  + 9 * (u0*v1*w2 + u0*v2*w1 + u1*v0*w2 + u1*v2*w0 + u2*v0*w1 + u2*v1*w0)) / 9
def lamFI : Rat := 62 / 125
def a1FI : Rat := 109 / 100
def a2FI : Rat := 28 / 25
def a3FI : Rat := (-2 * a1FI * a1FI - a2FI * a2FI - 24 * a1FI * a2FI - 108 * lamFI * lamFI - 108 * lamFI + 117)
  / (6 * (2 * a1FI + a2FI))
def kFI : Rat × Rat × Rat := (a1FI, a2FI, a3FI)
def LQ : Rat × Rat × Rat := (1, 2, 3)
def aW : Rat := 16 * a1FI + 10 * a2FI
def fiResidual : Rat := triQ LQ kFI kFI - (triQ LQ LQ LQ + 6 - (1/2 + lamFI) * (1/2 + lamFI) * 36)
def visMargin : Rat := triQ kFI kFI kFI
  - 3 * (-(8/3 * a1FI + 5/3 * a2FI + 4 * a3FI) + 2 * (a1FI + a2FI) - (1/2 - lamFI) * (1/2 - lamFI) * aW)
def hidMargin : Rat := triQ kFI kFI kFI
  - 3 * (triQ kFI LQ LQ + 2 * (a1FI + a2FI) - (1/2 + lamFI) * (1/2 + lamFI) * aW)
def wallsQ : List (Rat × Rat × Rat) := [(-1,-2,2), (2,-2,-1), (2,-5,1), (-4,1,2), (-1,1,-1), (-2,2,0),
  (-2,-1,2), (1,-4,2), (1,-1,-1)]
def wallSlopesQ : List Rat := wallsQ.map (fun d => 9 * triQ d kFI kFI)
theorem fi_witness_exact :
    a3FI = 163853 / 825000 ∧ fiResidual = 0 ∧ 0 < visMargin ∧ 0 < hidMargin ∧
    wallSlopesQ.all (fun v => decide (v < 0)) = true := by
  decide +kernel
theorem fi_margins_values : visMargin = 14838741 / 1953125 ∧ hidMargin = 503651 / 21484375 := by
  decide +kernel

#print axioms lift_well_defined
#print axioms spinor_fields_complete
#print axioms printed16_realised_once
#print axioms printed10_realised_once
#print axioms printed_pair_never_joint
#print axioms printed_QQT_sum
#print axioms module_self_conjugate
#print axioms sixteen_mssm_lines
#print axioms vector_retained_is_printed10
#print axioms vector_retained_mssm
#print axioms vector_retained_spinor
#print axioms canonical_mssm
#print axioms printed16_line_is_it
#print axioms printed16_line_has_triplets
#print axioms rpv_charges
#print axioms dressed_and_dim5_neutral
#print axioms neutral_states_odd_or_zero
#print axioms no_even_nonzero_x
#print axioms even_field_would_protect
#print axioms sneutrino_allows
#print axioms nuL_allows
#print axioms index_minus_27
#print axioms slopes_eq36
#print axioms eq34_printed_typo
#print axioms eq34_fixed
#print axioms ext_published
#print axioms ext_corrected
#print axioms same_rank_and_degree
#print axioms moduli_13_vs_9
#print axioms s17_c2
#print axioms s17_sections
#print axioms s17_subline_chi
#print axioms fivebrane_16_10_0
#print axioms bianchi_remainder_minus3
#print axioms chi_L_8_and_58
#print axioms fi_witness_exact
#print axioms fi_margins_values
