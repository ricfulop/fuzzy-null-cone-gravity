/-
W51-XUNIFIED-DESERT-COSMO-R4 audit certificate (Wave 51 Track 10).

Pure Init, Lean 4.36.0: exact integer arithmetic only. Every rational is stored as a
scaled integer and every real power is removed by raising both sides to an integer power.

Group-theory table (independent of the audited lane): Weyl fermions, complex scalars and
real scalars in (SU(3) dim, SU(2) dim, 6 Y), GUT-normalised hypercharge C2_1 = (3/5) Y^2.
Scales: 360 b1, 12 b2, 12 b3 for one loop; 7200 b_ij for the pure-gauge two-loop matrix
(Machacek-Vaughn: Weyl 2 C2_j + (10/3) C(G_i) delta_ij, complex scalar 4 C2_j + (2/3)
C(G_i) delta_ij, real scalar 2 C2_j + (1/3) C(G_i) delta_ij, each times S_i).
-/

structure Fld where
  w : Int
  c : Int
  a : Int
  d3 : Int
  d2 : Int
  y6 : Int
  m : Int

/-- Weyl fermion: one-loop weight 4/6, two-loop weights c = 2 and a = 10/3. -/
def weyl (d3 d2 y6 m : Int) : Fld := ⟨4, 2, 10, d3, d2, y6, m⟩
/-- Complex scalar: one-loop weight 2/6, two-loop weights c = 4 and a = 2/3. -/
def cplx (d3 d2 y6 m : Int) : Fld := ⟨2, 4, 2, d3, d2, y6, m⟩
/-- Real scalar: one-loop weight 1/6, two-loop weights c = 2 and a = 1/3. -/
def rscal (d3 d2 y6 m : Int) : Fld := ⟨1, 2, 1, d3, d2, y6, m⟩

def t2 (f : Fld) : Int := if f.d2 = 2 then 1 else 0
def t3 (f : Fld) : Int := if f.d3 = 3 then 1 else 0

def sumL (g : Fld → Int) : List Fld → Int
  | [] => 0
  | f :: fs => g f + sumL g fs

/-- Three generations of Q, u^c, d^c, L, e^c, nu^c plus the complex Higgs doublet. -/
def smContent : List Fld :=
  [weyl 3 2 1 3, weyl 3 1 (-4) 3, weyl 3 1 2 3, weyl 1 2 (-3) 3, weyl 1 1 6 3,
   weyl 1 1 0 3, cplx 1 2 3 1]

/-- Real singlet S. -/
def singletS : Fld := rscal 1 1 0 1
/-- Complex PQ singlet as two real components. -/
def pqField : Fld := rscal 1 1 0 2
/-- Two Dirac D = four Weyl (3,1,-1/3) and conjugates. -/
def twoD : Fld := weyl 3 1 (-2) 4
/-- Two Dirac Q = four Weyl (3,2,1/6) and conjugates. -/
def twoQ : Fld := weyl 3 2 1 4
/-- One extra complex doublet (1,2,1/2). -/
def phiDoublet : Fld := cplx 1 2 3 1

inductive Phase where
  | SM
  | SM_S
  | SM_S_Phi1
  | SM_S_2D
  | SM_S_2D_Phi1
  | SM_S_2D_Phi1_Phi2
  | SM_S_2D_2Q_Phi1_Phi2
  | FULL_UV

def contentOf : Phase → List Fld
  | .SM => smContent
  | .SM_S => smContent ++ [singletS]
  | .SM_S_Phi1 => smContent ++ [singletS, phiDoublet]
  | .SM_S_2D => smContent ++ [singletS, twoD]
  | .SM_S_2D_Phi1 => smContent ++ [singletS, twoD, phiDoublet]
  | .SM_S_2D_Phi1_Phi2 => smContent ++ [singletS, twoD, phiDoublet, phiDoublet]
  | .SM_S_2D_2Q_Phi1_Phi2 => smContent ++ [singletS, twoD, twoQ, phiDoublet, phiDoublet]
  | .FULL_UV => smContent ++ [singletS, twoD, twoQ, pqField, phiDoublet, phiDoublet]

/-- 360 b1 = sum w (6Y)^2 d3 d2 m. -/
def b1x360 (l : List Fld) : Int := sumL (fun f => f.w * f.y6 * f.y6 * f.d3 * f.d2 * f.m) l
/-- 12 b2 = -88 + sum w t2 d3 m. -/
def b2x12 (l : List Fld) : Int := -88 + sumL (fun f => f.w * t2 f * f.d3 * f.m) l
/-- 12 b3 = -132 + sum w t3 d2 m. -/
def b3x12 (l : List Fld) : Int := -132 + sumL (fun f => f.w * t3 f * f.d2 * f.m) l

def bvec (p : Phase) : Int × Int × Int :=
  (b1x360 (contentOf p), b2x12 (contentOf p), b3x12 (contentOf p))

/-- 7200 times the per-field two-loop contribution c C2_j S_i + (a/3) C(G_i) S_i delta_ij. -/
def bijF (i j : Nat) (f : Fld) : Int :=
  let y2 := f.y6 * f.y6
  let p1 := y2 * f.d3 * f.d2 * f.m
  let p2 := t2 f * f.d3 * f.m
  let p3 := t3 f * f.d2 * f.m
  match i, j with
  | 1, 1 => 2 * f.c * p1 * y2
  | 1, 2 => 90 * f.c * p1 * t2 f
  | 1, 3 => 160 * f.c * p1 * t3 f
  | 2, 1 => 60 * f.c * p2 * y2
  | 2, 2 => 2700 * f.c * p2 * t2 f + 2400 * f.a * p2
  | 2, 3 => 4800 * f.c * p2 * t3 f
  | 3, 1 => 60 * f.c * p3 * y2
  | 3, 2 => 2700 * f.c * p3 * t2 f
  | 3, 3 => 4800 * f.c * p3 * t3 f + 3600 * f.a * p3
  | _, _ => 0

/-- 7200 times -34/3 C(G_i)^2 delta_ij. -/
def gaugeSelf : Nat → Nat → Int
  | 2, 2 => -326400
  | 3, 3 => -734400
  | _, _ => 0

def bij7200 (l : List Fld) (i j : Nat) : Int := gaugeSelf i j + sumL (bijF i j) l

def bmat (p : Phase) : List (List Int) :=
  [[bij7200 (contentOf p) 1 1, bij7200 (contentOf p) 1 2, bij7200 (contentOf p) 1 3],
   [bij7200 (contentOf p) 2 1, bij7200 (contentOf p) 2 2, bij7200 (contentOf p) 2 3],
   [bij7200 (contentOf p) 3 1, bij7200 (contentOf p) 3 2, bij7200 (contentOf p) 3 3]]

/-! One-loop pure-gauge coefficients, phase by phase, with the rational reading. -/

theorem oneLoop_SM :
    bvec Phase.SM = (1476, -38, -84) ∧
    (1476 : Int) * 10 = 41 * 360 ∧ (-38 : Int) * 6 = -19 * 12 ∧ (-84 : Int) = -7 * 12 := by
  decide

theorem oneLoop_SM_S : bvec Phase.SM_S = (1476, -38, -84) := by decide

/-- 21/5, -3, -7 -/
theorem oneLoop_SM_S_Phi1 : bvec Phase.SM_S_Phi1 = (1512, -36, -84) := by decide

/-- 139/30, -19/6, -17/3 -/
theorem oneLoop_SM_S_2D : bvec Phase.SM_S_2D = (1668, -38, -68) := by decide

/-- 71/15, -3, -17/3 -/
theorem oneLoop_SM_S_2D_Phi1 : bvec Phase.SM_S_2D_Phi1 = (1704, -36, -68) := by decide

/-- 29/6, -17/6, -17/3 -/
theorem oneLoop_SM_S_2D_Phi1_Phi2 : bvec Phase.SM_S_2D_Phi1_Phi2 = (1740, -34, -68) := by decide

/-- 51/10, 7/6, -3 -/
theorem oneLoop_SM_S_2D_2Q_Phi1_Phi2 : bvec Phase.SM_S_2D_2Q_Phi1_Phi2 = (1836, 14, -36) := by
  decide

/-- 51/10, 7/6, -3: the complex PQ singlet leaves every b_i unchanged. -/
theorem oneLoop_FULL_UV : bvec Phase.FULL_UV = (1836, 14, -36) := by decide

/-! Two-loop pure-gauge matrices (7200 b_ij). -/

/-- SM: (199/50, 27/10, 44/5; 9/10, 35/6, 12; 11/10, 9/2, -26). -/
theorem twoLoop_SM :
    bmat Phase.SM =
      [[28656, 19440, 63360], [6480, 42000, 86400], [7920, 32400, -187200]] ∧
    (28656 : Int) * 50 = 199 * 7200 ∧ (42000 : Int) * 6 = 35 * 7200 := by
  decide

/-- FULL_UV: (223/50, 51/10, 12; 17/10, 355/6, 28; 3/2, 21/2, 50). -/
theorem twoLoop_FULL_UV :
    bmat Phase.FULL_UV =
      [[32112, 36720, 86400], [12240, 426000, 201600], [10800, 75600, 360000]] ∧
    (426000 : Int) * 6 = 355 * 7200 ∧ (360000 : Int) = 50 * 7200 := by
  decide

/-! Central threshold ordering in GeV:
M_subS 5e7 < M_S 1e8 < M_Phi1 2e8 < M_D 2.294e8 < M_Phi2 8e8 < M_Q 2.753e9 < M_PQ 8.50e10. -/

theorem thresholdOrdering :
    (50000000 : Nat) < 100000000 ∧ (100000000 : Nat) < 200000000 ∧
    (200000000 : Nat) < 229400000 ∧ (229400000 : Nat) < 800000000 ∧
    (800000000 : Nat) < 2753000000 ∧ (2753000000 : Nat) < 85000000000 := by
  decide

/-! Fragmented equality temperature over M_Phi1: T_frag = 6.1382e8 GeV, M_Phi1 = 2.0e8 GeV
(both in units of 1e4 GeV). The energy-density ratio (T/M)^4 lies in (88, 89). -/

theorem fragEnergyMargin :
    (20000 : Nat) ^ 4 < 61382 ^ 4 ∧
    (88 : Nat) * 20000 ^ 4 < 61382 ^ 4 ∧ (61382 : Nat) ^ 4 < 89 * 20000 ^ 4 := by
  decide

/-! Delta N_eff = 3 (43 / (4 g))^(4/3) with g = G / 100. For a bound X = p / q,
Delta N_eff < X  iff  27 q^3 4300^4 < p^3 (4 G)^4  (cube both sides). -/

/-- (43/(4g))^4 is antitone in g: cross-multiplied, (4 g0)^4 <= (4 g)^4. -/
theorem dNeff_monotone (g0 g : Nat) (hg : g0 ≤ g) :
    4300 ^ 4 * (4 * g0) ^ 4 ≤ 4300 ^ 4 * (4 * g) ^ 4 :=
  Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.mul_le_mul_left 4 hg) 4)

/-- A cubed bound that holds at g0 holds for every g >= g0. -/
theorem dNeff_bound_transfer (p q g0 g : Nat)
    (h0 : 27 * q ^ 3 * 4300 ^ 4 < p ^ 3 * (4 * g0) ^ 4) (hle : g0 ≤ g) :
    27 * q ^ 3 * 4300 ^ 4 < p ^ 3 * (4 * g) ^ 4 :=
  Nat.lt_of_lt_of_le h0 (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (Nat.mul_le_mul_left 4 hle) 4))

/-- Delta N_eff(g*_s = 106.75) < 0.17 (frozen gate cap). -/
theorem dNeff_lt_017 : 27 * 100 ^ 3 * 4300 ^ 4 < 17 ^ 3 * (4 * 10675) ^ 4 := by decide

/-- Delta N_eff(g*_s = 106.75) < 0.28 (Planck 2018 + BAO 95% upper bound). -/
theorem dNeff_lt_028 : 27 * 100 ^ 3 * 4300 ^ 4 < 28 ^ 3 * (4 * 10675) ^ 4 := by decide

/-- For every g*_s >= 106.75, Delta N_eff < 0.17. -/
theorem dNeff_lt_017_all (g : Nat) (hg : 10675 ≤ g) :
    27 * 100 ^ 3 * 4300 ^ 4 < 17 ^ 3 * (4 * g) ^ 4 :=
  dNeff_bound_transfer 17 100 10675 g dNeff_lt_017 hg

/-- Exact brackets: 0.1405 < Delta N_eff(106.75) < 0.1406, 0.1388 < Delta N_eff(107.75) < 0.1389,
0.0939 < Delta N_eff(144.43) < 0.0940. -/
theorem dNeff_brackets :
    1405 ^ 3 * (4 * 10675) ^ 4 < 27 * 10000 ^ 3 * 4300 ^ 4 ∧
    27 * 10000 ^ 3 * 4300 ^ 4 < 1406 ^ 3 * (4 * 10675) ^ 4 ∧
    1388 ^ 3 * (4 * 10775) ^ 4 < 27 * 10000 ^ 3 * 4300 ^ 4 ∧
    27 * 10000 ^ 3 * 4300 ^ 4 < 1389 ^ 3 * (4 * 10775) ^ 4 ∧
    939 ^ 3 * (4 * 14443) ^ 4 < 27 * 10000 ^ 3 * 4300 ^ 4 ∧
    27 * 10000 ^ 3 * 4300 ^ 4 < 940 ^ 3 * (4 * 14443) ^ 4 := by
  decide

/-! Domain walls: T_ann = 1.05214e8 GeV, T_dom = 2.0609e5 GeV. -/

theorem wallRatioAboveTen : (10 : Nat) * 206090 < 105214000 := by decide

theorem wallRatioBracket : (510 : Nat) * 206090 < 105214000 ∧ (105214000 : Nat) < 511 * 206090 := by
  decide

/-! Frozen audit decision table (rules.order steps 2-5). -/

inductive Label where
  | VERIFIED
  | AMENDED
  | REFUTED
  | INVALID_AUDIT_FAIL_CLOSED
  deriving DecidableEq

def auditDecision (integrity core noncore : Bool) : Label :=
  if integrity then Label.INVALID_AUDIT_FAIL_CLOSED
  else if core then Label.REFUTED
  else if noncore then Label.AMENDED
  else Label.VERIFIED

theorem integrityDominates (c n : Bool) :
    auditDecision true c n = Label.INVALID_AUDIT_FAIL_CLOSED := by
  cases c <;> cases n <;> rfl

theorem coreDominatesNoncore (n : Bool) : auditDecision false true n = Label.REFUTED := by
  cases n <;> rfl

theorem noncoreOnlyAmends : auditDecision false false true = Label.AMENDED := rfl

theorem cleanVerifies : auditDecision false false false = Label.VERIFIED := rfl

theorem decisionExhaustive (i c n : Bool) :
    auditDecision i c n = Label.VERIFIED ∨ auditDecision i c n = Label.AMENDED ∨
    auditDecision i c n = Label.REFUTED ∨
    auditDecision i c n = Label.INVALID_AUDIT_FAIL_CLOSED := by
  cases i <;> cases c <;> cases n <;> decide

theorem verifiedIffClean (i c n : Bool) :
    auditDecision i c n = Label.VERIFIED ↔ (i = false ∧ c = false ∧ n = false) := by
  cases i <;> cases c <;> cases n <;> decide

theorem decisionSurjective (l : Label) : ∃ i c n : Bool, auditDecision i c n = l := by
  cases l
  · exact ⟨false, false, false, rfl⟩
  · exact ⟨false, false, true, rfl⟩
  · exact ⟨false, true, false, rfl⟩
  · exact ⟨true, false, false, rfl⟩

#print axioms oneLoop_SM
#print axioms oneLoop_SM_S
#print axioms oneLoop_SM_S_Phi1
#print axioms oneLoop_SM_S_2D
#print axioms oneLoop_SM_S_2D_Phi1
#print axioms oneLoop_SM_S_2D_Phi1_Phi2
#print axioms oneLoop_SM_S_2D_2Q_Phi1_Phi2
#print axioms oneLoop_FULL_UV
#print axioms twoLoop_SM
#print axioms twoLoop_FULL_UV
#print axioms thresholdOrdering
#print axioms fragEnergyMargin
#print axioms dNeff_monotone
#print axioms dNeff_bound_transfer
#print axioms dNeff_lt_017
#print axioms dNeff_lt_028
#print axioms dNeff_lt_017_all
#print axioms dNeff_brackets
#print axioms wallRatioAboveTen
#print axioms wallRatioBracket
#print axioms integrityDominates
#print axioms coreDominatesNoncore
#print axioms noncoreOnlyAmends
#print axioms cleanVerifies
#print axioms decisionExhaustive
#print axioms verifiedIffClean
#print axioms decisionSurjective
