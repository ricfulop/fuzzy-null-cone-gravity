/-
Wave 25 lane C1: arithmetic certificate (Lean 4.36.0, pure Init, no imports).
Classes on S = dP2 are triples (a, b1, b2) meaning a h - b1 E1 - b2 E2.
Rational flux data are scaled to integers: chirality rows by 5, the solution by 1123,
G4^2 by 10 * 1123^2, the inverse Cartan matrix by 5.
-/

def dot2 (x y : Int × Int × Int) : Int :=
  x.1 * y.1 - x.2.1 * y.2.1 - x.2.2 * y.2.2

def hc  : Int × Int × Int := (0, 1, -1)     -- c = E2 - E1 (sign convention of p4_global)
def T10 : Int × Int × Int := (2, 1, 1)      -- 10 curve, Kbar|_S
def B0  : Int × Int × Int := (5, 2, 2)      -- beta0|_S
def G1  : Int × Int × Int := (8, 3, 3)      -- gamma1|_S
def CH  : Int × Int × Int := (13, 5, 5)     -- Higgs curve
def C1  : Int × Int × Int := (0, -1, 0)     -- E1
def C2  : Int × Int × Int := (13, 6, 5)
def M5  : Int × Int × Int := (8, 3, 3)      -- 5bar_M curve
def KS  : Int × Int × Int := (-3, -1, -1)   -- K_S

/-- P2 lemma, arithmetic part: c is a (-2) root orthogonal to K_S and to every restricted curve,
and the split gives opposite hypercharge degrees on C1 and C2. -/
theorem hypercharge_root : dot2 hc hc = -2 ∧ dot2 hc KS = 0 := by decide
theorem restricted_curves_blind : dot2 hc T10 = 0 ∧ dot2 hc CH = 0 ∧ dot2 hc M5 = 0 := by decide
theorem split_degrees : dot2 hc C1 = 1 ∧ dot2 hc C2 = -1 := by decide
theorem split_sums : C1.1 + C2.1 = CH.1 ∧ C1.2.1 + C2.2.1 = CH.2.1 ∧ C1.2.2 + C2.2.2 = CH.2.2 := by decide

/-- P4b incidences on the dP2 witness. -/
theorem yukawa_counts :
    dot2 T10 B0 = 6 ∧ dot2 T10 G1 = 10 ∧ dot2 T10 CH = 16 ∧ dot2 T10 C1 = 1 ∧
    dot2 C1 C2 = 6 ∧ dot2 CH M5 = 74 ∧ dot2 C1 M5 = 3 := by decide

/-- P5.2: chi(Y4) = 3294 is divisible by 6 and chi/24 = 549/4 is not an integer. -/
theorem euler_facts : 3294 % 6 = 0 ∧ 3294 % 24 = 6 ∧ 3294 = 6 * 549 := by decide

/-- P5.3 vertical no-go (rows scaled by 5): chi_H(C1) = 3y, chi_H(C2) = 26x + 8y. Both zero forces
the flux to vanish, hence chi(10) = 2x - 21y = 0. Determinant -78 (i.e. -78/25). -/
theorem vertical_no_go (x y : Int) (h1 : 0 * x + 3 * y = 0) (h2 : 26 * x + 8 * y = 0) :
    2 * x - 21 * y = 0 := by omega
theorem vertical_det : (0 : Int) * 8 - 3 * 26 = -78 := by decide

/-- Inverse Cartan matrix of SU(5) times 5: min(i,j) (5 - max(i,j)). -/
def cinv5 (i j : Nat) : Int := (Int.ofNat (min i j)) * (5 - Int.ofNat (max i j))

def bil5 (u v : List Int) : Int :=
  (List.range 4).foldl (fun acc i =>
    (List.range 4).foldl (fun acc2 j =>
      acc2 + u.getD i 0 * cinv5 (i + 1) (j + 1) * v.getD j 0) acc) 0

def eHa  : List Int := [1, -1, 0, 0]
def e10b : List Int := [1, -1, 0, 1]
def eMa  : List Int := [0, 0, -1, 1]

/-- P5.4 local numbers (times 5): E6 3, SU7 1, I6 node -10 + 4 = -6; anomaly identity 1*E6 = 3*SU7. -/
theorem local_numbers : bil5 eHa e10b = 3 ∧ bil5 eHa eMa = 1 ∧ -10 + bil5 eHa eHa = -6 := by decide
theorem a_c1_anomaly : 1 * bil5 eHa e10b = 3 * bil5 eHa eMa := by decide

/-- Gauge-invariance coefficients gamma = C^-1 e_Ha, times 5: (1, -3, -2, -1), and the U shift
t = -gamma_3 / 2 = 1/5. -/
theorem gamma_gauge :
    (2 * 1 - (-3) = 5) ∧ (-1 + 2 * (-3) - (-2) = -5) ∧ (-(-3) + 2 * (-2) - (-1) = 0) ∧
    (-(-2) + 2 * (-1) = 0) ∧ (2 * 1 = -(-2)) := by decide

/-- P5.4 solve (rows times 5, solution times 1123): unique since det = 20214 (i.e. 20214/125). -/
theorem solve_det :
    (2 * (3 * 36 - (-36) * 8) - (-21) * (0 * 36 - (-36) * 26) + 3 * (0 * 8 - 3 * 26) : Int) = 20214 := by
  decide
theorem solve_point :
    (2 * 330 - 21 * (-780) + 3 * (-65) : Int) = 15 * 1123 ∧
    (3 * (-780) - 36 * (-65) : Int) = 0 ∧
    (26 * 330 + 8 * (-780) + 36 * (-65) : Int) = 0 := by decide

/-- G4^2 = 2340/1123: 10 * 1123^2 * G4^2 from the Gram data (26/5, 11/5, 53/10), V.A = (0, -3/5),
A^2 = 36/5. -/
theorem g4_squared :
    (330 * 330 * 52 + 2 * 330 * (-780) * 22 + (-780) * (-780) * 53
      + 2 * (-65) * (-780) * (-6) + (-65) * (-65) * 72 : Int) = 2340 * 1123 * 10 := by decide

/-- n_D3 = 549/4 - 1170/1123 = 611847/4492 is not an integer, and stays non-integral after adding
any hypercharge flux of square 12 k^2 / 5 or 60 k^2 (m = k^2 arbitrary). -/
theorem nd3_value : (549 * 1123 - 4 * 1170 : Int) = 611847 := by decide
theorem nd3_not_integral : ¬ ((4492 : Int) ∣ 611847) := by decide
theorem nd3_hyper_a (m : Int) : ¬ ((22460 : Int) ∣ (611847 * 5 - 6 * 4492 * m)) := by omega
theorem nd3_hyper_b (m : Int) : ¬ ((4492 : Int) ∣ (611847 - 30 * 4492 * m)) := by omega

/-- Witten-type parity (@swift-pumice #658): chi/24 = 549/4 forces G4^2 to be a half-odd integer. -/
theorem half_shift (m : Int) : (549 - 2 * m) % 4 ≠ 0 := by omega
