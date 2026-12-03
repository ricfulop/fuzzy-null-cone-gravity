/-
Wave 16 Track 16A: integer bookkeeping for the F11 (Standard Model) fibration over the
toric base P39 (arXiv:2102.10115, Appendix B).  Pure Init, Lean 4.36.0.

Scope.  These theorems check integer arithmetic only: Hodge/Euler relations, the D3
tadpole, the flux-scaling tadpole, curve genera and degrees (Riemann-Roch bookkeeping),
the twist-and-evaluate dimension count, the anomaly sums of the chiral spectrum, and the
discriminant of the vertical Gram lattice.  The geometric inputs (intersection numbers,
Hodge numbers, chiral indices, Smith invariants) are computed in Python and imported
here as literals; Lean does not re-derive them.
-/

namespace Track16A

/-! ## 1. Hodge numbers and the Euler characteristic of Y4 -/

def h11 : Int := 13
def h21 : Int := 4
def h31 : Int := 76
def h22 : Int := 392
def eulerY : Int := 558

/-- CY fourfold relation h22 = 44 + 4 h11 - 2 h21 + 4 h31. -/
theorem h22_relation : h22 = 44 + 4 * h11 - 2 * h21 + 4 * h31 := by decide

/-- chi = 48 + 6 (h11 - h21 + h31). -/
theorem euler_from_hodge : eulerY = 48 + 6 * (h11 - h21 + h31) := by decide

/-- chi = 4 + 2 h11 - 4 h21 + 2 h31 + h22. -/
theorem euler_from_betti : eulerY = 4 + 2 * h11 - 4 * h21 + 2 * h31 + h22 := by decide

/-- chi / 24 = 93 / 4. -/
theorem chi_over_24 : 4 * eulerY = 24 * 93 := by decide

/-! ## 2. D3 tadpole -/

/-- 4 N_D3 = 4 (chi/24) - 4 (G.G/2) with chi/24 = 93/4 and G.G/2 = 5/4. -/
def fourND3 (fourHalfG2 : Int) : Int := 93 - fourHalfG2

theorem tadpole_qsm : fourND3 5 = 4 * 22 := by decide

theorem tadpole_qsm_rat : (558 : Rat) / 24 - 5 / 4 = 22 := by grind

/-- Flux lambda * G4 has G.G/2 = 5 lambda^2 / 4.  For odd lambda the D3 number is an integer. -/
theorem tadpole_integral_odd (k : Int) :
    93 - 5 * ((2 * k + 1) * (2 * k + 1)) = 4 * (22 - 5 * k * k - 5 * k) := by grind

/-- For even lambda the D3 number is never an integer. -/
theorem tadpole_nonintegral_even (j : Int) :
    (93 - 5 * ((2 * j) * (2 * j))) % 4 = 1 := by
  have h : 93 - 5 * ((2 * j) * (2 * j)) = 4 * (23 - 5 * (j * j)) + 1 := by grind
  omega

/-- The toric-certified fluxes are lambda = 3 (2k+1) (chirality 9 (2k+1)).
    The D3 tadpole is non-negative only for lambda = 3 or -3, which gives N_D3 = 12. -/
theorem certified_flux_tadpole : 93 - 5 * (3 * 3) = 4 * 12 := by decide

theorem certified_flux_only_pm3 (k : Int)
    (h : 0 ≤ 93 - 5 * ((3 * (2 * k + 1)) * (3 * (2 * k + 1)))) :
    k = 0 ∨ k = -1 := by
  generalize hm : 2 * k + 1 = m at h
  have hsq : 93 - 5 * ((3 * m) * (3 * m)) = 93 - 45 * (m * m) := by grind
  rw [hsq] at h
  by_cases hp : 3 ≤ m
  · have : 3 * 3 ≤ m * m := Int.mul_le_mul hp hp (by decide) (by omega)
    omega
  · by_cases hn : m ≤ -3
    · have h1 : 3 ≤ -m := by omega
      have : 3 * 3 ≤ (-m) * (-m) := Int.mul_le_mul h1 h1 (by decide) (by omega)
      have e : (-m) * (-m) = m * m := by grind
      omega
    · omega

/-! ## 3. Matter curves: genus, degree, Riemann-Roch -/

/-- C = V(f1, f2) with f_i in |d_i Kbar| on B, Kbar^3 = 18:
    2g - 2 = (K_B + d1 Kbar + d2 Kbar) . d1 Kbar . d2 Kbar = 18 (d1 + d2 - 1) d1 d2. -/
def kbar3 : Int := 18
def genus (d1 d2 : Int) : Int := 1 + kbar3 * (d1 + d2 - 1) * d1 * d2 / 2

theorem genus_10 : genus 1 1 = 10 := by decide
theorem genus_82 : genus 1 3 = 82 := by decide
theorem canonical_degree_10 : 2 * genus 1 1 - 2 = kbar3 := by decide
theorem canonical_degree_82 : 2 * genus 1 3 - 2 = 9 * kbar3 := by decide

/-- Flux-induced line bundles: degree 12 on the genus-10 curves and 84 on the genus-82
    curves; both give chi = deg + 1 - g = 3. -/
def chiRR (deg g : Int) : Int := deg + 1 - g

theorem chi_genus10 : chiRR 12 (genus 1 1) = 3 := by decide
theorem chi_genus82 : chiRR 84 (genus 1 3) = 3 := by decide
theorem degree84_is_g_plus_2 : 84 = genus 1 3 + 2 := by decide

/-- deg L - deg K_C^(1/2) = 3 on both kinds of curve. -/
theorem spin_offset_10 : 12 - (genus 1 1 - 1) = 3 := by decide
theorem spin_offset_82 : 84 - (genus 1 3 - 1) = 3 := by decide

/-- On a genus-10 curve, Kbar|_C ~ 3a with a = D6|_C, so deg a = 6 and the candidate
    roots 2D6, D6 + D11, 2D11 have degree 12. -/
theorem root_degree : 3 * 6 = kbar3 ∧ 2 * 6 = 12 := by decide

/-- Twist-and-evaluate count for D' = P + 3 Kbar on a genus-10 curve:
    h0(C, D') = deg D' + 1 - g = (12 + 54) + 1 - 10 = 57 (h1 = 0), and the evaluation
    target A_Z has dimension 3 Kbar . C = 54. -/
theorem twist_count : chiRR (12 + 3 * kbar3) (genus 1 1) = 57 ∧ 3 * kbar3 = 54 := by decide

/-- h0(C, P) = 57 - rank(ev) and h0 >= chi = 3 force rank(ev) <= 54. -/
theorem rank_bound (r : Int) (h : 3 ≤ 57 - r) : r ≤ 54 := by omega

/-! ## 4. Chiral spectrum: anomaly sums -/

/-- A chiral multiplet type: colour sign (+1 for 3, -1 for 3bar, 0 singlet), SU(3)
    dimension, SU(2) dimension, 6 Y, chiral index on its matter curve. -/
structure Rep where
  colorSign : Int
  d3 : Int
  d2 : Int
  y6 : Int
  chi : Int

def spectrum (n : Int) : List Rep :=
  [ ⟨1, 3, 2, 1, n⟩,     -- (3,2)_{1/6}    on V(s3, s9)
    ⟨-1, 3, 1, -4, n⟩,   -- (3b,1)_{-2/3}  on V(s5, s9)
    ⟨-1, 3, 1, 2, n⟩,    -- (3b,1)_{1/3}   on V(s9, P_R)
    ⟨0, 1, 2, -3, n⟩,    -- (1,2)_{-1/2}   on V(s3, P_H)
    ⟨0, 1, 1, 6, n⟩ ]    -- (1,1)_{1}      on V(s1, s5)

def sumOver (f : Rep → Int) : List Rep → Int
  | [] => 0
  | r :: rs => f r + sumOver f rs

def anomU1cubed (s : List Rep) : Int := sumOver (fun r => r.chi * r.d3 * r.d2 * r.y6 ^ 3) s
def anomGrav (s : List Rep) : Int := sumOver (fun r => r.chi * r.d3 * r.d2 * r.y6) s
def anomSU3sqU1 (s : List Rep) : Int :=
  sumOver (fun r => if r.d3 = 3 then r.chi * r.d2 * r.y6 else 0) s
def anomSU2sqU1 (s : List Rep) : Int :=
  sumOver (fun r => if r.d2 = 2 then r.chi * r.d3 * r.y6 else 0) s
def anomSU3cubed (s : List Rep) : Int := sumOver (fun r => r.chi * r.colorSign * r.d2) s
def doublets (s : List Rep) : Int := sumOver (fun r => if r.d2 = 2 then r.chi * r.d3 else 0) s

/-- The QSM flux has chirality 3 on all five curves (computed); every anomaly cancels. -/
theorem anomalies_cancel :
    anomU1cubed (spectrum 3) = 0 ∧ anomGrav (spectrum 3) = 0 ∧
    anomSU3sqU1 (spectrum 3) = 0 ∧ anomSU2sqU1 (spectrum 3) = 0 ∧
    anomSU3cubed (spectrum 3) = 0 ∧ doublets (spectrum 3) % 2 = 0 := by decide

/-- Three families: 3 copies of each SM representation (12 SU(2) doublets). -/
theorem three_families : doublets (spectrum 3) = 12 ∧ (spectrum 3).length = 5 := by decide

/-- Toric-certified flux 3 G4 has chirality 9 on all five curves: anomalies still cancel. -/
theorem anomalies_cancel_certified :
    anomU1cubed (spectrum 9) = 0 ∧ anomGrav (spectrum 9) = 0 := by decide

/-! ## 5. Vertical Gram lattice (rank 33): non-unit Smith invariants and discriminant -/

def smithNonUnit : List Nat := [2, 2, 2, 2, 6, 6, 30, 30, 90]

def prodNat : List Nat → Nat
  | [] => 1
  | x :: xs => x * prodNat xs

theorem discriminant_value : prodNat smithNonUnit = 46656000 := by decide

/-- Each invariant divides the next (Smith normal form). -/
theorem smith_divisibility :
    2 ∣ 2 ∧ 2 ∣ 2 ∧ 2 ∣ 2 ∧ 2 ∣ 6 ∧ 6 ∣ 6 ∧ 6 ∣ 30 ∧ 30 ∣ 30 ∧ 30 ∣ 90 := by decide

/-- G4 + c2/2 has order 3 in the discriminant group (computed); 3 divides the exponent 90. -/
theorem order3_divides_exponent : 90 % 3 = 0 ∧ 3 * 6 = 18 := by decide

end Track16A

#print axioms Track16A.certified_flux_only_pm3
#print axioms Track16A.tadpole_qsm_rat
#print axioms Track16A.anomalies_cancel
#print axioms Track16A.tadpole_nonintegral_even
#print axioms Track16A.genus_82
