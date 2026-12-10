/-
Wave 50 audit X-CINF-EIKONAL: pure-Init Lean 4.36.0 certificate.

Scope: four exact algebraic facts used by the audited eikonal model in
exploratory/wave49_cinf_eikonal_3pm_bridge/. Nothing here is a statement
about full gravitational consistency.

(T1) One-loop iteration: Re(i z^2) = -2 Re z Im z, so i delta_0^2 cannot
     change Re delta when delta_0 is real.
(T2) Saddle-point cubic coefficient of the deflection angle under three
     conventions, from truncated sin/cos/tan series computed on
     coefficient lists.
(T3) Exact c2[n] coefficients for n = 1..4.
(T4) Energy step alpha -> alpha (1 + h)^2 scales E = M sqrt(alpha) by (1 + h).
-/

namespace Wave50Audit

/-! ## Polynomials as coefficient lists (ascending powers, exact Rat) -/

def padd : List Rat → List Rat → List Rat
  | [], q => q
  | a :: p, [] => a :: p
  | a :: p, b :: q => (a + b) :: padd p q

def pscale (r : Rat) : List Rat → List Rat
  | [] => []
  | a :: p => (r * a) :: pscale r p

def pmul : List Rat → List Rat → List Rat
  | [], _ => []
  | a :: p, q => padd (pscale a q) (0 :: pmul p q)

def ppow (p : List Rat) : Nat → List Rat
  | 0 => [1]
  | k + 1 => pmul p (ppow p k)

/-- Coefficient of x^k. -/
def coeff (p : List Rat) (k : Nat) : Rat := p.getD k 0

/-- Integral over [0, 1] of the tail sum_j p_j th^(n + j); th^m integrates to 1/(m + 1). -/
def integFrom : Nat → List Rat → Rat
  | _, [] => 0
  | n, a :: p => a / ((n + 1 : Nat) : Rat) + integFrom (n + 1) p

def integ (p : List Rat) : Rat := integFrom 0 p

/-! ## T1: complex numbers with Rat parts and the one-loop iteration -/

structure Cx where
  re : Rat
  im : Rat

def Cx.mul (z w : Cx) : Cx := ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩

def Cx.I : Cx := ⟨0, 1⟩

theorem iter_re (z : Cx) : (Cx.mul (Cx.mul Cx.I z) z).re = -2 * z.re * z.im := by
  simp only [Cx.mul, Cx.I]
  grind

theorem iter_im (z : Cx) : (Cx.mul (Cx.mul Cx.I z) z).im = z.re ^ 2 - z.im ^ 2 := by
  simp only [Cx.mul, Cx.I]
  grind

theorem iter_real_input (z : Cx) (h : z.im = 0) : (Cx.mul (Cx.mul Cx.I z) z).re = 0 := by
  rw [iter_re, h]
  grind

/-! ## T2: saddle-point cubic coefficient

t = a x + c x^3 is half the deflection angle. All series are truncated after
x^3 (the omitted terms are O(x^4) or higher). -/

/-- Keep the coefficients of x^0 .. x^3. -/
def tr (p : List Rat) : List Rat := [coeff p 0, coeff p 1, coeff p 2, coeff p 3]

def tmul (p q : List Rat) : List Rat := tr (pmul p q)

def tSer (a c : Rat) : List Rat := [0, a, 0, c]

/-- sin t = t - t^3/6 -/
def sinSer (a c : Rat) : List Rat :=
  padd (tSer a c) (pscale (-1 / 6) (tmul (tSer a c) (tmul (tSer a c) (tSer a c))))

/-- cos t = 1 - t^2/2 -/
def cosSer (a c : Rat) : List Rat :=
  padd [1] (pscale (-1 / 2) (tmul (tSer a c) (tSer a c)))

/-- tan t = t + t^3/3 -/
def tanSer (a c : Rat) : List Rat :=
  padd (tSer a c) (pscale (1 / 3) (tmul (tSer a c) (tmul (tSer a c) (tSer a c))))

/-- LHS - RHS as a coefficient list. -/
def resid (lhs rhs : List Rat) : List Rat := padd lhs (pscale (-1) rhs)

/-- b_J cosine form: sin t = k1 x cos t + k3 x^3 (cos t)^3. -/
def cosResid (a c k1 k3 : Rat) : List Rat :=
  resid (sinSer a c)
    (padd (tmul [0, k1] (cosSer a c))
      (tmul [0, 0, 0, k3] (tmul (cosSer a c) (tmul (cosSer a c) (cosSer a c)))))

/-- b_J tangent form: tan t = k1 x + k3 x^3. -/
def tanResid (a c k1 k3 : Rat) : List Rat := resid (tanSer a c) [0, k1, 0, k3]

/-- b_e form: sin t = k1 x + k3 x^3. -/
def beResid (a c k1 k3 : Rat) : List Rat := resid (sinSer a c) [0, k1, 0, k3]

theorem cosForm_coeffs (a c k1 k3 : Rat) :
    coeff (cosResid a c k1 k3) 0 = 0 ∧ coeff (cosResid a c k1 k3) 2 = 0 ∧
    coeff (cosResid a c k1 k3) 1 = a - k1 ∧
    coeff (cosResid a c k1 k3) 3 = (c - a ^ 3 / 6) - (-(k1 * a ^ 2) / 2 + k3) := by
  simp only [cosResid, resid, sinSer, cosSer, tmul, tr, tSer, coeff, pmul, pscale, padd,
    List.getD_cons_zero, List.getD_cons_succ]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem tanForm_coeffs (a c k1 k3 : Rat) :
    coeff (tanResid a c k1 k3) 0 = 0 ∧ coeff (tanResid a c k1 k3) 2 = 0 ∧
    coeff (tanResid a c k1 k3) 1 = a - k1 ∧
    coeff (tanResid a c k1 k3) 3 = (c + a ^ 3 / 3) - k3 := by
  simp only [tanResid, resid, tanSer, tmul, tr, tSer, coeff, pmul, pscale, padd,
    List.getD_cons_zero, List.getD_cons_succ]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem beForm_coeffs (a c k1 k3 : Rat) :
    coeff (beResid a c k1 k3) 0 = 0 ∧ coeff (beResid a c k1 k3) 2 = 0 ∧
    coeff (beResid a c k1 k3) 1 = a - k1 ∧
    coeff (beResid a c k1 k3) 3 = (c - a ^ 3 / 6) - k3 := by
  simp only [beResid, resid, sinSer, tmul, tr, tSer, coeff, pmul, pscale, padd,
    List.getD_cons_zero, List.getD_cons_succ]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem bJ_cos_cubic (a c k1 k3 : Rat) (h1 : a = k1)
    (h3 : c - a ^ 3 / 6 = -(k1 * a ^ 2) / 2 + k3) :
    2 * c = 2 * k3 - 2 / 3 * k1 ^ 3 := by
  subst h1
  grind

theorem bJ_tan_cubic (a c k1 k3 : Rat) (h1 : a = k1) (h3 : c + a ^ 3 / 3 = k3) :
    2 * c = 2 * k3 - 2 / 3 * k1 ^ 3 := by
  subst h1
  grind

theorem bJ_forms_agree (a c k1 k3 : Rat) (h1 : a = k1) :
    (c - a ^ 3 / 6 = -(k1 * a ^ 2) / 2 + k3) ↔ (c + a ^ 3 / 3 = k3) := by
  subst h1
  constructor <;> intro h <;> grind

theorem be_cubic (a c k1 k3 : Rat) (h1 : a = k1) (h3 : c - a ^ 3 / 6 = k3) :
    2 * c = 2 * k3 + 1 / 3 * k1 ^ 3 := by
  subst h1
  grind

theorem sinForm_cubic (a c k3 : Rat) (h3 : c - a ^ 3 / 6 = k3) :
    coeff (pscale 2 (sinSer a c)) 3 = 2 * k3 := by
  simp only [sinSer, tmul, tr, tSer, coeff, pmul, pscale, padd,
    List.getD_cons_zero, List.getD_cons_succ]
  grind

theorem unit_instances :
    (∀ a c : Rat, coeff (cosResid a c 1 1) 1 = 0 → coeff (cosResid a c 1 1) 3 = 0 →
      2 * c = 4 / 3) ∧
    (∀ a c : Rat, coeff (tanResid a c 1 1) 1 = 0 → coeff (tanResid a c 1 1) 3 = 0 →
      2 * c = 4 / 3) ∧
    (∀ a c : Rat, coeff (beResid a c 1 1) 1 = 0 → coeff (beResid a c 1 1) 3 = 0 →
      2 * c = 7 / 3) ∧
    (∀ a c : Rat, coeff (beResid a c 1 1) 3 = 0 → coeff (pscale 2 (sinSer a c)) 3 = 2) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a c h1 h3
    obtain ⟨_, _, e1, e3⟩ := cosForm_coeffs a c 1 1
    have := bJ_cos_cubic a c 1 1 (by grind) (by grind)
    grind
  · intro a c h1 h3
    obtain ⟨_, _, e1, e3⟩ := tanForm_coeffs a c 1 1
    have := bJ_tan_cubic a c 1 1 (by grind) (by grind)
    grind
  · intro a c h1 h3
    obtain ⟨_, _, e1, e3⟩ := beForm_coeffs a c 1 1
    have := be_cubic a c 1 1 (by grind) (by grind)
    grind
  · intro a c h3
    obtain ⟨_, _, _, e3⟩ := beForm_coeffs a c 1 1
    have := sinForm_cubic a c 1 (by grind)
    grind

/-! ## T3: exact c2 coefficients

c2[n] = 2 * Integral_0^1 (1 - th)^5 (1 - 4 th) (prod_{k=1}^{n-1} (k - n th) / n!)^2 d th -/

theorem integFrom_monomial (k n : Nat) (r : Rat) :
    integFrom n (List.replicate k 0 ++ [r]) = r / ((n + k + 1 : Nat) : Rat) := by
  induction k generalizing n with
  | zero =>
    simp only [List.replicate_zero, List.nil_append, integFrom]
    grind
  | succ k ih =>
    simp only [List.replicate_succ, List.cons_append, integFrom]
    rw [ih, show n + 1 + k + 1 = n + (k + 1) + 1 by omega]
    grind

/-- Jacobi P_1^(al, be)(y) = (al + 1) + (al + be + 2) (y - 1) / 2, with y a polynomial in th. -/
def jacobiP1 (al be : Rat) (y : List Rat) : List Rat :=
  padd [al + 1] (pscale ((al + be + 2) / 2) (padd y [-1]))

theorem jacobi_factor : jacobiP1 0 2 [1, -2] = [1, -4] := by
  decide +kernel

def fact : Nat → Nat
  | 0 => 1
  | k + 1 => (k + 1) * fact k

/-- prod_{k=1}^{m} (k - n th) -/
def prodK (n : Nat) : Nat → List Rat
  | 0 => [1]
  | k + 1 => pmul [((k + 1 : Nat) : Rat), -((n : Nat) : Rat)] (prodK n k)

def lagr (n : Nat) : List Rat := pscale (1 / ((fact n : Nat) : Rat)) (prodK n (n - 1))

def weight : List Rat := pmul (ppow [1, -1] 5) (jacobiP1 0 2 [1, -2])

def c2 (n : Nat) : Rat := 2 * integ (pmul weight (pmul (lagr n) (lagr n)))

theorem c2_one : c2 1 = 1 / 7 := by
  decide +kernel

theorem c2_two : c2 2 = 2 / 63 := by
  decide +kernel

theorem c2_three : c2 3 = 199 / 18480 := by
  decide +kernel

theorem c2_four : c2 4 = 1907 / 405405 := by
  decide +kernel

/-! ## T4: energy step used by the finite differences

E = M sqrt(alpha). Pure Init has no sqrt on Rat, so E is characterised as the
nonnegative root of E^2 = M^2 alpha. M enters only through M^2, so no sign
hypothesis on M is needed. -/

theorem energy_step (E M alpha h : Rat) (h1 : 0 < 1 + h) (ha : 0 < alpha)
    (hE : 0 ≤ E) (hsq : E ^ 2 = M ^ 2 * alpha) :
    (E * (1 + h)) ^ 2 = M ^ 2 * (alpha * (1 + h) ^ 2) ∧ 0 ≤ E * (1 + h) ∧
    0 < alpha * (1 + h) ^ 2 := by
  refine ⟨?_, Rat.mul_nonneg hE (Rat.le_of_lt h1), ?_⟩
  · grind
  · have hp : 0 < (1 + h) * (1 + h) := Rat.mul_pos h1 h1
    have := Rat.mul_pos ha hp
    grind

theorem energy_step_unique (E M alpha h F : Rat) (h1 : 0 < 1 + h) (hE : 0 ≤ E)
    (hsq : E ^ 2 = M ^ 2 * alpha) (hF : 0 ≤ F)
    (hFsq : F ^ 2 = M ^ 2 * (alpha * (1 + h) ^ 2)) :
    F = E * (1 + h) := by
  have hG : 0 ≤ E * (1 + h) := Rat.mul_nonneg hE (Rat.le_of_lt h1)
  have hfac : (F - E * (1 + h)) * (F + E * (1 + h)) = 0 := by
    grind
  rcases Rat.mul_eq_zero.mp hfac with hz | hz
  · grind
  · grind

end Wave50Audit
