/-
  Wave 14 Gate 1: Reverse-Physics Lattice v2 (Wave 13 obstructions).

  Pure Lean 4.36.0 `Init`: no imports, no Mathlib, no `sorry`, no `native_decide`,
  no custom `axiom`. Compile offline with `ELAN_OFFLINE=1`.

  Lattice v1 (commit d0e2d6f, `wave12_reverse_physics_lattice.lean`) is not imported.
  This file adds four obstruction modules. Each one carries explicit `iff`
  equivalences and logical-independence countermodels.

    M1  Model C (Q = beta H rho_DE) is exactly constant-w wCDM, so it cannot cross w = -1.
    M2  Finite photon birefringence / time-of-flight bounds never force xi = 0 exactly.
        Exact xi = 0 is equivalent to imposing the P/CPT-odd symmetry. The Lorentz-invariant
        graviton coefficient a3 is untouched by any photon bound.
    M3  The linearized TT corner pullback (empty l = 0, 1; mixed nu_l for l >= 2) versus
        the band-truncation Ward closure W3 + Q-flux = 0. That closure holds for every
        projector and every Lie bracket, so it neither implies nor refutes the corner data.
    M4  A coordinate bounding box is necessary but not sufficient for membership in a convex
        island (P2S-C1). Slice-maximum and lifted Farkas certificates do exclude points.

  Scope. These are statements about algebra over `Rat`, `Int` and `Nat` and about
  abstract structures. They do not formalize real analysis, solvers, likelihoods or the
  map from code to theorem. Physical constants enter as rational literals or as named
  hypotheses; for example pi appears only through rational bounds on pi^2.
-/

namespace W14LatticeV2

-- =============================================================================
-- Shared rational helpers
-- =============================================================================

theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases (Rat.le_total : (0 : Rat) ≤ x ∨ x ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- Convex combination of two nonnegative values is nonnegative. -/
theorem convex_comb_nonneg (t X Y : Rat) (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (hX : 0 ≤ X) (hY : 0 ≤ Y) : 0 ≤ (1 - t) * X + t * Y := by
  have h1 : 0 ≤ (1 - t) * X := Rat.mul_nonneg (by grind) hX
  have h2 : 0 ≤ t * Y := Rat.mul_nonneg ht0 hY
  grind

/-- Convex combination of two nonpositive values is nonpositive. -/
theorem convex_comb_nonpos (t X Y : Rat) (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (hX : X ≤ 0) (hY : Y ≤ 0) : (1 - t) * X + t * Y ≤ 0 := by
  have h := convex_comb_nonneg t (-X) (-Y) ht0 ht1 (by grind) (by grind)
  grind

-- =============================================================================
-- M1. Model C is exactly constant-w wCDM: no phantom crossing
-- =============================================================================

namespace ModelC

/-- Effective constant equation of state of the Model C dark component. -/
def wShift (w0 β : Rat) : Rat := w0 + β / 3

/-- Effective matter density of the equivalent uncoupled wCDM model. -/
def omMTilde (Om Od w0 β : Rat) : Rat := Om + β * Od / (3 * w0 + β)

/-- Effective dark-energy density of the equivalent uncoupled wCDM model. -/
def omDTilde (Od w0 β : Rat) : Rat := 3 * w0 * Od / (3 * w0 + β)

/-- Two-exponential ansatz in N = ln a:
    rho_m  = A exp(-3 N) + B exp(lamD N),   rho_DE = D exp(lamD N). -/
structure Ansatz where
  A : Rat
  B : Rat
  D : Rat
  lamD : Rat

/-- Coefficient form of the Model C system
      rho_DE' + 3 (1 + w0) rho_DE = - beta rho_DE,
      rho_m'  + 3 rho_m           = + beta rho_DE
    on the two-exponential basis. A derivative in N multiplies each coefficient by its
    exponent. The exp(-3N) matter coefficient balances identically. Matching coefficients
    presumes the two exponentials are distinct, i.e. lamD ≠ -3. -/
def SolvesModelC (w0 β : Rat) (s : Ansatz) : Prop :=
  s.lamD * s.D + 3 * (1 + w0) * s.D + β * s.D = 0 ∧
  s.lamD * s.B + 3 * s.B - β * s.D = 0

/-- Normalization at a = 1: rho_m(0) = Om, rho_DE(0) = Od (units of the critical density). -/
def Normalized (Om Od : Rat) (s : Ansatz) : Prop := s.A + s.B = Om ∧ s.D = Od

/-- M1.1 (iff). With Od ≠ 0 and 3 w0 + beta ≠ 0, the normalized ansatz solves Model C
    exactly when the dark component has the single exponent -3 (1 + w0 + beta/3) and the
    matter split equals the wCDM map (omMTilde, omDTilde). -/
theorem modelC_ansatz_iff_wcdm_map (Om Od w0 β : Rat) (s : Ansatz)
    (hOd : Od ≠ 0) (hW : 3 * w0 + β ≠ 0) :
    (SolvesModelC w0 β s ∧ Normalized Om Od s) ↔
      (s.lamD = -3 * (1 + wShift w0 β) ∧ s.D = Od ∧
       s.A = omMTilde Om Od w0 β ∧ s.B + s.D = omDTilde Od w0 β) := by
  unfold SolvesModelC Normalized wShift omMTilde omDTilde
  constructor
  · rintro ⟨⟨h1, h2⟩, h3, h4⟩
    subst h4
    have hlam : s.lamD = -3 * (1 + w0) - β := by
      have hfac : (s.lamD + 3 * (1 + w0) + β) * s.D = 0 := by grind
      rcases Rat.mul_eq_zero.mp hfac with h | h
      · grind
      · exact absurd h hOd
    have hB : s.B * (3 * w0 + β) = -(β * s.D) := by
      rw [hlam] at h2
      grind
    have hB' : s.B = -(β * s.D) / (3 * w0 + β) := by
      rw [← hB]
      grind
    refine ⟨by grind, rfl, ?_, ?_⟩
    · rw [hB'] at h3
      grind
    · rw [hB']
      grind
  · rintro ⟨hlam, hD, hA, hBD⟩
    subst hD
    have hB : s.B = -(β * s.D) / (3 * w0 + β) := by grind
    refine ⟨⟨?_, ?_⟩, ?_, rfl⟩
    · rw [hlam]; grind
    · rw [hlam, hB]; grind
    · rw [hA, hB]; grind

/-- M1.2. The wCDM map preserves flatness: Omega_m~ + Omega_DE~ = Omega_m0 + Omega_DE0. -/
theorem modelC_flatness_preserved (Om Od w0 β : Rat) (hW : 3 * w0 + β ≠ 0) :
    omMTilde Om Od w0 β + omDTilde Od w0 β = Om + Od := by
  unfold omMTilde omDTilde
  grind

/-- A redshift history of 1 + w, sampled on any index set. -/
def PhantomCrossing {ι : Type} (onePlusW : ι → Rat) : Prop :=
  ∃ i j : ι, onePlusW i < 0 ∧ 0 < onePlusW j

/-- M1.3. A constant equation of state never crosses the phantom divide. -/
theorem constant_w_never_crosses {ι : Type} (c : Rat) :
    ¬ PhantomCrossing (fun (_ : ι) => c) := by
  rintro ⟨i, j, h1, h2⟩
  grind

/-- M1.4. Model C's effective history is constant in redshift, so no crossing occurs. -/
theorem modelC_no_phantom_crossing {ι : Type} (w0 β : Rat) :
    ¬ PhantomCrossing (fun (_ : ι) => 1 + wShift w0 β) :=
  constant_w_never_crosses _

/-- M1.5 (iff). Model C is phantom at some (equivalently every) epoch exactly when
    3 + 3 w0 + beta < 0. -/
theorem modelC_phantom_iff (w0 β : Rat) : 1 + wShift w0 β < 0 ↔ 3 + 3 * w0 + β < 0 := by
  unfold wShift
  constructor <;> intro h <;> grind

/-- M1.6. The ghost-free prior w0 >= -1 together with beta >= 0 makes Model C never phantom. -/
theorem modelC_ghost_free_never_phantom (w0 β : Rat) (hw : -1 ≤ w0) (hb : 0 ≤ β) :
    0 ≤ 1 + wShift w0 β := by
  unfold wShift
  grind

/-- CPL: 1 + w(a) = 1 + w0 + wa (1 - a), on a in [0, 1]. -/
def cplOnePlusW (w0 wa a : Rat) : Rat := 1 + w0 + wa * (1 - a)

def UnitInterval := {a : Rat // 0 ≤ a ∧ a ≤ 1}

/-- M1.7 (iff). On a in [0, 1] the CPL history crosses w = -1 exactly when its endpoint
    values 1 + w0 (a = 1) and 1 + w0 + wa (a = 0) are not both >= 0 and not both <= 0. -/
theorem cpl_crossing_iff_endpoints (w0 wa : Rat) :
    PhantomCrossing (fun (a : UnitInterval) => cplOnePlusW w0 wa a.val) ↔
      ((1 + w0 < 0 ∨ 1 + w0 + wa < 0) ∧ (0 < 1 + w0 ∨ 0 < 1 + w0 + wa)) := by
  unfold PhantomCrossing cplOnePlusW
  constructor
  · rintro ⟨⟨a, ha0, ha1⟩, ⟨b, hb0, hb1⟩, hneg, hpos⟩
    have ea : 1 + w0 + wa * (1 - a) = (1 - a) * (1 + w0 + wa) + a * (1 + w0) := by grind
    have eb : 1 + w0 + wa * (1 - b) = (1 - b) * (1 + w0 + wa) + b * (1 + w0) := by grind
    constructor
    · apply Classical.byContradiction
      intro hc
      have h1 : 0 ≤ 1 + w0 := by grind
      have h2 : 0 ≤ 1 + w0 + wa := by grind
      have := convex_comb_nonneg a (1 + w0 + wa) (1 + w0) ha0 ha1 h2 h1
      grind
    · apply Classical.byContradiction
      intro hc
      have h1 : 1 + w0 ≤ 0 := by grind
      have h2 : 1 + w0 + wa ≤ 0 := by grind
      have := convex_comb_nonpos b (1 + w0 + wa) (1 + w0) hb0 hb1 h2 h1
      grind
  · rintro ⟨hn, hp⟩
    have p0 : (0 : Rat) ≤ 0 ∧ (0 : Rat) ≤ 1 := by grind
    have p1 : (0 : Rat) ≤ 1 ∧ (1 : Rat) ≤ 1 := by grind
    rcases hn with hn | hn <;> rcases hp with hp | hp
    · exact absurd hp (by grind)
    · exact ⟨⟨1, p1⟩, ⟨0, p0⟩, by grind, by grind⟩
    · exact ⟨⟨0, p0⟩, ⟨1, p1⟩, by grind, by grind⟩
    · exact absurd hp (by grind)

/-- Recorded Wave 13 Track 4 CPL best fits (front_b_results.json medians, Table B1). -/
def desy5_w0 : Rat := -761 / 1000
def desy5_wa : Rat := -798 / 1000
def pplus_w0 : Rat := -851 / 1000
def pplus_wa : Rat := -521 / 1000
def all5_w0 : Rat := -832 / 1000
def all5_wa : Rat := -546 / 1000

/-- M1.8. All three recorded CPL fits (DESY5, Pantheon+, All-5) cross w = -1 on a in [0, 1]. -/
theorem recorded_cpl_fits_cross :
    PhantomCrossing (fun (a : UnitInterval) => cplOnePlusW desy5_w0 desy5_wa a.val) ∧
    PhantomCrossing (fun (a : UnitInterval) => cplOnePlusW pplus_w0 pplus_wa a.val) ∧
    PhantomCrossing (fun (a : UnitInterval) => cplOnePlusW all5_w0 all5_wa a.val) := by
  refine ⟨?_, ?_, ?_⟩ <;> rw [cpl_crossing_iff_endpoints] <;>
    simp only [desy5_w0, desy5_wa, pplus_w0, pplus_wa, all5_w0, all5_wa] <;>
    exact ⟨Or.inr (by grind), Or.inl (by grind)⟩

/-- M1.9 (independence countermodel). No Model C parameter pair reproduces a CPL history
    with wa ≠ 0: a constant and a non-constant affine function differ at a = 0 or a = 1. -/
theorem cpl_with_running_not_modelC (w0 wa : Rat) (hwa : wa ≠ 0) (v0 β : Rat) :
    ∃ a : UnitInterval, cplOnePlusW w0 wa a.val ≠ 1 + wShift v0 β := by
  have p0 : (0 : Rat) ≤ 0 ∧ (0 : Rat) ≤ 1 := by grind
  have p1 : (0 : Rat) ≤ 1 ∧ (1 : Rat) ≤ 1 := by grind
  apply Classical.byContradiction
  intro h
  have h0 : cplOnePlusW w0 wa 0 = 1 + wShift v0 β :=
    Classical.byContradiction fun hne => h ⟨⟨0, p0⟩, hne⟩
  have h1 : cplOnePlusW w0 wa 1 = 1 + wShift v0 β :=
    Classical.byContradiction fun hne => h ⟨⟨1, p1⟩, hne⟩
  unfold cplOnePlusW at h0 h1
  apply hwa
  grind

/-- M1.10. Under the ghost-free prior Model C cannot reach the phantom early-time value
    of the recorded DESY5 CPL fit: w(a = 0) = w0 + wa = -1.559 < -1 <= w_shift. -/
theorem desy5_early_phantom_unreachable_ghost_free (v0 β : Rat)
    (hv : -1 ≤ v0) (hb : 0 ≤ β) :
    cplOnePlusW desy5_w0 desy5_wa 0 < 0 ∧ 0 ≤ 1 + wShift v0 β := by
  refine ⟨?_, modelC_ghost_free_never_phantom v0 β hv hb⟩
  unfold cplOnePlusW desy5_w0 desy5_wa
  grind

end ModelC

-- =============================================================================
-- M2. Photon Lorentz-violation bounds versus exact xi = 0 and the graviton a3
-- =============================================================================

namespace LIV

/-- Dimension-5 helicity-dependent photon dispersion (Myers-Pospelov form)
      omega_pm = k (1 pm xi k / M).
    Birefringent phase between photon energies k1 and k2 over effective distance Dist. -/
def birefPhase (ξ k1 k2 Dist M : Rat) : Rat := ξ * (k2 * k2 - k1 * k1) * Dist / M

/-- Linear (dim-5) time-of-flight delay between energies k1 < k2. -/
def tofDelay (ξ k1 k2 Dist M : Rat) : Rat := ξ * (k2 - k1) * Dist / M

/-- M2.1 (iff). The birefringent phase vanishes at every pair of energies exactly when xi = 0. -/
theorem biref_vanishes_iff_xi_zero (ξ Dist M : Rat) (hD : 0 < Dist) (hM : 0 < M) :
    (∀ k1 k2 : Rat, birefPhase ξ k1 k2 Dist M = 0) ↔ ξ = 0 := by
  unfold birefPhase
  constructor
  · intro h
    have h1 := h 0 1
    have hDM : Dist / M ≠ 0 := by
      intro h0
      have e0 : Dist = Dist / M * M := by grind
      rw [h0] at e0
      grind
    have e : ξ * (1 * 1 - 0 * 0) * Dist / M = ξ * (Dist / M) := by grind
    rw [e] at h1
    rcases Rat.mul_eq_zero.mp h1 with h2 | h2
    · exact h2
    · exact absurd h2 hDM
  · intro h k1 k2
    subst h
    grind

/-- Two-sided bound |xi| <= eps. -/
def Within (ξ ε : Rat) : Prop := -ε ≤ ξ ∧ ξ ≤ ε

/-- M2.2 (independence countermodel). Any single finite bound admits xi = eps/2 ≠ 0. -/
theorem finite_bound_admits_nonzero_xi (ε : Rat) (hε : 0 < ε) :
    ∃ ξ : Rat, ξ ≠ 0 ∧ Within ξ ε := by
  refine ⟨ε / 2, ?_, ?_, ?_⟩ <;> grind

/-- A positive lower bound below every element of a finite list of positive bounds. -/
theorem exists_pos_below_all (εs : List Rat) (h : ∀ e ∈ εs, 0 < e) :
    ∃ m : Rat, 0 < m ∧ ∀ e ∈ εs, m ≤ e := by
  induction εs with
  | nil => exact ⟨1, by grind, by simp⟩
  | cons e es ih =>
    have he : 0 < e := h e (by simp)
    obtain ⟨m, hm, hall⟩ := ih (fun x hx => h x (by simp [hx]))
    rcases (Rat.le_total : e ≤ m ∨ m ≤ e) with hle | hle
    · refine ⟨e, he, ?_⟩
      intro x hx
      rcases List.mem_cons.mp hx with hx | hx
      · grind
      · have := hall x hx
        grind
    · refine ⟨m, hm, ?_⟩
      intro x hx
      rcases List.mem_cons.mp hx with hx | hx
      · grind
      · exact hall x hx

/-- M2.3 (independence countermodel). Every finite conjunction of positive bounds, for example
    GRB 221009A time of flight together with the IXPE blazars, admits some xi ≠ 0. -/
theorem finitely_many_bounds_admit_nonzero_xi (εs : List Rat) (h : ∀ e ∈ εs, 0 < e) :
    ∃ ξ : Rat, ξ ≠ 0 ∧ ∀ e ∈ εs, Within ξ e := by
  obtain ⟨m, hm, hall⟩ := exists_pos_below_all εs h
  refine ⟨m / 2, by grind, ?_⟩
  intro e he
  have := hall e he
  constructor <;> grind

/-- M2.4 (iff). Exact xi = 0 holds exactly when the bound |xi| <= eps holds for every eps > 0,
    an infinite family that no finite data set supplies. -/
theorem xi_zero_iff_every_bound (ξ : Rat) : (∀ ε : Rat, 0 < ε → Within ξ ε) ↔ ξ = 0 := by
  constructor
  · intro h
    apply Classical.byContradiction
    intro hne
    rcases (Rat.le_total : 0 ≤ ξ ∨ ξ ≤ 0) with hs | hs
    · have hpos : 0 < ξ := by grind
      have := h (ξ / 2) (by grind)
      unfold Within at this
      grind
    · have hneg : ξ < 0 := by grind
      have := h (-ξ / 2) (by grind)
      unfold Within at this
      grind
  · intro h ε hε
    subst h
    unfold Within
    constructor <;> grind

/-- The dim-5 photon operator is odd under the helicity-exchanging symmetry
    (P, and CPT for the Myers-Pospelov term): it maps xi to -xi. -/
def symAction (ξ : Rat) : Rat := -ξ

/-- M2.5 (iff). Exact xi = 0 is equivalent to exact invariance under that symmetry.
    A strict zero is therefore a symmetry postulate, not a consequence of finite data. -/
theorem xi_zero_iff_symmetric (ξ : Rat) : symAction ξ = ξ ↔ ξ = 0 := by
  unfold symAction
  constructor <;> intro h <;> grind

/-- An effective-theory point: photon dim-5 coefficient xi and the Lorentz-invariant
    cubic graviton coefficient a3 of the (g0, g2, a3) sector. -/
structure EFTPoint where
  ξ : Rat
  a3 : Rat

/-- Photon observables of the dispersion model: birefringence and time of flight. -/
def photonObs (p : EFTPoint) (k1 k2 Dist M : Rat) : Rat × Rat :=
  (birefPhase p.ξ k1 k2 Dist M, tofDelay p.ξ k1 k2 Dist M)

/-- M2.6 (independence countermodel). Two EFT points with xi = 0 agree on every photon
    observable at every energy and distance, yet one has a3 = 0 and the other a3 = 1.
    Photon dispersion bounds therefore carry no information about a3. -/
theorem a3_independent_of_photon_bounds :
    ∃ p q : EFTPoint, p.a3 = 0 ∧ q.a3 ≠ 0 ∧
      (∀ k1 k2 Dist M : Rat, photonObs p k1 k2 Dist M = photonObs q k1 k2 Dist M) ∧
      (∀ ε : Rat, 0 < ε → Within p.ξ ε ∧ Within q.ξ ε) := by
  refine ⟨⟨0, 0⟩, ⟨0, 1⟩, rfl, by decide, ?_, ?_⟩
  · intro k1 k2 Dist M
    rfl
  · intro ε hε
    unfold Within
    refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> grind

/-- Recorded literals of Track 4 (common_track4.py, front_c_results.json): the non-reduced
    Planck mass M_Pl = 1.22089e19 GeV used in |xi| = M_Pl / (2 E_QG,biref), IXPE BL Lac
    |xi| < 3.27e-12, GRB 221009A E_QG,1 >= 1.00e20 GeV, Wave 10 species scale M_s = 1.869e17 GeV. -/
def mPl : Rat := 122089 * 10 ^ 14
def xiBLLac : Rat := 327 / 10 ^ 14
def eQG1_grb : Rat := 10 ^ 20
def mS_wave10 : Rat := 1869 * 10 ^ 14

/-- M2.7. Arithmetic consistency of the recorded literals: E_QG,biref = M_Pl / (2 xi) exceeds
    1.86e30 GeV, and the GRB 221009A scale lies between 535 and 536 times M_s. -/
theorem recorded_liv_literals_consistent :
    186 * 10 ^ 28 < mPl / (2 * xiBLLac) ∧
    535 * mS_wave10 < eQG1_grb ∧ eQG1_grb < 536 * mS_wave10 := by
  unfold mPl xiBLLac eQG1_grb mS_wave10
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- M2.8 (independence countermodel, instantiated). The recorded IXPE bound and the bound
    implied by the GRB 221009A time of flight (|xi| <= M_Pl / E_QG,1 < 1/8) together admit xi ≠ 0. -/
theorem recorded_bounds_admit_nonzero_xi :
    ∃ ξ : Rat, ξ ≠ 0 ∧ Within ξ xiBLLac ∧ Within ξ (1 / 8) := by
  have h := finitely_many_bounds_admit_nonzero_xi [xiBLLac, 1 / 8]
    (by intro e he; simp at he; unfold xiBLLac at he; rcases he with he | he <;> subst he <;> grind)
  obtain ⟨ξ, hne, hall⟩ := h
  exact ⟨ξ, hne, hall _ (by simp), hall _ (by simp)⟩

end LIV

-- =============================================================================
-- M3. Linearized TT corner pullback versus the band-truncation Ward closure
-- =============================================================================

namespace Corner

/-- Cap-area variance in units of (4/3) G R^2 (pi/4), with u = 1 - cos(alpha) in [0, 2]:
      Omega - Omega^2/(4 pi) - (3 pi/4) sin^4(alpha) = (pi/4) u (2 - u) (3 (u - 1)^2 + 1). -/
def capVar (u : Rat) : Rat := u * (2 - u) * (3 * (u - 1) * (u - 1) + 1)

/-- M3.1. Factorization of the Track 1 cap-variance bracket, divided by pi, with
    Omega = 2 pi u and sin^2(alpha) = u (2 - u). -/
theorem capVar_factorization (u : Rat) :
    4 * (2 * u - u * u - (3 / 4) * (u * (2 - u)) * (u * (2 - u))) = capVar u := by
  unfold capVar
  grind

/-- M3.2. Special values: hemisphere u = 1 gives 1 (that is pi G R^2 / 3); the full sphere
    u = 2 gives 0. -/
theorem capVar_special_values : capVar 1 = 1 ∧ capVar 2 = 0 ∧ capVar 0 = 0 := by
  unfold capVar
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- M3.3 (iff). For u in [0, 2] the cap variance vanishes exactly at the empty cap and the
    full sphere, and it is strictly positive in between. -/
theorem capVar_zero_iff (u : Rat) (h0 : 0 ≤ u) (h2 : u ≤ 2) :
    capVar u = 0 ↔ (u = 0 ∨ u = 2) := by
  unfold capVar
  have hq : 0 < 3 * (u - 1) * (u - 1) + 1 := by
    have := rat_sq_nonneg (u - 1)
    grind
  constructor
  · intro h
    rcases Rat.mul_eq_zero.mp h with h' | h'
    · rcases Rat.mul_eq_zero.mp h' with h'' | h''
      · exact Or.inl h''
      · exact Or.inr (by grind)
    · grind
  · rintro (h | h) <;> subst h <;> grind

theorem capVar_pos (u : Rat) (h0 : 0 < u) (h2 : u < 2) : 0 < capVar u := by
  unfold capVar
  have h1 : 0 < u * (2 - u) := Rat.mul_pos h0 (by grind)
  have h3 : 0 < 3 * (u - 1) * (u - 1) + 1 := by
    have := rat_sq_nonneg (u - 1)
    grind
  exact Rat.mul_pos h1 h3

/-- A corner area spectrum: monopole C0, dipole C1 and a common l >= 2 level Chi.
    Integrating over the full sphere keeps only the monopole, with weight kappa > 0. -/
structure Spectrum where
  C0 : Rat
  C1 : Rat
  Chi : Rat

def fullSphereVar (κ : Rat) (s : Spectrum) : Rat := κ * s.C0

/-- The pulled-back TT vacuum: C0 = C1 = 0, C_l R^2/G = 4/3 for l >= 2 (Track 1). -/
def pullback : Spectrum := ⟨0, 0, 4 / 3⟩

/-- The Wave 10 imposed ladder places stiffness in the monopole (illustrative C0 = 1). -/
def wave10Ladder : Spectrum := ⟨1, 0, 4 / 3⟩

/-- M3.4 (iff). The full-sphere area variance vanishes exactly when the monopole is empty. -/
theorem fullSphereVar_zero_iff_monopole_empty (κ : Rat) (hκ : 0 < κ) (s : Spectrum) :
    fullSphereVar κ s = 0 ↔ s.C0 = 0 := by
  unfold fullSphereVar
  constructor
  · intro h
    rcases Rat.mul_eq_zero.mp h with h' | h'
    · grind
    · exact h'
  · intro h
    rw [h]
    grind

/-- M3.5. The pullback reproduces the closed-form zero at the full sphere; the imposed
    Wave 10 monopole contradicts it. The Wave 10 ladder is therefore not derived. -/
theorem pullback_matches_full_sphere_wave10_does_not (κ : Rat) (hκ : 0 < κ) :
    fullSphereVar κ pullback = capVar 2 ∧ fullSphereVar κ wave10Ladder ≠ capVar 2 := by
  unfold fullSphereVar pullback wave10Ladder capVar
  constructor <;> grind

/-- Numerator and denominator of pi^2 nu_l^2:
      pi^2 nu_l^2 = [(2l-1)(2l+1)(2l+3)]^2 / [6 (l-1) l^2 (l+1)^2 (l+2)]. -/
def nuNum (l : Nat) : Nat := ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) ^ 2
def nuDen (l : Nat) : Nat := 6 * (l - 1) * l ^ 2 * (l + 1) ^ 2 * (l + 2)

/-- M3.6. Polynomial identity behind the lower bound, written with l = n + 2:
      3 num - 32 den = 144 l^4 + 288 l^3 + 180 l^2 + 36 l + 27. -/
theorem nu_lower_identity (n : Nat) :
    3 * nuNum (n + 2) =
      32 * nuDen (n + 2) +
        (144 * (n + 2) ^ 4 + 288 * (n + 2) ^ 3 + 180 * (n + 2) ^ 2 + 36 * (n + 2) + 27) := by
  unfold nuNum nuDen
  have e1 : 2 * (n + 2) - 1 = 2 * n + 3 := by omega
  have e2 : n + 2 - 1 = n + 1 := by omega
  rw [e1, e2]
  grind

/-- M3.7. For every l >= 2, pi^2 nu_l^2 > 32/3, the l -> infinity limit. -/
theorem nu_sq_above_limit (l : Nat) (hl : 2 ≤ l) : 32 * nuDen l < 3 * nuNum l := by
  obtain ⟨n, rfl⟩ : ∃ n, l = n + 2 := ⟨l - 2, by omega⟩
  rw [nu_lower_identity n]
  omega

/-- M3.8. nu_l is strictly decreasing for l >= 2 (cross-multiplied). The difference is a
    degree-9 polynomial in n = l - 2 with positive coefficients. -/
theorem nu_strictly_decreasing (n : Nat) :
    nuNum (n + 3) * nuDen (n + 2) < nuNum (n + 2) * nuDen (n + 3) := by
  have key : nuNum (n + 2) * nuDen (n + 3) =
      nuNum (n + 3) * nuDen (n + 2) +
        (576 * n ^ 9 + 15552 * n ^ 8 + 185760 * n ^ 7 + 1288224 * n ^ 6 + 5715684 * n ^ 5 +
         16824348 * n ^ 4 + 32851620 * n ^ 3 + 41027796 * n ^ 2 + 29733480 * n + 9525600) := by
    unfold nuNum nuDen
    have e1 : 2 * (n + 2) - 1 = 2 * n + 3 := by omega
    have e2 : n + 2 - 1 = n + 1 := by omega
    have e3 : 2 * (n + 3) - 1 = 2 * n + 5 := by omega
    have e4 : n + 3 - 1 = n + 2 := by omega
    rw [e1, e2, e3, e4]
    grind
  rw [key]
  omega

/-- M3.9. Top value: pi^2 nu_2^2 = 11025/864. -/
theorem nu2_value : nuNum 2 = 11025 ∧ nuDen 2 = 864 := by decide

/-- M3.10 (mixedness, conditional on pi). With any rational bound pi^2 < p2 <= 32/3
    (pi < 22/7 gives p2 = 484/49), every corner mode l >= 2 has nu_l > 1:
    num > p2 * den. The bound on pi is a named hypothesis; Init does not define pi. -/
theorem nu_mixed_of_pi_bound (l : Nat) (hl : 2 ≤ l) (p2 : Rat) (hp : p2 ≤ 32 / 3) :
    p2 * (nuDen l : Rat) < (nuNum l : Rat) := by
  have h := nu_sq_above_limit l hl
  have hq : (32 : Rat) * (nuDen l : Rat) < 3 * (nuNum l : Rat) := by
    have : ((32 * nuDen l : Nat) : Rat) < ((3 * nuNum l : Nat) : Rat) := by
      exact_mod_cast h
    simpa using this
  have hd : (0 : Rat) ≤ (nuDen l : Rat) := by exact_mod_cast Nat.zero_le _
  have hm : p2 * (nuDen l : Rat) ≤ (32 / 3) * (nuDen l : Rat) := by
    have := Rat.mul_le_mul_of_nonneg_right hp hd
    exact this
  grind

theorem pi_22_7_bound_usable : (22 / 7 : Rat) * (22 / 7) ≤ 32 / 3 := by grind

/-- M3.11. The rounded interval [1.0396, 1.1371] is not a closed bound for every l.
    At l = 400, nu_l < 1.0396 for every pi^2 >= 9.8696 (true pi^2 = 9.86960...).
    Stated as num(400) < 1.0396^2 * 9.8696 * den(400). The exact range is
    (sqrt(32/(3 pi^2)), nu_2] = (1.039596..., 1.137058...]. -/
theorem nu_400_below_rounded_floor :
    (nuNum 400 : Rat) < (10396 / 10000) * (10396 / 10000) * (98696 / 10000) * (nuDen 400 : Rat) := by
  have hn : nuNum 400 = 264112941045124809 := by decide
  have hd : nuDen 400 = 24760472446080000 := by decide
  rw [hn, hd]
  grind

-- ----- Ward closure of a band truncation --------------------------------------

/-- Abstract Lie bracket with an additive band projector P. Only the axioms used are listed. -/
structure LieTrunc (V : Type) where
  add : V → V → V
  neg : V → V
  zero : V
  br : V → V → V
  P : V → V
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero
  br_add_left : ∀ a b c, br (add a b) c = add (br a c) (br b c)
  P_add : ∀ a b, P (add a b) = add (P a) (P b)
  jacobi : ∀ a b c, add (add (br (br a b) c) (br (br b c) a)) (br (br c a) b) = zero

namespace LieTrunc

variable {V : Type} (S : LieTrunc V)

def sub (a b : V) : V := S.add a (S.neg b)
def brL (a b : V) : V := S.P (S.br a b)
/-- Truncated Jacobiator, the Ward residual W3 of the band truncation. -/
def jac (a b c : V) : V := S.add (S.add (S.brL (S.brL a b) c) (S.brL (S.brL b c) a)) (S.brL (S.brL c a) b)
/-- Cyclic Q-flux: the bracket of the out-of-band leak with the third argument, projected. -/
def qflux (a b c : V) : V :=
  S.add (S.add (S.P (S.br (S.sub (S.br a b) (S.P (S.br a b))) c))
               (S.P (S.br (S.sub (S.br b c) (S.P (S.br b c))) a)))
        (S.P (S.br (S.sub (S.br c a) (S.P (S.br c a))) b))

theorem zero_add (a : V) : S.add S.zero a = a := by rw [S.add_comm, S.add_zero]

theorem P_zero : S.P S.zero = S.zero := by
  have h := S.P_add S.zero S.zero
  rw [S.add_zero] at h
  have h2 : S.add (S.P S.zero) (S.neg (S.P S.zero)) =
      S.add (S.add (S.P S.zero) (S.P S.zero)) (S.neg (S.P S.zero)) := by rw [← h]
  rw [S.add_neg, S.add_assoc, S.add_neg, S.add_zero] at h2
  exact h2.symm

/-- In-band plus leak recombine: P x + (x - P x) = x. -/
theorem split (x : V) : S.add (S.P x) (S.sub x (S.P x)) = x := by
  unfold sub
  rw [S.add_comm x, ← S.add_assoc, S.add_neg, S.zero_add]

/-- Projected bracket of the in-band part plus projected bracket of the leak. -/
theorem split_br (x y : V) :
    S.add (S.P (S.br (S.P x) y)) (S.P (S.br (S.sub x (S.P x)) y)) = S.P (S.br x y) := by
  rw [← S.P_add, ← S.br_add_left, S.split]

theorem left_comm (x y z : V) : S.add x (S.add y z) = S.add y (S.add x z) := by
  rw [← S.add_assoc, S.add_comm x y, S.add_assoc]

theorem swap6 (a b c d e f : V) :
    S.add (S.add (S.add a b) c) (S.add (S.add d e) f) =
      S.add (S.add (S.add a d) (S.add b e)) (S.add c f) := by
  simp only [S.add_assoc]
  congr 1
  rw [S.left_comm c d, S.left_comm b d, S.left_comm c e]

/-- M3.12. Universal Ward closure: for every Lie bracket and every additive projector,
    the truncated Jacobiator plus the cyclic Q-flux is exactly zero (W3 + Q = 0). -/
theorem ward_closure (a b c : V) : S.add (S.jac a b c) (S.qflux a b c) = S.zero := by
  unfold jac qflux brL
  rw [S.swap6, S.split_br, S.split_br, S.split_br, ← S.P_add, ← S.P_add, S.jacobi, S.P_zero]

/-- M3.13 (iff). Consequently W3 = 0 holds exactly when the Q-flux vanishes. -/
theorem w3_zero_iff_qflux_zero (a b c : V) : S.jac a b c = S.zero ↔ S.qflux a b c = S.zero := by
  have h := S.ward_closure a b c
  constructor
  · intro hj
    rw [hj, S.zero_add] at h
    exact h
  · intro hq
    rw [hq, S.add_zero] at h
    exact h

end LieTrunc

-- ----- Concrete so(3) band truncation with a nonzero Ward residual ------------

abbrev V3 := Int × Int × Int

def v3add (a b : V3) : V3 := (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2)
def v3neg (a : V3) : V3 := (-a.1, -a.2.1, -a.2.2)
def cross (a b : V3) : V3 :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1, a.2.2 * b.1 - a.1 * b.2.2, a.1 * b.2.1 - a.2.1 * b.1)
/-- Oblique idempotent band projector P = [[0,-1,0],[0,1,0],[0,0,1]]. -/
def projO (a : V3) : V3 := (-a.2.1, a.2.1, a.2.2)

theorem projO_idempotent (a : V3) : projO (projO a) = projO a := by
  unfold projO
  rfl

def so3Trunc : LieTrunc V3 where
  add := v3add
  neg := v3neg
  zero := (0, 0, 0)
  br := cross
  P := projO
  add_assoc := by
    rintro ⟨a1, a2, a3⟩ ⟨b1, b2, b3⟩ ⟨c1, c2, c3⟩
    simp only [v3add, Prod.mk.injEq]; omega
  add_comm := by
    rintro ⟨a1, a2, a3⟩ ⟨b1, b2, b3⟩
    simp only [v3add, Prod.mk.injEq]; omega
  add_zero := by
    rintro ⟨a1, a2, a3⟩
    simp only [v3add, Prod.mk.injEq]; omega
  add_neg := by
    rintro ⟨a1, a2, a3⟩
    simp only [v3add, v3neg, Prod.mk.injEq]; omega
  br_add_left := by
    rintro ⟨a1, a2, a3⟩ ⟨b1, b2, b3⟩ ⟨c1, c2, c3⟩
    simp only [cross, v3add, Prod.mk.injEq]
    refine ⟨?_, ?_, ?_⟩ <;> grind
  P_add := by
    rintro ⟨a1, a2, a3⟩ ⟨b1, b2, b3⟩
    simp [projO, v3add] <;> omega
  jacobi := by
    rintro ⟨a1, a2, a3⟩ ⟨b1, b2, b3⟩ ⟨c1, c2, c3⟩
    simp only [cross, v3add, Prod.mk.injEq]
    refine ⟨?_, ?_, ?_⟩ <;> grind

/-- M3.14 (independence countermodel). In the so(3) band truncation the Ward residual is
    nonzero, W3 = (0, 0, -1), while the closure W3 + Q = 0 still holds. A finite band leaks. -/
theorem so3_w3_nonzero :
    so3Trunc.jac (-1, -1, -1) (-1, -1, 0) (-1, 0, -1) = (0, 0, -1) ∧
    so3Trunc.qflux (-1, -1, -1) (-1, -1, 0) (-1, 0, -1) = (0, 0, 1) := by
  constructor <;> decide

/-- A corner model bundles a band truncation, a corner spectrum, and a purity flag.
    `pure_corner = true` models a pure Gaussian corner state (all nu_l = 1). -/
structure CornerModel (V : Type) where
  trunc : LieTrunc V
  spec : Spectrum
  pure_corner : Bool

/-- M3.15 (independence countermodels). The Ward closure holds in all three models; they
    differ in monopole emptiness and mixedness. So W3 + Q = 0 neither implies nor refutes
    the corner pullback obstruction. -/
theorem ward_closure_independent_of_corner_data :
    ∃ m1 m2 m3 : CornerModel V3,
      (∀ a b c, m1.trunc.add (m1.trunc.jac a b c) (m1.trunc.qflux a b c) = m1.trunc.zero) ∧
      (∀ a b c, m2.trunc.add (m2.trunc.jac a b c) (m2.trunc.qflux a b c) = m2.trunc.zero) ∧
      (∀ a b c, m3.trunc.add (m3.trunc.jac a b c) (m3.trunc.qflux a b c) = m3.trunc.zero) ∧
      m1.spec.C0 = 0 ∧ m1.pure_corner = false ∧
      m2.spec.C0 ≠ 0 ∧
      m3.spec.C0 = 0 ∧ m3.pure_corner = true := by
  refine ⟨⟨so3Trunc, pullback, false⟩, ⟨so3Trunc, wave10Ladder, false⟩,
          ⟨so3Trunc, pullback, true⟩, ?_, ?_, ?_, rfl, rfl, ?_, rfl, rfl⟩
  · intro a b c; exact so3Trunc.ward_closure a b c
  · intro a b c; exact so3Trunc.ward_closure a b c
  · intro a b c; exact so3Trunc.ward_closure a b c
  · unfold wave10Ladder; decide

end Corner

-- =============================================================================
-- M4. Convex island membership versus the coordinate bounding box (P2S-C1)
-- =============================================================================

namespace Island

abbrev Pt := Rat × Rat

/-- Coordinate bounds lo1 <= x <= hi1, lo2 <= y <= hi2 that hold on the island K. -/
structure Box where
  lo1 : Rat
  hi1 : Rat
  lo2 : Rat
  hi2 : Rat

def InBox (b : Box) (p : Pt) : Prop := b.lo1 ≤ p.1 ∧ p.1 ≤ b.hi1 ∧ b.lo2 ≤ p.2 ∧ p.2 ≤ b.hi2

def ValidBox (K : Pt → Prop) (b : Box) : Prop := ∀ p, K p → InBox b p

/-- Each coordinate bound is attained on K: the tightest possible box. -/
def TightBox (K : Pt → Prop) (b : Box) : Prop :=
  ValidBox K b ∧ (∃ p, K p ∧ p.1 = b.lo1) ∧ (∃ p, K p ∧ p.1 = b.hi1) ∧
    (∃ p, K p ∧ p.2 = b.lo2) ∧ (∃ p, K p ∧ p.2 = b.hi2)

def Convex (K : Pt → Prop) : Prop :=
  ∀ p q t, K p → K q → 0 ≤ t → t ≤ 1 → K ((1 - t) * p.1 + t * q.1, (1 - t) * p.2 + t * q.2)

/-- M4.1. The box test is necessary: every island point passes it. -/
theorem box_necessary (K : Pt → Prop) (b : Box) (hb : ValidBox K b) (p : Pt) (hp : K p) :
    InBox b p := hb p hp

/-- M4.2 (iff). Box membership is exactly the support test along the four axis directions
    (+x, -x, +y, -y). A general convex island needs every direction. -/
theorem box_iff_axis_support (b : Box) (p : Pt) :
    InBox b p ↔ (p.1 ≤ b.hi1 ∧ -p.1 ≤ -b.lo1 ∧ p.2 ≤ b.hi2 ∧ -p.2 ≤ -b.lo2) := by
  unfold InBox
  constructor
  · rintro ⟨h1, h2, h3, h4⟩; exact ⟨h2, by grind, h4, by grind⟩
  · rintro ⟨h1, h2, h3, h4⟩; exact ⟨by grind, h1, by grind, h3⟩

/-- Half-plane a1 x + a2 y <= c. -/
def Half (a1 a2 c : Rat) (p : Pt) : Prop := a1 * p.1 + a2 * p.2 ≤ c

theorem half_convex (a1 a2 c : Rat) : Convex (Half a1 a2 c) := by
  intro p q t hp hq ht0 ht1
  unfold Half at *
  have e : a1 * ((1 - t) * p.1 + t * q.1) + a2 * ((1 - t) * p.2 + t * q.2) =
      (1 - t) * (a1 * p.1 + a2 * p.2) + t * (a1 * q.1 + a2 * q.2) := by grind
  rw [e]
  have h1 : (1 - t) * (a1 * p.1 + a2 * p.2) ≤ (1 - t) * c :=
    Rat.mul_le_mul_of_nonneg_left hp (by grind)
  have h2 : t * (a1 * q.1 + a2 * q.2) ≤ t * c := Rat.mul_le_mul_of_nonneg_left hq ht0
  grind

theorem inter_convex (K L : Pt → Prop) (hK : Convex K) (hL : Convex L) :
    Convex (fun p => K p ∧ L p) := by
  intro p q t hp hq ht0 ht1
  exact ⟨hK p q t hp.1 hq.1 ht0 ht1, hL p q t hp.2 hq.2 ht0 ht1⟩

/-- Toy island: triangle with vertices (0,0), (4,0), (4,4), i.e. y >= 0, x <= 4, y <= x. -/
def triangle (p : Pt) : Prop := Half 0 (-1) 0 p ∧ Half 1 0 4 p ∧ Half (-1) 1 0 p

def triBox : Box := ⟨0, 4, 0, 4⟩

theorem triangle_convex : Convex triangle := by
  have h := inter_convex _ _ (half_convex 0 (-1) 0)
    (inter_convex _ _ (half_convex 1 0 4) (half_convex (-1) 1 0))
  exact h

/-- M4.3 (independence countermodel). For a convex island and its tightest box, box
    membership does not imply island membership: (1, 3) is in the box but not the triangle. -/
theorem box_not_sufficient :
    Convex triangle ∧ TightBox triangle triBox ∧ InBox triBox (1, 3) ∧ ¬ triangle (1, 3) := by
  refine ⟨triangle_convex, ⟨?_, ⟨(0, 0), ?_, rfl⟩, ⟨(4, 0), ?_, rfl⟩, ⟨(0, 0), ?_, rfl⟩,
    ⟨(4, 4), ?_, rfl⟩⟩, ?_, ?_⟩
  · intro p hp
    unfold triangle Half at hp
    unfold InBox triBox
    obtain ⟨h1, h2, h3⟩ := hp
    refine ⟨?_, ?_, ?_, ?_⟩ <;> grind
  all_goals (simp [triangle, Half, InBox, triBox] <;> grind)

/-- M4.4. Slice certificate: if every island point on the slice x = x0 has y <= m, then any
    point (x0, y) with y > m lies outside the island. -/
theorem slice_certificate_excludes (K : Pt → Prop) (x0 m y : Rat)
    (hslice : ∀ p, K p → p.1 = x0 → p.2 ≤ m) (hy : m < y) : ¬ K (x0, y) := by
  intro hK
  have := hslice (x0, y) hK rfl
  grind

/-- Recorded P2S-C1 numbers (Wave 13 cross-family audit): module2b benchmark (g0, g2) =
    (3.6442, 2.2388); R = 8 no_j0 slice maximum of g2 at that g0 = 1.516 (std 1.655);
    module2d no_j0 box ceiling g2 <= 3.7932. -/
def g0Star : Rat := 36442 / 10000
def g2Star : Rat := 22388 / 10000
def sliceMaxNoJ0 : Rat := 1516 / 1000
def sliceMaxStd : Rat := 1655 / 1000
def boxCeilNoJ0 : Rat := 37932 / 10000

/-- M4.5. P2S-C1 in one line. The benchmark passes the box ceiling, yet any island whose
    slice maximum is the recorded value excludes it; in both corners the margin exceeds 35 %
    of the slice maximum. -/
theorem p2s_c1_box_passes_slice_excludes (K : Pt → Prop)
    (hslice : ∀ p, K p → p.1 = g0Star → p.2 ≤ sliceMaxNoJ0) :
    g2Star ≤ boxCeilNoJ0 ∧ ¬ K (g0Star, g2Star) ∧
    135 * sliceMaxStd < 100 * g2Star ∧ 147 * sliceMaxNoJ0 < 100 * g2Star := by
  refine ⟨?_, slice_certificate_excludes K g0Star sliceMaxNoJ0 g2Star hslice ?_, ?_, ?_⟩ <;>
    simp only [g2Star, boxCeilNoJ0, sliceMaxNoJ0, sliceMaxStd] <;> grind

/-- Lifted island: the projection to (x, y) of { (x, y, z) : y - z <= 0, z - x <= 1, -z <= 0 }.
    It models the island as the shadow of a higher-dimensional feasible set. -/
def lifted (p : Pt) : Prop := ∃ z : Rat, p.2 - z ≤ 0 ∧ z - p.1 ≤ 1 ∧ -z ≤ 0

/-- M4.6. Lifted Farkas certificate: multipliers (1, 1, 0) eliminate z and give
    y <= x + 1. The point (0, 3) is outside for every z. -/
theorem lifted_farkas_excludes : ¬ lifted (0, 3) := by
  rintro ⟨z, h1, h2, _⟩
  simp only at h1 h2
  grind

/-- M4.7 (iff). For the lifted island the Farkas-eliminated inequality is exact:
    p is in the island exactly when y <= x + 1 and x + 1 >= 0. -/
theorem lifted_iff (p : Pt) : lifted p ↔ (p.2 ≤ p.1 + 1 ∧ 0 ≤ p.1 + 1) := by
  constructor
  · rintro ⟨z, h1, h2, h3⟩
    constructor <;> grind
  · rintro ⟨h1, h2⟩
    exact ⟨p.1 + 1, by grind, by grind, by grind⟩

end Island

-- =============================================================================
-- Lattice ledger
-- =============================================================================

/-- Ledger: one representative result per module, conjoined. -/
theorem lattice_v2_ledger :
    (∀ w0 β : Rat, -1 ≤ w0 → 0 ≤ β → 0 ≤ 1 + ModelC.wShift w0 β) ∧
    (∀ ξ : Rat, (∀ ε : Rat, 0 < ε → LIV.Within ξ ε) ↔ ξ = 0) ∧
    (∀ ε : Rat, 0 < ε → ∃ ξ : Rat, ξ ≠ 0 ∧ LIV.Within ξ ε) ∧
    (∀ l : Nat, 2 ≤ l → 32 * Corner.nuDen l < 3 * Corner.nuNum l) ∧
    (Corner.so3Trunc.jac (-1, -1, -1) (-1, -1, 0) (-1, 0, -1) ≠ (0, 0, 0)) ∧
    (Island.InBox Island.triBox (1, 3) ∧ ¬ Island.triangle (1, 3)) := by
  refine ⟨fun w0 β hw hb => ModelC.modelC_ghost_free_never_phantom w0 β hw hb,
    LIV.xi_zero_iff_every_bound, LIV.finite_bound_admits_nonzero_xi,
    Corner.nu_sq_above_limit, ?_, ?_⟩
  · rw [Corner.so3_w3_nonzero.1]; decide
  · exact ⟨Island.box_not_sufficient.2.2.1, Island.box_not_sufficient.2.2.2⟩

end W14LatticeV2

#print axioms W14LatticeV2.ModelC.modelC_ansatz_iff_wcdm_map
#print axioms W14LatticeV2.ModelC.modelC_flatness_preserved
#print axioms W14LatticeV2.ModelC.constant_w_never_crosses
#print axioms W14LatticeV2.ModelC.modelC_no_phantom_crossing
#print axioms W14LatticeV2.ModelC.modelC_phantom_iff
#print axioms W14LatticeV2.ModelC.modelC_ghost_free_never_phantom
#print axioms W14LatticeV2.ModelC.cpl_crossing_iff_endpoints
#print axioms W14LatticeV2.ModelC.recorded_cpl_fits_cross
#print axioms W14LatticeV2.ModelC.cpl_with_running_not_modelC
#print axioms W14LatticeV2.ModelC.desy5_early_phantom_unreachable_ghost_free
#print axioms W14LatticeV2.LIV.biref_vanishes_iff_xi_zero
#print axioms W14LatticeV2.LIV.finite_bound_admits_nonzero_xi
#print axioms W14LatticeV2.LIV.finitely_many_bounds_admit_nonzero_xi
#print axioms W14LatticeV2.LIV.xi_zero_iff_every_bound
#print axioms W14LatticeV2.LIV.xi_zero_iff_symmetric
#print axioms W14LatticeV2.LIV.a3_independent_of_photon_bounds
#print axioms W14LatticeV2.LIV.recorded_liv_literals_consistent
#print axioms W14LatticeV2.LIV.recorded_bounds_admit_nonzero_xi
#print axioms W14LatticeV2.Corner.capVar_factorization
#print axioms W14LatticeV2.Corner.capVar_special_values
#print axioms W14LatticeV2.Corner.capVar_zero_iff
#print axioms W14LatticeV2.Corner.capVar_pos
#print axioms W14LatticeV2.Corner.fullSphereVar_zero_iff_monopole_empty
#print axioms W14LatticeV2.Corner.pullback_matches_full_sphere_wave10_does_not
#print axioms W14LatticeV2.Corner.nu_lower_identity
#print axioms W14LatticeV2.Corner.nu_sq_above_limit
#print axioms W14LatticeV2.Corner.nu_strictly_decreasing
#print axioms W14LatticeV2.Corner.nu2_value
#print axioms W14LatticeV2.Corner.nu_mixed_of_pi_bound
#print axioms W14LatticeV2.Corner.pi_22_7_bound_usable
#print axioms W14LatticeV2.Corner.nu_400_below_rounded_floor
#print axioms W14LatticeV2.Corner.LieTrunc.ward_closure
#print axioms W14LatticeV2.Corner.LieTrunc.w3_zero_iff_qflux_zero
#print axioms W14LatticeV2.Corner.so3_w3_nonzero
#print axioms W14LatticeV2.Corner.ward_closure_independent_of_corner_data
#print axioms W14LatticeV2.Island.box_necessary
#print axioms W14LatticeV2.Island.box_iff_axis_support
#print axioms W14LatticeV2.Island.half_convex
#print axioms W14LatticeV2.Island.box_not_sufficient
#print axioms W14LatticeV2.Island.slice_certificate_excludes
#print axioms W14LatticeV2.Island.p2s_c1_box_passes_slice_excludes
#print axioms W14LatticeV2.Island.lifted_farkas_excludes
#print axioms W14LatticeV2.Island.lifted_iff
#print axioms W14LatticeV2.lattice_v2_ledger
#print axioms W14LatticeV2.rat_sq_nonneg
#print axioms W14LatticeV2.convex_comb_nonneg
#print axioms W14LatticeV2.convex_comb_nonpos
#print axioms W14LatticeV2.LIV.exists_pos_below_all
#print axioms W14LatticeV2.Corner.LieTrunc.zero_add
#print axioms W14LatticeV2.Corner.LieTrunc.P_zero
#print axioms W14LatticeV2.Corner.LieTrunc.split
#print axioms W14LatticeV2.Corner.LieTrunc.split_br
#print axioms W14LatticeV2.Corner.LieTrunc.left_comm
#print axioms W14LatticeV2.Corner.LieTrunc.swap6
#print axioms W14LatticeV2.Corner.projO_idempotent
#print axioms W14LatticeV2.Island.inter_convex
#print axioms W14LatticeV2.Island.triangle_convex
