/-
  Wave 57 Track 2 (W57-B5-MASTER-HOLST-ACTION-FRG):
  Pure-Init Lean 4.36.0 parametric theorem suite (28 theorems, zero external imports,
  zero unfinished proofs, zero axioms: strictly empty #print axioms on every declaration).
  Formalizes:
    Group A (1-8):  Axial-torsion prefactor gamma^2/(gamma^2+1) in [0,1), strict monotonicity,
                    Einstein-Cartan gap, Mercuri/Nieh-Yan cancellation, and Holst determinant.
    Group B (9-14): Radius-independence of Omega_c^2 under extensive puncture scaling,
                    non-extensive suppression, CS level lock, and LVK stiffness monotonicity.
    Group C (15-20): R3 (+1) vs R4 (-2) slope separation, inverse-square horizon scaling,
                     species floor admission, C1a-N1 species weight, and running G*gamma order.
    Group D (21-28): Coupled Holst FRG fixed-point anti-screening, minimal destabilization,
                     non-minimal restoration, Daum-Reuter dual chart, Benedetti-Speziale
                     Lorentzian beta_gamma sign flip across sqrt(5/23), and parity symmetry.
-/
namespace Wave57B5MasterHolst

/- Pure axiom-free Nat arithmetic helpers -/

private theorem nat_add_mul (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add c a b, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_mul_assoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem nat_swap_add (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc a b, ← Nat.add_assoc b c d, Nat.add_comm b c,
      Nat.add_assoc c b d, ← Nat.add_assoc a c]

private theorem nat_swap_mul (a b c d : Nat) : (a * b) * (c * d) = (a * c) * (b * d) := by
  rw [nat_mul_assoc a b, ← nat_mul_assoc b c d, Nat.mul_comm b c,
      nat_mul_assoc c b d, ← nat_mul_assoc a c]

private theorem nat_mul_sq_lt (a b : Nat) (h : a < b) : a * a < b * b :=
  Nat.mul_lt_mul_of_lt_of_lt h h

private theorem nat_mul_le_right (a b c : Nat) (h : a ≤ b) : a * c ≤ b * c := by
  rw [Nat.mul_comm a c, Nat.mul_comm b c]
  exact Nat.mul_le_mul_left c h

private theorem nat_lt_of_mul_lt_right (a b c : Nat) (h : a * c < b * c) : a < b := by
  apply Nat.lt_of_not_ge
  intro hge
  exact Nat.not_le_of_lt h (nat_mul_le_right b a c hge)

private theorem nat_mul_lt_of_mul_eq (a b c d : Nat) (heq : a * c = b * d) (hb : 0 < b) (hcd : c < d) :
    b < a := by
  have hlt : b * c < b * d := Nat.mul_lt_mul_of_pos_left hcd hb
  rw [← heq] at hlt
  exact nat_lt_of_mul_lt_right b a c hlt

/- Exact Grothendieck signed integers (p - n) with zero axioms -/

structure SInt where
  p : Nat
  n : Nat

def sZero : SInt := ⟨0, 0⟩
def sOfNat (k : Nat) : SInt := ⟨k, 0⟩
def sNegNat (k : Nat) : SInt := ⟨0, k⟩
def sAdd (a b : SInt) : SInt := ⟨a.p + b.p, a.n + b.n⟩
def sNeg (a : SInt) : SInt := ⟨a.n, a.p⟩
def sSub (a b : SInt) : SInt := sAdd a (sNeg b)
def sMul (a b : SInt) : SInt := ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩
def sEq (a b : SInt) : Prop := a.p + b.n = b.p + a.n
def sPos (a : SInt) : Prop := a.n < a.p
def sNegP (a : SInt) : Prop := a.p < a.n

private theorem nat_exists_add_of_lt (a b : Nat) (h : a < b) : ∃ d : Nat, b = a + (d + 1) := by
  induction b with
  | zero => exact False.elim (Nat.not_lt_zero a h)
  | succ b ih =>
    cases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ h) with
    | inl heq => exact ⟨0, by rw [heq]⟩
    | inr hlt =>
      have ⟨d, hd⟩ := ih hlt
      exact ⟨d + 1, by rw [hd, Nat.add_assoc a (d + 1) 1]⟩

private theorem prod_pos_aux (an bn dp dq : Nat) (hdp : 0 < dp) (hdq : 0 < dq) :
    (an + dp) * bn + an * (bn + dq) < (an + dp) * (bn + dq) + an * bn := by
  have lhs_eq : (an + dp) * bn + an * (bn + dq) =
      (an * bn + an * bn) + (dp * bn + an * dq) := by
    rw [nat_add_mul, Nat.mul_add, nat_swap_add]
  have rhs_eq : (an + dp) * (bn + dq) + an * bn =
      ((an * bn + an * bn) + (dp * bn + an * dq)) + dp * dq := by
    rw [nat_add_mul, Nat.mul_add, Nat.mul_add]
    rw [Nat.add_assoc (an * bn) (an * dq),
        Nat.add_comm (an * dq) (dp * bn + dp * dq),
        Nat.add_assoc (dp * bn) (dp * dq) (an * dq),
        Nat.add_comm (dp * dq) (an * dq),
        ← Nat.add_assoc (dp * bn) (an * dq) (dp * dq),
        ← Nat.add_assoc (an * bn) (dp * bn + an * dq) (dp * dq),
        Nat.add_assoc (an * bn + (dp * bn + an * dq)) (dp * dq) (an * bn),
        Nat.add_comm (dp * dq) (an * bn),
        ← Nat.add_assoc (an * bn + (dp * bn + an * dq)) (an * bn) (dp * dq),
        Nat.add_assoc (an * bn) (dp * bn + an * dq) (an * bn),
        Nat.add_comm (dp * bn + an * dq) (an * bn),
        ← Nat.add_assoc (an * bn) (an * bn) (dp * bn + an * dq)]
  rw [lhs_eq, rhs_eq]
  exact Nat.lt_add_of_pos_right (Nat.mul_pos hdp hdq)

private theorem sMul_pos_of_pos_pos (a b : SInt) (ha : sPos a) (hb : sPos b) : sPos (sMul a b) := by
  have ⟨da, hda⟩ := nat_exists_add_of_lt a.n a.p ha
  have ⟨db, hdb⟩ := nat_exists_add_of_lt b.n b.p hb
  change a.p * b.n + a.n * b.p < a.p * b.p + a.n * b.n
  rw [hda, hdb]
  exact prod_pos_aux a.n b.n (da + 1) (db + 1) (Nat.succ_pos da) (Nat.succ_pos db)

private theorem sMul_neg_of_pos_neg (a b : SInt) (ha : sPos a) (hb : sNegP b) : sNegP (sMul a b) := by
  have ⟨da, hda⟩ := nat_exists_add_of_lt a.n a.p ha
  have ⟨db, hdb⟩ := nat_exists_add_of_lt b.p b.n hb
  change a.p * b.p + a.n * b.n < a.p * b.n + a.n * b.p
  rw [hda, hdb]
  rw [Nat.add_comm ((a.n + (da + 1)) * b.p), Nat.add_comm ((a.n + (da + 1)) * (b.p + (db + 1)))]
  rw [Nat.add_comm (a.n * (b.p + (db + 1))), Nat.add_comm (a.n * b.p)]
  exact prod_pos_aux a.n b.p (da + 1) (db + 1) (Nat.succ_pos da) (Nat.succ_pos db)

/- Group A: Axial-torsion prefactor, monotonicity, Mercuri/Nieh-Yan, Holst determinant -/

theorem torsion_denom_pos (p q : Nat) (hq : 0 < q) :
    0 < p * p + q * q := by
  exact Nat.lt_of_lt_of_le (Nat.mul_pos hq hq) (Nat.le_add_left (q * q) (p * p))

theorem torsion_prefactor_lt_one (p q : Nat) (hq : 0 < q) :
    p * p < p * p + q * q := by
  exact Nat.lt_add_of_pos_right (Nat.mul_pos hq hq)

theorem torsion_prefactor_pos_of_pos_gamma (p q : Nat) (hp : 0 < p) (hq : 0 < q) :
    0 < p * p ∧ p * p < p * p + q * q := by
  exact ⟨Nat.mul_pos hp hp, torsion_prefactor_lt_one p q hq⟩

theorem torsion_prefactor_strict_monotone (p1 q1 p2 q2 : Nat) (h : p1 * q2 < p2 * q1) :
    (p1 * p1) * (p2 * p2 + q2 * q2) < (p2 * p2) * (p1 * p1 + q1 * q1) := by
  have hsq : (p1 * q2) * (p1 * q2) < (p2 * q1) * (p2 * q1) := nat_mul_sq_lt _ _ h
  have h1 : (p1 * p1) * (q2 * q2) = (p1 * q2) * (p1 * q2) := nat_swap_mul p1 p1 q2 q2
  have h2 : (p2 * p2) * (q1 * q1) = (p2 * q1) * (p2 * q1) := nat_swap_mul p2 p2 q1 q1
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_comm (p2 * p2) (p1 * p1), h1, h2]
  exact Nat.add_lt_add_left hsq ((p1 * p1) * (p2 * p2))

theorem torsion_einstein_cartan_gap_strict_antitone (p1 q1 p2 q2 : Nat) (h : p1 * q2 < p2 * q1) :
    (q2 * q2) * (p1 * p1 + q1 * q1) < (q1 * q1) * (p2 * p2 + q2 * q2) := by
  have hsq : (p1 * q2) * (p1 * q2) < (p2 * q1) * (p2 * q1) := nat_mul_sq_lt _ _ h
  have h1 : (q2 * q2) * (p1 * p1) = (p1 * q2) * (p1 * q2) := by
    rw [Nat.mul_comm (q2 * q2) (p1 * p1)]
    exact nat_swap_mul p1 p1 q2 q2
  have h2 : (q1 * q1) * (p2 * p2) = (p2 * q1) * (p2 * q1) := by
    rw [Nat.mul_comm (q1 * q1) (p2 * p2)]
    exact nat_swap_mul p2 p2 q1 q1
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_comm (q1 * q1) (q2 * q2), h1, h2]
  exact Nat.add_lt_add_right hsq ((q2 * q2) * (q1 * q1))

theorem torsion_prefactor_complement_exact (p q s : Nat) (hs : s = p * p + q * q) :
    (p * p) * s + (q * q) * s = s * s := by
  rw [← nat_add_mul, ← hs]

theorem mercuri_nieh_yan_gamma_cancellation (p q : Nat) :
    sEq (sSub (sAdd ⟨(p * p) * (p * p), 0⟩ ⟨2 * (p * p) * (q * q), 0⟩) ⟨(p * p) * (q * q), 0⟩)
      ⟨(p * p) * (p * p + q * q), 0⟩ := by
  change (((p * p) * (p * p) + 2 * (p * p) * (q * q)) + 0) + 0 =
    (p * p) * (p * p + q * q) + ((0 + 0) + (p * p) * (q * q))
  rw [Nat.add_zero, Nat.add_zero, Nat.zero_add, Nat.mul_add]
  have h2 : 2 * (p * p) * (q * q) = (p * p) * (q * q) + (p * p) * (q * q) := by
    rw [nat_mul_assoc 2 (p * p) (q * q), Nat.mul_comm 2 ((p * p) * (q * q)),
        Nat.mul_succ, Nat.mul_one]
  rw [h2, Nat.add_assoc]

theorem holst_bivector_det_pos_for_real_gamma (p q : Nat) (hq : 0 < q) :
    0 < (p * p + q * q) * (p * p + q * q) * (p * p + q * q) := by
  have hd : 0 < p * p + q * q := torsion_denom_pos p q hq
  exact Nat.mul_pos (Nat.mul_pos hd hd) hd

/- Group B: Radius-independence of Omega_c^2, extensive puncture scaling, CS level, LVK bounds -/

theorem extensive_puncture_area_cancellation (pi g0 gJ ge1 R2 aBar : Nat) :
    (g0 * g0 * gJ * (4 * pi * R2 * ge1)) * aBar =
      (pi * g0 * g0 * gJ * ge1) * (4 * R2 * aBar) := by
  calc
    (g0 * g0 * gJ * (4 * pi * R2 * ge1)) * aBar
        = (g0 * g0 * gJ) * ((4 * pi * R2 * ge1) * aBar) := by rw [nat_mul_assoc]
    _ = (g0 * g0 * gJ) * (((pi * (4 * R2)) * ge1) * aBar) := by
          rw [Nat.mul_comm 4 pi, nat_mul_assoc pi 4 R2]
    _ = (g0 * g0 * gJ) * ((pi * ge1) * (4 * R2 * aBar)) := by
          rw [nat_mul_assoc pi (4 * R2) ge1, Nat.mul_comm (4 * R2) ge1,
              ← nat_mul_assoc pi ge1 (4 * R2), nat_mul_assoc (pi * ge1) (4 * R2) aBar]
    _ = ((g0 * g0 * gJ) * (pi * ge1)) * (4 * R2 * aBar) := by rw [← nat_mul_assoc]
    _ = (pi * g0 * g0 * gJ * ge1) * (4 * R2 * aBar) := by
          rw [← nat_mul_assoc (g0 * g0 * gJ) pi ge1, Nat.mul_comm (g0 * g0 * gJ) pi,
              ← nat_mul_assoc pi (g0 * g0) gJ, ← nat_mul_assoc pi g0 g0]

theorem omega_c_sq_radius_invariant (pi g0 gJ ge1 R1sq R2sq : Nat) :
    (g0 * g0 * gJ * (4 * pi * R1sq * ge1)) * (4 * R2sq) =
      (g0 * g0 * gJ * (4 * pi * R2sq * ge1)) * (4 * R1sq) := by
  have h1 := extensive_puncture_area_cancellation pi g0 gJ ge1 R1sq (4 * R2sq)
  have h2 := extensive_puncture_area_cancellation pi g0 gJ ge1 R2sq (4 * R1sq)
  rw [h1, h2]
  have hcomm : 4 * R1sq * (4 * R2sq) = 4 * R2sq * (4 * R1sq) := Nat.mul_comm _ _
  rw [hcomm]

theorem omega_c_sq_strict_monotone_in_stiffness (pi g0 gJ g1 g2 : Nat)
    (hpi : 0 < pi) (hg0 : 0 < g0) (hgJ : 0 < gJ) (h : g1 < g2) :
    pi * g0 * g0 * gJ * g1 < pi * g0 * g0 * gJ * g2 := by
  have hpos : 0 < pi * g0 * g0 * gJ :=
    Nat.mul_pos (Nat.mul_pos (Nat.mul_pos hpi hg0) hg0) hgJ
  exact Nat.mul_lt_mul_of_pos_left h hpos

theorem nonextensive_suppressed_by_puncture_count (omegaSqNonext Np : Nat)
    (ho : 0 < omegaSqNonext) (hN : 1 < Np) :
    omegaSqNonext < omegaSqNonext * Np := by
  have h := Nat.mul_lt_mul_of_pos_left hN ho
  rwa [Nat.mul_one] at h

theorem cs_level_brown_york_identity (pi G Emax gamma hbar : Nat) :
    (4 * pi * (G * Emax) * (G * Emax)) * (gamma * hbar) =
      (4 * pi * gamma * G * hbar) * (G * Emax * Emax) := by
  have hge : (G * Emax) * (G * Emax) = G * (G * Emax * Emax) := by
    rw [nat_mul_assoc G Emax (G * Emax), ← nat_mul_assoc Emax G Emax,
        Nat.mul_comm Emax G, nat_mul_assoc G Emax Emax, ← nat_mul_assoc G Emax Emax]
  calc
    (4 * pi * (G * Emax) * (G * Emax)) * (gamma * hbar)
        = (4 * pi) * (((G * Emax) * (G * Emax)) * (gamma * hbar)) := by
          rw [nat_mul_assoc (4 * pi) (G * Emax) (G * Emax), nat_mul_assoc (4 * pi)]
    _ = (4 * pi) * ((G * (G * Emax * Emax)) * (gamma * hbar)) := by rw [hge]
    _ = (4 * pi) * ((gamma * G * hbar) * (G * Emax * Emax)) := by
          rw [Nat.mul_comm (G * (G * Emax * Emax)) (gamma * hbar),
              ← nat_mul_assoc (gamma * hbar) G (G * Emax * Emax),
              nat_mul_assoc gamma hbar G, Nat.mul_comm hbar G, ← nat_mul_assoc gamma G hbar]
    _ = (4 * pi * gamma * G * hbar) * (G * Emax * Emax) := by
          rw [← nat_mul_assoc (4 * pi) (gamma * G * hbar),
              ← nat_mul_assoc (4 * pi) (gamma * G) hbar,
              ← nat_mul_assoc (4 * pi) gamma G]

theorem lvk_tighter_kerr_bound_raises_stiffness_floor (kMap base eps1 eps2 : Nat)
    (hk : 0 < kMap) (hb : 0 < base) (h : eps1 < eps2) :
    kMap * base * eps1 < kMap * base * eps2 := by
  exact Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos hk hb)

/- Group C: R3 (+1) vs R4 (-2) slope separation, inverse-square horizon scaling, C1a-N1 counts -/

theorem r3_r4_opposite_slope_product_neg (s3 s4 : SInt) (h3 : sPos s3) (h4 : sNegP s4) :
    sNegP (sMul s3 s4) := by
  exact sMul_neg_of_pos_neg s3 s4 h3 h4

theorem r3_r4_canonical_slope_gap (s3 s4 : SInt) (h3 : s3 = sOfNat 1) (h4 : s4 = sNegNat 2) :
    sEq (sSub s3 s4) (sOfNat 3) ∧ sEq (sMul s3 s4) (sNegNat 2) := by
  rw [h3, h4]
  exact ⟨rfl, rfl⟩

theorem horizon_area_inverse_square_antimonotone (C e1 e2 : Nat) (hC : 0 < C) (he : e1 < e2) :
    C * (e1 * e1) < C * (e2 * e2) := by
  exact Nat.mul_lt_mul_of_pos_left (nat_mul_sq_lt e1 e2 he) hC

theorem sub_species_energy_exceeds_area_floor (AH Amin E Lam : Nat)
    (heq : AH * (E * E) = Amin * (Lam * Lam)) (hA : 0 < Amin) (hLam : E < Lam) :
    Amin < AH := by
  exact nat_mul_lt_of_mul_eq AH Amin (E * E) (Lam * Lam) heq hA (nat_mul_sq_lt E Lam hLam)

theorem species_weight_weyl_dirac_equivalence (nS nD nV : Nat) :
    nS + 3 * (2 * nD) + 12 * nV = nS + 6 * nD + 12 * nV := by
  rw [← nat_mul_assoc 3 2 nD]

theorem running_G_gamma_preserves_r4_monotone_order (A G1 g1 G2 g2 : Nat)
    (hA : 0 < A) (hG : G1 * g1 < G2 * g2) :
    A * (G1 * g1) < A * (G2 * g2) := by
  exact Nat.mul_lt_mul_of_pos_left hG hA

/- Group D: Algebraic fixed-point and symmetry identities of the coupled Holst FRG system -/

theorem frg_uv_fp_requires_antiscreening (g pi12 : Nat) (Btot : SInt)
    (hp : 0 < pi12) (hfp : sEq (sAdd (sOfNat pi12) (sMul Btot (sOfNat g))) sZero) :
    sNegP Btot := by
  change (pi12 + (Btot.p * g + Btot.n * 0)) + 0 = 0 + (0 + (Btot.p * 0 + Btot.n * g)) at hfp
  rw [Nat.mul_zero, Nat.mul_zero, Nat.add_zero, Nat.add_zero, Nat.zero_add, Nat.zero_add, Nat.zero_add] at hfp
  have hlt : Btot.p * g < Btot.n * g := by
    rw [← hfp, Nat.add_comm]
    exact Nat.lt_add_of_pos_right hp
  exact nat_lt_of_mul_lt_right Btot.p Btot.n g hlt

theorem frg_minimal_matter_destabilizes_beyond_grav (Bgrav nS nD nV : Nat)
    (h : Bgrav + 4 * nV < nS + 2 * nD) :
    sPos (sSub ⟨nS + 2 * nD, 4 * nV⟩ (sOfNat Bgrav)) := by
  unfold sPos sSub sAdd sNeg sOfNat
  rw [Nat.add_zero, Nat.add_comm (4 * nV) Bgrav]
  exact h

theorem frg_nonminimal_scalar_restores_antiscreening (Bmin sixXi : Nat)
    (h : Bmin < sixXi) :
    sNegP (sSub (sOfNat Bmin) (sOfNat sixXi)) := by
  unfold sNegP sSub sAdd sNeg sOfNat
  rw [Nat.add_zero, Nat.zero_add]
  exact h

theorem frg_holst_gamma_zero_fixed_point (g fPlus fMinus : SInt) :
    sEq (sMul (sMul g sZero) (sSub (sMul sZero fMinus) fPlus)) sZero := by
  unfold sEq sMul sZero
  rw [Nat.mul_zero, Nat.mul_zero, Nat.add_zero, Nat.add_zero, Nat.zero_mul, Nat.zero_mul]

theorem frg_daum_reuter_dual_chart_identity (g ghat fPlus fMinus : SInt) :
    sEq (sMul (sNeg (sMul ghat ghat)) (sMul g (sSub fMinus (sMul ghat fPlus))))
      (sMul (sMul g (sMul ghat ghat)) (sSub (sMul ghat fPlus) fMinus)) := by
  have hneg_sub : ∀ x y : SInt, sNeg (sSub x y) = sSub y x := by
    intro x y
    change (⟨x.n + y.p, x.p + y.n⟩ : SInt) = ⟨y.p + x.n, y.n + x.p⟩
    rw [Nat.add_comm x.n y.p, Nat.add_comm x.p y.n]
  have hneg_mul : ∀ u v : SInt, sMul (sNeg u) v = sNeg (sMul u v) := by
    intro u v; unfold sNeg sMul; rw [Nat.add_comm (u.n * v.p), Nat.add_comm (u.n * v.n)]
  have hmul_neg : ∀ u v : SInt, sMul u (sNeg v) = sNeg (sMul u v) := by
    intro u v; unfold sNeg sMul; rw [Nat.add_comm (u.p * v.n), Nat.add_comm (u.p * v.p)]
  have hmul_comm_s : ∀ u v : SInt, sMul u v = sMul v u := by
    intro u v; unfold sMul
    have c1 : u.p * v.p + u.n * v.n = v.p * u.p + v.n * u.n := by
      rw [Nat.mul_comm u.p v.p, Nat.mul_comm u.n v.n]
    have c2 : u.p * v.n + u.n * v.p = v.p * u.n + v.n * u.p := by
      rw [Nat.mul_comm u.p v.n, Nat.mul_comm u.n v.p, Nat.add_comm]
    rw [c1, c2]
  have hmul_assoc_s : ∀ u v w : SInt, sMul (sMul u v) w = sMul u (sMul v w) := by
    intro u v w; unfold sMul
    have c1 : (u.p * v.p + u.n * v.n) * w.p + (u.p * v.n + u.n * v.p) * w.n =
        u.p * (v.p * w.p + v.n * w.n) + u.n * (v.p * w.n + v.n * w.p) := by
      rw [nat_add_mul, nat_add_mul, Nat.mul_add, Nat.mul_add,
          nat_mul_assoc, nat_mul_assoc, nat_mul_assoc, nat_mul_assoc,
          nat_swap_add (u.p * (v.p * w.p)) (u.n * (v.n * w.p)) (u.p * (v.n * w.n)) (u.n * (v.p * w.n)),
          Nat.add_comm (u.n * (v.n * w.p)) (u.n * (v.p * w.n))]
    have c2 : (u.p * v.p + u.n * v.n) * w.n + (u.p * v.n + u.n * v.p) * w.p =
        u.p * (v.p * w.n + v.n * w.p) + u.n * (v.p * w.p + v.n * w.n) := by
      rw [nat_add_mul, nat_add_mul, Nat.mul_add, Nat.mul_add,
          nat_mul_assoc, nat_mul_assoc, nat_mul_assoc, nat_mul_assoc,
          nat_swap_add (u.p * (v.p * w.n)) (u.n * (v.n * w.n)) (u.p * (v.n * w.p)) (u.n * (v.p * w.p)),
          Nat.add_comm (u.n * (v.n * w.n)) (u.n * (v.p * w.p))]
    rw [c1, c2]
  have heq : sMul (sNeg (sMul ghat ghat)) (sMul g (sSub fMinus (sMul ghat fPlus))) =
      sMul (sMul g (sMul ghat ghat)) (sSub (sMul ghat fPlus) fMinus) := by
    rw [hneg_mul, ← hmul_assoc_s, hmul_comm_s (sMul ghat ghat) g, ← hmul_neg, hneg_sub]
  rw [heq]
  rfl

theorem frg_bs_lorentzian_beta_gamma_neg_below_fp (g p q : Nat)
    (hg : 0 < g) (hq : 0 < q) (h : 23 * (p * p) < 5 * (q * q)) :
    sNegP (sMul (sOfNat (g * (p * p + q * q))) (sSub (sOfNat (23 * (p * p))) (sOfNat (5 * (q * q))))) := by
  have hden : 0 < g * (p * p + q * q) := Nat.mul_pos hg (torsion_denom_pos p q hq)
  have h1 : sPos (sOfNat (g * (p * p + q * q))) := hden
  have h2 : sNegP (sSub (sOfNat (23 * (p * p))) (sOfNat (5 * (q * q)))) := by
    unfold sNegP sSub sAdd sNeg sOfNat
    rw [Nat.add_zero, Nat.zero_add]
    exact h
  exact sMul_neg_of_pos_neg _ _ h1 h2

theorem frg_bs_lorentzian_beta_gamma_pos_above_fp (g p q : Nat)
    (hg : 0 < g) (hq : 0 < q) (h : 5 * (q * q) < 23 * (p * p)) :
    sPos (sMul (sOfNat (g * (p * p + q * q))) (sSub (sOfNat (23 * (p * p))) (sOfNat (5 * (q * q))))) := by
  have hden : 0 < g * (p * p + q * q) := Nat.mul_pos hg (torsion_denom_pos p q hq)
  have h1 : sPos (sOfNat (g * (p * p + q * q))) := hden
  have h2 : sPos (sSub (sOfNat (23 * (p * p))) (sOfNat (5 * (q * q)))) := by
    unfold sPos sSub sAdd sNeg sOfNat
    rw [Nat.add_zero, Nat.zero_add]
    exact h
  exact sMul_pos_of_pos_pos _ _ h1 h2

theorem frg_holst_gamma_reflection_antisymmetry (g gamma A B : SInt) :
    sMul (sMul g (sNeg gamma)) (sAdd A (sMul (sMul (sNeg gamma) (sNeg gamma)) B)) =
      sNeg (sMul (sMul g gamma) (sAdd A (sMul (sMul gamma gamma) B))) := by
  have hneg_sq : sMul (sNeg gamma) (sNeg gamma) = sMul gamma gamma := by
    unfold sNeg sMul
    rw [Nat.add_comm (gamma.n * gamma.n), Nat.add_comm (gamma.n * gamma.p)]
  have hmul_neg : ∀ u v : SInt, sMul u (sNeg v) = sNeg (sMul u v) := by
    intro u v; unfold sNeg sMul; rw [Nat.add_comm (u.p * v.n), Nat.add_comm (u.p * v.p)]
  have hneg_mul : ∀ u v : SInt, sMul (sNeg u) v = sNeg (sMul u v) := by
    intro u v; unfold sNeg sMul; rw [Nat.add_comm (u.n * v.p), Nat.add_comm (u.n * v.n)]
  rw [hneg_sq, hmul_neg, hneg_mul]

end Wave57B5MasterHolst
