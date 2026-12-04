/-!
  Wave 14 Gate 3 -- Paper II nonlinear corner charges and the positive causal-diamond regulator.
  Machine-checked finite algebraic certificates in pure Lean 4 core (Init only).

  Compile (Lean 4.36.0, offline, no Mathlib / Std / Batteries):
    ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean \
      exploratory/wave14_gate3_nonlinear_corner_regulator/wave14_gate3_theorems.lean

  SCOPE (read this first)
  -----------------------
  This file certifies finite algebra over the integers (rational statements are cross-multiplied).
  It does not prove gravitational consistency, does not construct a Type II_1 algebra, and does not
  prove any inequality involving pi: the one pi-dependent statement takes a rational upper bound
  P/Q (pi <= P/Q, 7 P <= 22 Q) as a hypothesis.

    A. Projector rigidity (Module 2). The orthogonal split a b = a (r b) + ((1-r) a)((1-r) b) behind
       both the optical identity and W3 + Q-flux = 0 holds for all a, b iff r (1 - r) = 0. Scalar,
       scaled-rational and two-mode forms; the defect r (1 - r) a b; its sign for 0 <= r <= 1.
    B. Regulating the dynamics instead (Module 2): the K-matrix form T = K/(1 - i K/2) obeys elastic
       unitarity Im T = |T|^2/2 for every real K, in cleared-denominator form.
    C. Positive cone (Module 2): positive rescaling of the states keeps a point in the cone.
    D. Corner spectrum and uncertainty (Module 1): (l-1) l (l+1) (l+2) vanishes at l = 0, 1 and is
       positive for l >= 2; nu_l > 1 for every l >= 2 under the rational pi hypothesis; the per-mode
       Robertson-Schroedinger identity and its sign in both directions; two- and three-term
       Lagrange identities and the Cauchy-Schwarz step for many modes.
    E. Bondi balance (Module 1): the quadratic flux bounds the momentum, |P| <= E, for three
       direction cosines in [-1, 1].
    F. Finite-k data (Module 2): Chebyshev / q-number identities [n-1][n+1] = [n]^2 - 1, total
       quantum dimensions 2, 4, 12 at k = 1, 2, 4, Temperley-Lieb 4-point Gram determinant.
    G. Diamond backreaction (Module 3): A/A_Lambda = 1 - Omega_m in cleared form; monotone
       dark-sector entropy forces 1 + w >= 0; the fixed-rate relaxation is non-phantom.

  Every theorem below is printed with `#print axioms` at the end of the file.
-/

namespace Wave14Gate3

/-! ## Helpers -/

theorem sq_nonneg' (x : Int) : 0 <= x * x := by
  by_cases h : 0 <= x
  · exact Int.mul_nonneg h h
  · have h' : 0 <= -x := by omega
    have hm := Int.mul_nonneg h' h'
    rwa [Int.neg_mul_neg] at hm

/-! ## A. Projector rigidity -/

/-- (A1) The orthogonal split and its defect, for every a, b, r. -/
theorem split_with_defect (a b r : Int) :
    a * b = a * (r * b) + ((1 - r) * a) * ((1 - r) * b) + r * (1 - r) * (a * b) := by
  grind

/-- (A2) Rigidity: if the split holds for all a, b then r = 0 or r = 1. -/
theorem projector_rigidity (r : Int)
    (h : forall a b : Int, a * b = a * (r * b) + ((1 - r) * a) * ((1 - r) * b)) :
    r = 0 \/ r = 1 := by
  have h1 := h 1 1
  have h2 := split_with_defect 1 1 r
  have h0 : r * (1 - r) * (1 * 1) = 0 := by omega
  have h3 : r * (1 - r) = 0 := by
    have : r * (1 - r) * (1 * 1) = r * (1 - r) := by
      rw [Int.mul_one, Int.mul_one]
    rw [this] at h0
    exact h0
  rcases Int.mul_eq_zero.mp h3 with h4 | h4
  · exact Or.inl h4
  · exact Or.inr (by omega)

/-- (A3) Converse: a projector weight satisfies the split for all a, b. -/
theorem projector_passes (r : Int) (hr : r = 0 \/ r = 1) (a b : Int) :
    a * b = a * (r * b) + ((1 - r) * a) * ((1 - r) * b) := by
  rcases hr with h | h <;> subst h <;> grind

/-- (A4) Scaled-rational weight p/q: q^2 a b = q a (p b) + ((q-p) a)((q-p) b) + p (q-p) a b. -/
theorem scaled_split (a b p q : Int) :
    q * q * (a * b) = q * a * (p * b) + ((q - p) * a) * ((q - p) * b) + p * (q - p) * (a * b) := by
  grind

/-- (A5) Scaled rigidity: the defect-free split at a = b = 1 forces p = 0 or p = q. -/
theorem scaled_rigidity (p q : Int)
    (h : q * q * (1 * 1) = q * 1 * (p * 1) + ((q - p) * 1) * ((q - p) * 1)) :
    p = 0 \/ p = q := by
  have h2 := scaled_split 1 1 p q
  have h0 : p * (q - p) * (1 * 1) = 0 := by omega
  rw [Int.mul_one, Int.mul_one] at h0
  rcases Int.mul_eq_zero.mp h0 with h4 | h4
  · exact Or.inl h4
  · exact Or.inr (by omega)

/-- (A6) For 0 <= p/q <= 1 the defect weight p (q - p) is non-negative: a positive but
    non-idempotent regulator (heat kernel, Fejer) always loses, never gains, optical weight. -/
theorem defect_weight_nonneg (p q : Int) (h0 : 0 <= p) (h1 : p <= q) : 0 <= p * (q - p) :=
  Int.mul_nonneg h0 (by omega)

/-- (A7) Two modes: if the two-mode defect vanishes for all inputs, both weights are 0 or 1. -/
theorem two_mode_rigidity (r1 r2 : Int)
    (h : forall a1 a2 : Int, r1 * (1 - r1) * (a1 * a1) + r2 * (1 - r2) * (a2 * a2) = 0) :
    (r1 = 0 \/ r1 = 1) /\ (r2 = 0 \/ r2 = 1) := by
  have e1 := h 1 0
  have e2 := h 0 1
  simp only [Int.mul_zero, Int.mul_one, Int.add_zero, Int.zero_add] at e1 e2
  constructor
  · rcases Int.mul_eq_zero.mp e1 with h4 | h4
    · exact Or.inl h4
    · exact Or.inr (by omega)
  · rcases Int.mul_eq_zero.mp e2 with h4 | h4
    · exact Or.inl h4
    · exact Or.inr (by omega)

/-! ## B. K-matrix unitarisation -/

/-- (B1) With T = K/(1 - i K/2) = 2K(2 + iK)/D, D = 4 + K^2: Re T D = 4K, Im T D = 2K^2, and
    |T|^2 D^2 = (4K)^2 + (2K^2)^2 = 2 (Im T D) D, i.e. Im T = |T|^2/2 for every real K. -/
theorem kmatrix_elastic_unitarity (K : Int) :
    (4 * K) * (4 * K) + (2 * K * K) * (2 * K * K) = 2 * (2 * K * K) * (4 + K * K) := by
  grind

/-- (B2) Im T >= 0 for every real K (cleared denominator D = 4 + K^2 > 0). -/
theorem kmatrix_im_nonneg (K : Int) : 0 <= 2 * K * K /\ 0 < 4 + K * K := by
  have h := sq_nonneg' K
  constructor
  · have : 2 * K * K = 2 * (K * K) := by rw [Int.mul_assoc]
    rw [this]
    omega
  · omega

/-! ## C. Positive cone -/

/-- (C1) Positive rescaling of the states c_i -> l_i c_i keeps b on the same ray of the cone:
    l1 l2 b = (w1 l2)(l1 c1) + (w2 l1)(l2 c2) with non-negative new weights. -/
theorem cone_rescaling (b c1 c2 w1 w2 l1 l2 : Int) (hw1 : 0 <= w1) (hw2 : 0 <= w2)
    (hl1 : 0 < l1) (hl2 : 0 < l2) (h : b = w1 * c1 + w2 * c2) :
    l1 * l2 * b = (w1 * l2) * (l1 * c1) + (w2 * l1) * (l2 * c2) /\
      0 <= w1 * l2 /\ 0 <= w2 * l1 /\ 0 < l1 * l2 := by
  refine And.intro ?_ (And.intro (Int.mul_nonneg hw1 (by omega))
    (And.intro (Int.mul_nonneg hw2 (by omega)) (Int.mul_pos hl1 hl2)))
  subst h
  grind

/-! ## D. Corner spectrum and uncertainty -/

/-- (D1) The spin-2 factor (l-1) l (l+1) (l+2) vanishes at l = 0, 1 (no l = 0, 1 radiative
    modes, the linear eth-bar^2 N projection is empty there). -/
theorem spin2_factor_zero_at_l01 :
    ((0 : Int) - 1) * 0 * (0 + 1) * (0 + 2) = 0 /\ ((1 : Int) - 1) * 1 * (1 + 1) * (1 + 2) = 0 := by
  decide

/-- (D2) ... and is positive for every l >= 2. -/
theorem spin2_factor_pos (l : Int) (hl : 2 <= l) : 0 < (l - 1) * l * (l + 1) * (l + 2) := by
  have a : 0 < l - 1 := by omega
  have b : 0 < l := by omega
  have c : 0 < l + 1 := by omega
  have d : 0 < l + 2 := by omega
  exact Int.mul_pos (Int.mul_pos (Int.mul_pos a b) c) d

/-- (D3) Track 1's corner identity (restated):
    3 N(l) - 192 X(l) = 144 l^4 + 288 l^3 + 180 l^2 + 36 l + 27,
    N(l) = [(2l-1)(2l+1)(2l+3)]^2, X(l) = (l-1) l^2 (l+1)^2 (l+2). -/
theorem corner_identity (l : Int) :
    3 * (((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) * ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)))
      - 192 * ((l - 1) * (l * l) * ((l + 1) * (l + 1)) * (l + 2))
      = 144 * (l * l * l * l) + 288 * (l * l * l) + 180 * (l * l) + 36 * l + 27 := by
  grind

/-- (D4) nu_l > 1 for every l >= 2, given a rational upper bound pi <= P/Q with 7 P <= 22 Q
    (the bound pi <= P/Q itself is a hypothesis about the reals and is not used or proved here):
    6 P^2 X(l) < Q^2 N(l), i.e. 6 (P/Q)^2 X < N, hence nu_l^2 = N/(6 pi^2 X) > 1. -/
theorem nu_gt_one_of_rational_pi (P Q l : Int) (hP : 0 < P) (hQ : 0 < Q) (hPQ : 7 * P <= 22 * Q)
    (hl : 2 <= l) :
    6 * (P * P) * ((l - 1) * (l * l) * ((l + 1) * (l + 1)) * (l + 2)) <
      (Q * Q) * (((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) * ((2 * l - 1) * (2 * l + 1) * (2 * l + 3))) := by
  -- names for the two polynomials
  generalize hX : (l - 1) * (l * l) * ((l + 1) * (l + 1)) * (l + 2) = X
  generalize hN : ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) * ((2 * l - 1) * (2 * l + 1) * (2 * l + 3)) = N
  have hid := corner_identity l
  rw [hX, hN] at hid
  have h2 : 0 <= l * l := sq_nonneg' l
  have h3 : 0 <= l * l * l := Int.mul_nonneg h2 (by omega)
  have h4 : 0 <= l * l * l * l := Int.mul_nonneg h3 (by omega)
  have hNX : 64 * X < N := by omega
  have hXpos : 0 < X := by
    rw [<- hX]
    have a : 0 < l - 1 := by omega
    have b : 0 < l * l := Int.mul_pos (by omega) (by omega)
    have c : 0 < (l + 1) * (l + 1) := Int.mul_pos (by omega) (by omega)
    have d : 0 < l + 2 := by omega
    exact Int.mul_pos (Int.mul_pos (Int.mul_pos a b) c) d
  -- (7P)^2 <= (22Q)^2
  have h7 : 7 * P * (7 * P) <= 22 * Q * (22 * Q) :=
    Int.mul_le_mul hPQ hPQ (by omega) (by omega)
  have hPP : 49 * (P * P) <= 484 * (Q * Q) := by
    have e1 : 7 * P * (7 * P) = 49 * (P * P) := by grind
    have e2 : 22 * Q * (22 * Q) = 484 * (Q * Q) := by grind
    omega
  have hQQ : 0 < Q * Q := Int.mul_pos hQ hQ
  -- multiply by X > 0 and by Q^2 > 0
  have m1 : 49 * (P * P) * X <= 484 * (Q * Q) * X := Int.mul_le_mul_of_nonneg_right hPP (by omega)
  have m2 : (Q * Q) * (64 * X) < (Q * Q) * N := Int.mul_lt_mul_of_pos_left hNX hQQ
  have e3 : 49 * (P * P) * X = 49 * (P * P * X) := by grind
  have e4 : 484 * (Q * Q) * X = 484 * (Q * Q * X) := by grind
  have e5 : (Q * Q) * (64 * X) = 64 * (Q * Q * X) := by grind
  have e6 : 6 * (P * P) * X = 6 * (P * P * X) := by grind
  have hQQX : 0 < Q * Q * X := Int.mul_pos hQQ hXpos
  rw [e3, e4] at m1
  rw [e5] at m2
  rw [e6]
  omega

/-- (D5) Per-mode Robertson-Schroedinger, with nu = p/q (scaled by q^4):
    Var(q^2) Var(D) - |<[q^2, D]>|^2/4 = nu^2 (nu^2 + 1)/8 - 2 nu^2/8 = nu^2 (nu^2 - 1)/8. -/
theorem robertson_mode_identity (p q : Int) :
    p * p * (p * p + q * q) - 2 * (p * p) * (q * q) = p * p * (p * p - q * q) := by
  grind

/-- (D6) The bound holds when nu = p/q >= 1 ... -/
theorem robertson_mode_nonneg (p q : Int) (hq : 0 < q) (h : q <= p) :
    0 <= p * p * (p * p - q * q) := by
  have hpp : q * q <= p * p := Int.mul_le_mul h h (by omega) (by omega)
  exact Int.mul_nonneg (sq_nonneg' p) (by omega)

/-- (D7) ... and fails for every sub-vacuum mode 0 < nu < 1 (Module 1's negative controls). -/
theorem robertson_mode_fails_subvacuum (p q : Int) (hp : 0 < p) (h : p < q) :
    p * p * (p * p - q * q) < 0 := by
  have hpp : p * p < q * q := by
    have a : p * p < q * p := Int.mul_lt_mul_of_pos_right h hp
    have b : q * p < q * q := Int.mul_lt_mul_of_pos_left h (by omega)
    omega
  exact Int.mul_neg_of_pos_of_neg (Int.mul_pos hp hp) (by omega)

/-- (D8) Lagrange identity, two terms. -/
theorem lagrange2 (a1 a2 b1 b2 : Int) :
    (a1 * a1 + a2 * a2) * (b1 * b1 + b2 * b2) - (a1 * b1 + a2 * b2) * (a1 * b1 + a2 * b2)
      = (a1 * b2 - a2 * b1) * (a1 * b2 - a2 * b1) := by
  grind

/-- (D9) Lagrange identity, three terms. -/
theorem lagrange3 (a1 a2 a3 b1 b2 b3 : Int) :
    (a1 * a1 + a2 * a2 + a3 * a3) * (b1 * b1 + b2 * b2 + b3 * b3)
      - (a1 * b1 + a2 * b2 + a3 * b3) * (a1 * b1 + a2 * b2 + a3 * b3)
      = (a1 * b2 - a2 * b1) * (a1 * b2 - a2 * b1) + (a1 * b3 - a3 * b1) * (a1 * b3 - a3 * b1)
        + (a2 * b3 - a3 * b2) * (a2 * b3 - a3 * b2) := by
  grind

/-- (D10) Cauchy-Schwarz step of the multimode Robertson bound: (sum nu)^2 <= 3 sum nu^2. -/
theorem cauchy_schwarz3 (a1 a2 a3 : Int) :
    (a1 + a2 + a3) * (a1 + a2 + a3) <= 3 * (a1 * a1 + a2 * a2 + a3 * a3) := by
  have h := lagrange3 a1 a2 a3 1 1 1
  have s1 := sq_nonneg' (a1 * 1 - a2 * 1)
  have s2 := sq_nonneg' (a1 * 1 - a3 * 1)
  have s3 := sq_nonneg' (a2 * 1 - a3 * 1)
  simp only [Int.mul_one] at h s1 s2 s3
  have e : (1 : Int) + 1 + 1 = 3 := by decide
  rw [e] at h
  have c : (a1 * a1 + a2 * a2 + a3 * a3) * 3 = 3 * (a1 * a1 + a2 * a2 + a3 * a3) := Int.mul_comm _ _
  omega

/-! ## E. Bondi balance at l = 0, 1 -/

theorem term_bound (a n : Int) (ha : 0 <= a) (hn1 : -1 <= n) (hn2 : n <= 1) :
    -a <= n * a /\ n * a <= a := by
  have u := Int.mul_nonneg (show 0 <= 1 - n by omega) ha
  have v := Int.mul_nonneg (show 0 <= 1 + n by omega) ha
  have e1 : (1 - n) * a = a - n * a := by grind
  have e2 : (1 + n) * a = a + n * a := by grind
  rw [e1] at u
  rw [e2] at v
  exact And.intro (by omega) (by omega)

/-- (E1) |P| <= E: with flux weights a_i = |N_i|^2 >= 0 (energy E = sum a_i) and direction
    cosines n_i in [-1, 1], the momentum flux sum n_i a_i lies in [-E, E]. -/
theorem momentum_flux_bounded_by_energy (a1 a2 a3 n1 n2 n3 : Int)
    (h1 : 0 <= a1) (h2 : 0 <= a2) (h3 : 0 <= a3)
    (m1 : -1 <= n1 /\ n1 <= 1) (m2 : -1 <= n2 /\ n2 <= 1) (m3 : -1 <= n3 /\ n3 <= 1) :
    -(a1 + a2 + a3) <= n1 * a1 + n2 * a2 + n3 * a3 /\ n1 * a1 + n2 * a2 + n3 * a3 <= a1 + a2 + a3 := by
  have t1 := term_bound a1 n1 h1 m1.1 m1.2
  have t2 := term_bound a2 n2 h2 m2.1 m2.2
  have t3 := term_bound a3 n3 h3 m3.1 m3.2
  exact And.intro (by omega) (by omega)

/-! ## F. Finite-k data -/

/-- (F1) Chebyshev q-numbers in delta = [2]: [3] = d^2 - 1, [4] = d^3 - 2d, [5] = d^4 - 3d^2 + 1,
    with [n-1][n+1] = [n]^2 - 1 for n = 2, 3, 4. -/
theorem qnumber_product_rule (d : Int) :
    1 * (d * d - 1) = d * d - 1 /\
    d * (d * d * d - 2 * d) = (d * d - 1) * (d * d - 1) - 1 /\
    (d * d - 1) * (d * d * d * d - 3 * (d * d) + 1) = (d * d * d - 2 * d) * (d * d * d - 2 * d) - 1 := by
  refine And.intro (by grind) (And.intro (by grind) (by grind))

/-- (F2) Total quantum dimensions D^2 = sum [n]_q^2 over the integrable window: k = 1 ([n]^2 = 1, 1),
    k = 2 (1, 2, 1) and k = 4 (1, 3, 4, 3, 1) give 2, 4 and 12 = (k+2)/(2 sin^2(pi/(k+2))). -/
theorem total_quantum_dimensions : (1 + 1 : Int) = 2 /\ (1 + 2 + 1 : Int) = 4 /\ (1 + 3 + 4 + 3 + 1 : Int) = 12 := by
  decide

/-- (F3) Temperley-Lieb Gram matrix on 4 points (two link states, d = delta^2):
    det [[d, delta], [delta, d]] = d^2 - d = d (d - 1) >= 0 iff d >= 1 (for d >= 0). -/
theorem tl4_gram_det (d : Int) (hd : 1 <= d) : d * d - d = d * (d - 1) /\ 0 <= d * (d - 1) := by
  refine And.intro (by grind) (Int.mul_nonneg (by omega) (by omega))

/-! ## G. Diamond backreaction (Gate 6 handoff) -/

/-- (G1) A/A_Lambda = H_Lambda^2/H^2 = L/(M + L) equals 1 - Omega_m = 1 - M/(M + L), cleared:
    L (M + L) = ((M + L) - M)(M + L), and 0 < L <= M + L. -/
theorem area_ratio_identity (M L : Int) (hM : 0 <= M) (hL : 0 < L) :
    L * (M + L) = ((M + L) - M) * (M + L) /\ 0 < L /\ L <= M + L := by
  refine And.intro (by grind) (And.intro hL (by omega))

/-- (G2) Monotone dark-sector entropy: dS_DE/dt = 9 H (1 + w)/(8 G^2 rho_DE). With H > 0 (and the
    positive factor cleared) dS_DE/dt >= 0 forces W = 1 + w >= 0. -/
theorem nonphantom_of_monotone_entropy (H W : Int) (hH : 0 < H) (h : 0 <= 9 * H * W) : 0 <= W := by
  by_cases hw : 0 <= W
  · exact hw
  · have hneg : W < 0 := by omega
    have : 9 * H * W < 0 := Int.mul_neg_of_pos_of_neg (Int.mul_pos (by decide) hH) hneg
    omega

/-- (G3) The fixed-rate relaxation d rho/dt = -G (rho - rho_inf) is non-phantom while rho >= rho_inf:
    1 + w = G (rho - rho_inf)/(3 H rho) has a non-negative numerator. -/
theorem relaxation_nonphantom (G R Rinf : Int) (hG : 0 <= G) (hR : Rinf <= R) : 0 <= G * (R - Rinf) :=
  Int.mul_nonneg hG (by omega)

end Wave14Gate3

#print axioms Wave14Gate3.sq_nonneg'
#print axioms Wave14Gate3.split_with_defect
#print axioms Wave14Gate3.projector_rigidity
#print axioms Wave14Gate3.projector_passes
#print axioms Wave14Gate3.scaled_split
#print axioms Wave14Gate3.scaled_rigidity
#print axioms Wave14Gate3.defect_weight_nonneg
#print axioms Wave14Gate3.two_mode_rigidity
#print axioms Wave14Gate3.kmatrix_elastic_unitarity
#print axioms Wave14Gate3.kmatrix_im_nonneg
#print axioms Wave14Gate3.cone_rescaling
#print axioms Wave14Gate3.spin2_factor_zero_at_l01
#print axioms Wave14Gate3.spin2_factor_pos
#print axioms Wave14Gate3.corner_identity
#print axioms Wave14Gate3.nu_gt_one_of_rational_pi
#print axioms Wave14Gate3.robertson_mode_identity
#print axioms Wave14Gate3.robertson_mode_nonneg
#print axioms Wave14Gate3.robertson_mode_fails_subvacuum
#print axioms Wave14Gate3.lagrange2
#print axioms Wave14Gate3.lagrange3
#print axioms Wave14Gate3.cauchy_schwarz3
#print axioms Wave14Gate3.term_bound
#print axioms Wave14Gate3.momentum_flux_bounded_by_energy
#print axioms Wave14Gate3.qnumber_product_rule
#print axioms Wave14Gate3.total_quantum_dimensions
#print axioms Wave14Gate3.tl4_gram_det
#print axioms Wave14Gate3.area_ratio_identity
#print axioms Wave14Gate3.nonphantom_of_monotone_entropy
#print axioms Wave14Gate3.relaxation_nonphantom
