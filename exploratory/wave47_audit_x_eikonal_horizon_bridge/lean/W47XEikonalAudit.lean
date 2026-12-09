/-!
# W47-XEIKONAL audit certificate (Lean 4.36.0, pure `Init`, no imports)

Exact integer and rational facts used by the cross-family audit of W46-EIKONAL-BRIDGE. Statements that involve
pi or ln 2 take rational bounds on them as hypotheses. The certificate checks arithmetic; it does not model the
eikonal phases, the K_0 transform or the Regge kernel, and it proves nothing about black-hole interiors.
-/

namespace W47XEikonalAudit

/-! ## 1. Area-to-level map A = 2 s, k = floor(A / 4), p = k + 2 -/

theorem area_map_s64 : 2 * 64 = 128 ∧ 128 / 4 = 32 ∧ 32 + 2 = 34 := by decide

theorem area_map_s100 : 2 * 100 = 200 ∧ 200 / 4 = 50 ∧ 50 + 2 = 52 := by decide

/-! ## 2. 3PM deflection coefficients in the two impact-parameter conventions

With y = theta / 2 = x + c x^3, sin y = y - y^3 / 6 and cos y = 1 - y^2 / 2 to third order:
* b_J convention, sin y = x cos y + x^3 cos^3 y: c - 1/6 = 1 - 1/2, so c = 2/3 and theta_3 = 4/3;
* b convention, sin y = x + x^3: c - 1/6 = 1, so c = 7/6 and theta_3 = 7/3. -/

theorem pm3_bJ_match : ((2 : Rat) / 3) - 1 / 6 = 1 - 1 / 2 := by decide +kernel

theorem pm3_bJ_coeff : (2 : Rat) * (2 / 3) = 4 / 3 := by decide +kernel

theorem pm3_b_match : ((7 : Rat) / 6) - 1 / 6 = 1 := by decide +kernel

theorem pm3_b_coeff : (2 : Rat) * (7 / 6) = 7 / 3 := by decide +kernel

theorem pm3_conventions_differ : (4 : Rat) / 3 ≠ 7 / 3 := by decide +kernel

/-- Theta_3PM / Theta_1PM = (theta_3 / 2) x^2; at x = R_s / b = 1 it is 2/3 (b_J) or 7/6 (b). -/
theorem breakdown_ratio_bJ : ((4 : Rat) / 3) / 2 = 2 / 3 := by decide +kernel

theorem breakdown_ratio_b : ((7 : Rat) / 3) / 2 = 7 / 6 := by decide +kernel

/-! ## 3. Two W46 certifications are identities -/

/-- Elastic cut: T = (s c, s^2) with s^2 + c^2 = 1 gives Im T - |T|^2 = 0 for every real phase. -/
theorem elastic_identity (s c : Rat) (h : s * s + c * c = 1) :
    s * s - ((s * c) * (s * c) + (s * s) * (s * s)) = 0 := by
  have e : s * s - ((s * c) * (s * c) + (s * s) * (s * s)) = s * s * (1 - (s * s + c * c)) := by grind
  rw [e, h]
  grind

/-- Shapiro check: a value compared with itself has zero error. -/
theorem shapiro_self (d : Rat) : d - d = 0 := by grind

/-! ## 4. Tightened ceiling F4: lambda = 0.01943270798886 M_P

`lam4` is the decimal value of the frozen gate; a_cell = 8 pi / lambda^2. -/

def lam4 : Rat := 1943270798886 / 100000000000000

def lam1 : Rat := 16465215319891 / 100000000000000

theorem lam4_sq : lam4 * lam4 = 944075349450758164710249 / 2500000000000000000000000000 := by decide +kernel

theorem lam1_sq : lam1 * lam1 = (16465215319891 * 16465215319891 : Rat) / 10000000000000000000000000000 := by
  decide +kernel

/-- floor(2^24 / a_cell) = 252: 252 a_cell <= 2^24 < 253 a_cell. -/
theorem f4_cells_2_24 (p : Rat) (h1 : 314159 / 100000 ≤ p) (h2 : p ≤ 31416 / 10000) :
    252 * (8 * p) ≤ 2 ^ 24 * (lam4 * lam4) ∧ 2 ^ 24 * (lam4 * lam4) < 253 * (8 * p) := by
  rw [lam4_sq]
  constructor <;> grind

/-- floor(2^23 / a_cell) = 126: 126 a_cell <= 2^23 < 127 a_cell. -/
theorem f4_cells_2_23 (p : Rat) (h1 : 314159 / 100000 ≤ p) (h2 : p ≤ 31416 / 10000) :
    126 * (8 * p) ≤ 2 ^ 23 * (lam4 * lam4) ∧ 2 ^ 23 * (lam4 * lam4) < 127 * (8 * p) := by
  rw [lam4_sq]
  constructor <;> grind

/-- N_cell = 2 floor((isqrt(a) + 1)^2 / 2): isqrt 252 = 15 gives 256. -/
theorem ncell_252 : 15 * 15 ≤ 252 ∧ 252 < 16 * 16 ∧ 2 * ((15 + 1) * (15 + 1) / 2) = 256 := by decide

/-- isqrt 126 = 11 gives 144. -/
theorem ncell_126 : 11 * 11 ≤ 126 ∧ 126 < 12 * 12 ∧ 2 * ((11 + 1) * (11 + 1) / 2) = 144 := by decide

/-- shells(A) = floor(log2 A) - 2 and dim_g = (shells + 3)^2 - 4 at A = 2^24 and 2^23. -/
theorem dims_2_24_2_23 : (24 - 2 + 3) * (24 - 2 + 3) - 4 = 621 ∧ (23 - 2 + 3) * (23 - 2 + 3) - 4 = 572 := by decide

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

/-- Catalan(128) = C(256, 128) / 129 <= 2^256, so 2 log Catalan(128) <= 512 ln 2. -/
theorem catalan128_le : fact 256 / (fact 128 * fact 128) / 129 ≤ 2 ^ 256 := by decide +kernel

/-- 2 ln 621 <= 19 ln 2. -/
theorem dim_term_le : 621 * 621 < 2 ^ 19 := by decide

/-- S(2^24) / ln 2 <= 512 + (48 * 256 - 1) + 19 = 12818 and S(2^23) / ln 2 >= 48 * 144 - 1 = 6911. -/
theorem entropy_bounds : 512 + (48 * 256 - 1) + 19 = 12818 ∧ 48 * 144 - 1 = 6911 := by decide

/-- alpha_cg(2^24) = log2(S(2^24) / S(2^23)) < 0.98: (12818 / 6911)^50 < 2^49. -/
theorem alpha_cg_f4_lt_098 : 12818 ^ 50 < 2 ^ 49 * 6911 ^ 50 := by decide +kernel

/-- the same bound gives alpha_cg(2^24) < 0.9: (12818 / 6911)^10 < 2^9. -/
theorem alpha_cg_f4_lt_090 : 12818 ^ 10 < 2 ^ 9 * 6911 ^ 10 := by decide +kernel

/-- species cell area 8 pi / lambda^2 exceeds 480 * 200 ln 2 (ln 2 <= 0.693148). -/
theorem f4_area_headroom_480 (p L : Rat) (hp : 314159 / 100000 ≤ p) (hL : L ≤ 693148 / 1000000) :
    96000 * L * (lam4 * lam4) < 8 * p := by
  rw [lam4_sq]
  grind

/-- A_min = 32 pi^2 / lambda^2 exceeds the largest W45 ladder area 65536 (pi^2 >= 9.8696): the W46 E3
    subdominance set is empty under F4. -/
theorem f4_amin_above_ladder (P2 : Rat) (h : 98696 / 10000 ≤ P2) : 65536 * (lam4 * lam4) < 32 * P2 := by
  rw [lam4_sq]
  grind

/-- Under the W46 ceiling 0.16465215319891 M_P, 8192 < A_min < 16384, so three ladder rungs lie above A_min. -/
theorem f1_amin_between (P2 : Rat) (h1 : 98696 / 10000 ≤ P2) (h2 : P2 ≤ 98697 / 10000) :
    8192 * (lam1 * lam1) < 32 * P2 ∧ 32 * P2 < 16384 * (lam1 * lam1) := by
  rw [lam1_sq]
  constructor <;> grind

/-! ## 5. Partial-wave clamp: j_eff = b sqrt(s) / 2 - 1/2 at b = 10 R_s and alpha = 25 is
125 m^2 / (4 pi) - 1/2, negative on every W46 rung (m = M_UV / M_P) when pi >= 3. -/

theorem jeff_clamped (p : Rat) (hp : 3 ≤ p) :
    125 * ((329 : Rat) / 243536) * (329 / 243536) < 2 * p ∧
    125 * ((1000 : Rat) / 243536) * (1000 / 243536) < 2 * p ∧
    125 * ((10000 : Rat) / 243536) * (10000 / 243536) < 2 * p ∧
    125 * ((40100 : Rat) / 243536) * (40100 / 243536) < 2 * p := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-! ## 6. PRINCIPAL3D counting: asymptote and the 12-digit rounding of the committed rows -/

theorem p3d_asymptote : 4 * (48 + 2) = 200 := by decide

/-- A = 512 row: the W45 12-significant-digit value 18289.6400304 lies within half a unit of its last digit of
    the 17-digit reference 18289.640030374834, yet differs from it by more than relative 1e-12. -/
theorem w45_row512_rounding :
    let w45 : Rat := 182896400304 / 10000000
    let ref : Rat := 18289640030374834 / 1000000000000
    0 < w45 - ref ∧ w45 - ref ≤ 5 / 100000000 ∧ ref < 1000000000000 * (w45 - ref) := by
  decide +kernel

/-! ## 7. F4 rung order: replacing 4.01e17 GeV in place by 4.732563972775e16 GeV breaks the increasing order -/

theorem f4_inplace_not_sorted : (4732563972775 : Nat) < 10000000000000 ∧ (1000000000000 : Nat) < 4732563972775 := by
  decide

end W47XEikonalAudit
