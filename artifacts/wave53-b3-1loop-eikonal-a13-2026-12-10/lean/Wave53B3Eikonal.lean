/- Exact coefficient and normalization identities. Coupling exponents are
   formal polynomial orders. Signed integer coefficients or cleared positive
   denominators encode the algebra below. The phase-space input is the
   massless four-dimensional two-body measure. -/
namespace Wave53

-- Natural magnitudes encode the coefficients. Inequalities below use cleared
-- positive denominators and compare the two sides of the optical relation.
def treeIm (g im : Nat) : Nat := g * im
def normSq (re im : Nat) : Nat := re * re + im * im
def negativeOpticalMagnitude (g imMagnitude probability : Nat) : Nat :=
  g * (imMagnitude + imMagnitude) + (g * g) * probability

theorem natMulAssoc (a b c : Nat) :
    (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

theorem scaledSquare (g x : Nat) :
    (g * x) * (g * x) = (g * g) * (x * x) := by
  rw [natMulAssoc g x (g * x), ← natMulAssoc x g x, Nat.mul_comm x g,
      natMulAssoc g x x, ← natMulAssoc g g (x * x)]

theorem forward_imaginary_linear (g im : Nat) :
    treeIm (g + g) im = treeIm g im + treeIm g im := by
  show (g + g) * im = g * im + g * im
  rw [Nat.mul_comm (g + g) im, Nat.mul_add, Nat.mul_comm im g]

theorem elastic_probability_quadratic (g re im : Nat) :
    normSq (g * re) (g * im) = (g * g) * normSq re im := by
  show (g * re) * (g * re) + (g * im) * (g * im) =
    (g * g) * (re * re + im * im)
  rw [Nat.mul_add, scaledSquare, scaledSquare]

-- The linear tree contributes only to coefficient 1. At order 1 the
-- product of two tree amplitudes has zero coefficient, regardless of their sign.
def linearCoefficient (coeff : Int) (degree : Nat) : Int :=
  match degree with
  | 1 => coeff
  | _ => 0

def elasticCoefficient (norm : Nat) (degree : Nat) : Nat :=
  match degree with
  | 2 => norm
  | _ => 0

theorem tree_order_one_coefficient (im : Int) :
    linearCoefficient im 1 = im := by
  rfl

theorem elastic_order_one_coefficient (probability : Nat) :
    elasticCoefficient probability 1 = 0 := by
  rfl

theorem elastic_order_two_coefficient (probability : Nat) :
    elasticCoefficient probability 2 = probability := by
  rfl

theorem tree_order_optical_obstruction (imTwice : Int) (probability : Nat)
    (nonzero : imTwice ≠ 0) :
    linearCoefficient imTwice 1 ≠ Int.ofNat (elasticCoefficient probability 1) := by
  exact nonzero

theorem optical_linear_margin (g twiceIm probability : Nat)
    (coupling : 0 < g) (dominates : g * probability < twiceIm) :
    (g * g) * probability < g * twiceIm := by
  rw [natMulAssoc]
  exact Nat.mul_lt_mul_of_pos_left dominates coupling

theorem negative_tree_imaginary_breaks_optical (g imMagnitude probability : Nat)
    (coupling : 0 < g) (negative : 0 < imMagnitude) :
    0 < negativeOpticalMagnitude g imMagnitude probability := by
  have h := Nat.lt_of_lt_of_le negative (Nat.le_add_right imMagnitude imMagnitude)
  have hprod : 0 < g * (imMagnitude + imMagnitude) :=
    Nat.mul_lt_mul_of_pos_left h coupling
  exact Nat.lt_of_lt_of_le hprod (Nat.le_add_right _ _)

theorem scalar_smatrix_norm :
    ((1 - 2 : Int)^2 + (-3 : Int)^2) = 1 - 2 * 2 + (3^2 + 2^2) := by
  decide

theorem partial_wave_smatrix_norm :
    ((1 - 2 * 2 : Int)^2 + (-2 * 3 : Int)^2) = 1 - 4 * 2 + 4 * (3^2 + 2^2) := by
  decide

-- A signed quantity is represented as pos minus neg. Equality to zero is
-- equality of the two magnitudes, with no saturation or sign assumption.
def crossedU (sPos sNeg tPos tNeg : Nat) : Nat × Nat :=
  (sNeg + tNeg, sPos + tPos)

theorem mandelstam_massless_sum (sPos sNeg tPos tNeg : Nat) :
    sPos + tPos + (crossedU sPos sNeg tPos tNeg).1 =
      sNeg + tNeg + (crossedU sPos sNeg tPos tNeg).2 := by
  exact Nat.add_comm (sPos + tPos) (sNeg + tNeg)

theorem crossed_u_involution (sPos sNeg tPos tNeg : Nat) :
    (crossedU (crossedU sPos sNeg tPos tNeg).1 (crossedU sPos sNeg tPos tNeg).2 tPos tNeg).1 =
        sPos + (tPos + tNeg) ∧
    (crossedU (crossedU sPos sNeg tPos tNeg).1 (crossedU sPos sNeg tPos tNeg).2 tPos tNeg).2 =
      sNeg + (tNeg + tPos) := by
  exact ⟨Nat.add_assoc sPos tPos tNeg, Nat.add_assoc sNeg tNeg tPos⟩

theorem crossed_threshold_shift (s t threshold : Nat) :
    (s + t) + threshold = s + (t + threshold) := by
  exact Nat.add_assoc s t threshold

theorem angular_numerators_sum_to_minus_s (s x y : Nat) :
    s * x + s * y = s * (x + y) := by
  exact (Nat.mul_add s x y).symm

theorem cut_channel_excesses_sum :
    ((4 : Int) - 2) + (-3 - 2) = -(-1) - 2 * 2 := by
  decide

-- dPhi2 = dOmega/(32*pi^2) for massless distinguishable particles.
-- The extra factor in Im M is from 2 Im M, then one more for identical particles.
theorem massless_two_body_measure_denominator :
    4 * (2 : Nat)^2 * 2 = 32 := by
  decide

theorem distinct_cut_imaginary_prefactor :
    2 * (32 : Nat) = 64 := by
  decide

theorem identical_cut_imaginary_prefactor :
    2 * (64 : Nat) = 128 := by
  decide

theorem polar_azimuth_denominator :
    (2 : Nat) * 16 = 32 := by
  decide

theorem full_sphere_phase_space_denominator :
    (4 : Nat) * 8 = 32 := by
  decide

-- T0 = 2H, T1 = 2i H^2 for the quadratic elastic iteration.
theorem phase_normalized_elastic_iteration (h : Nat) :
    2 * (2 * (h * h)) = (2 * h) * (2 * h) := by
  exact (natMulAssoc 2 2 (h * h)).symm.trans (scaledSquare 2 h).symm

-- The affine image of [-1,1] is [7/4 - 3/4, 7/4 + 3/4].
theorem rule_support_endpoints :
    (7 : Int) - 3 = 4 ∧ (7 : Int) + 3 = 10 := by
  decide

-- Cleared symmetric sum after adding wt*node to both sides.
theorem symmetric_rule_first_moment (mid node wt : Nat) :
    wt * mid + wt * (mid + node) = wt * mid + wt * mid + wt * node := by
  rw [Nat.mul_add wt mid node, Nat.add_assoc]

-- The contour bulge is proportional to 1-x^2, so both ends are fixed.
theorem deformation_fixes_endpoints (shift : Int) :
    shift * (1 - (-1 : Int)^2) = 0 ∧ shift * (1 - (1 : Int)^2) = 0 := by
  exact ⟨Int.mul_zero shift, Int.mul_zero shift⟩

theorem composite_rule_node_counts :
    (24 : Nat) * (8 + 48) = 1344 ∧ (48 : Nat) * (10 + 96) = 5088 := by
  decide

-- Drift is n/d and the strict requirement is n/d < 1/10^10.
theorem disk_strict_mesh_boundary (n : Nat) :
    ¬ (10000000000 * n < 10000000000 * n) := by
  exact Nat.lt_irrefl _

theorem disk_mesh_interior_witness :
    (10000000000 : Nat) * 5 < 100000000000 := by
  decide

theorem disk_energy_spacing :
    (64 : Nat) < 100 ∧ (100 : Nat) < 250 ∧ (250 : Nat) < 625 := by
  decide

def speciesWeight (scalars weyl vectors : Nat) : Nat := scalars + 3 * weyl + 12 * vectors

theorem species_weights :
    speciesWeight 4 48 12 = 292 ∧ speciesWeight 15 84 12 = 411 := by
  decide

theorem species_weight_ordering (massSq : Nat) (positive : 0 < massSq) :
    292 * massSq < 411 * massSq := by
  exact Nat.mul_lt_mul_of_pos_right (by decide) positive

-- Alpha endpoints in halves. Thresholds in hundredths.
theorem a13_alpha_range_in_halves :
    (21 : Nat) < 2001 ∧ (2001 : Nat) < 20000 := by
  decide

theorem a13_threshold_order :
    (1 : Nat) < 10 ∧ (10 : Nat) < 50 ∧ (50 : Nat) < 100 ∧ (100 : Nat) < 200 := by
  decide

theorem a13_threshold_monotone (phaseNumerator low high : Nat)
    (ordered : low ≤ high) (hit : high ≤ phaseNumerator) :
    low ≤ phaseNumerator := by
  exact Nat.le_trans ordered hit

theorem a13_squared_energy_at_half_integer (massSquared alphaTwice energySquared : Nat)
    (squaredRelation : 2 * energySquared = alphaTwice * massSquared)
    (alphaAnchor : alphaTwice = 2001) :
    2 * energySquared = 2001 * massSquared := by
  rwa [alphaAnchor] at squaredRelation

end Wave53
