import Init

/-! X24H audit: exact arithmetic behind the Stage 1 rank failure and its controls.
    Pure Init, rational literals, closed by `decide +kernel`. -/

-- Residue triples of g(s)/(s - q/2) at s = 0, q/2, q for q = 1/4 (BKZ 3.7 over K).
theorem loop_triple : (-128/15 : Rat) + 256/15 + (-128/15) = 0 := by decide +kernel
theorem loop_triple_scaled : (-1 : Rat) / (30 * (1/4) ^ 4) = -128/15 ∧ (2 : Rat) / (30 * (1/4) ^ 4) = 256/15 := by
  decide +kernel
-- a3/(stu) residues (2, -4, 2)/q^3 at q = 1/4 and q = 1/16.
theorem tree_triple : (2 : Rat) / (1/4) ^ 3 - 4 / (1/4) ^ 3 + 2 / (1/4) ^ 3 = 0 ∧
    (2 : Rat) / (1/16) ^ 3 = 8192 := by decide +kernel

-- The all-plus Born h at fixed t = -q, s = q/2 + z, u = q/2 - z.
def bornH (q z a3 f0 : Rat) : Rat :=
  let s := q / 2 + z
  let t := -q
  let u := q / 2 - z
  10 * a3 * s * t * u + f0 * (s ^ 4 + t ^ 4 + u ^ 4)

-- z^4 coefficient by the exact five-point fourth difference (exact on quartics).
def hFourth (q a3 f0 : Rat) : Rat :=
  let d := q / 10
  (bornH q (2 * d) a3 f0 + bornH q (-2 * d) a3 f0 - 4 * (bornH q d a3 f0 + bornH q (-d) a3 f0)
    + 6 * bornH q 0 a3 f0) / (24 * d ^ 4)

-- Response matrix [[0, 2], [0, 0]]: a3 column empty in both rows, determinant 0.
theorem response_h_row : hFourth (1/4) 1 0 = 0 ∧ hFourth (1/4) 0 1 = 2 := by decide +kernel
theorem response_det : (0 : Rat) * 0 - 2 * ((2 : Rat) / (1/4) ^ 3 - 4 / (1/4) ^ 3 + 2 / (1/4) ^ 3) = 0 := by
  decide +kernel

-- B_1 (z^2 moment, kernel decay 3) does see a3: coefficient 10 q at q = 1/4.
def hSecond (q a3 f0 : Rat) : Rat :=
  let d := q / 10
  -- exact z^2 coefficient for even quartics: [16(h(d)+h(-d)) - (h(2d)+h(-2d)) - 30 h(0)] / (24 d^2)
  (16 * (bornH q d a3 f0 + bornH q (-d) a3 f0) - (bornH q (2 * d) a3 f0 + bornH q (-2 * d) a3 f0)
    - 30 * bornH q 0 a3 f0) / (24 * d ^ 2)
theorem b1_sees_a3 : hSecond (1/4) 1 0 = 5/2 := by decide +kernel

-- One-loop soft dressing: z^4 coefficient of stu (s ln(-s) + t ln(-t) + u ln(-u)) is 5/3.
def dressedZ4 (q : Rat) : Rat :=
  let c := q / 2
  0 - q * (c * c * (1 / (6 * c ^ 3)) - 1 / c)
theorem dressed_value : dressedZ4 (1/4) = 5/3 ∧ dressedZ4 (1/16) = 5/3 := by decide +kernel

-- Coupled cap: pairwise minors pass, coupled block determinant is -7/200.
theorem cap_counterexample :
    let d : Rat := 1/2
    let e : Rat := 1/4
    let h : Rat := -1/4
    let g : Rat := 1/5
    (h * h ≤ d * d ∧ h * h ≤ (1 - d) * (1 - d) ∧ g * g ≤ d * e ∧ g * g ≤ (1 - d) * (1 - e)) ∧
    (d + h) * (2 * e) - (2 * g) * (2 * g) = -7/200 := by decide +kernel

-- Scalar control saturates BKZ (6.2) at k = 2: 2 f00 = h40 with f00 = a/m^2, h40 = 2a/m^2.
theorem scalar_control : 2 * ((1/1000 : Rat) / 2) = 2 * (1/1000 : Rat) / 2 ∧ (1/1000 : Rat) / 2 = 1/2000 := by
  decide +kernel

#print axioms loop_triple
#print axioms loop_triple_scaled
#print axioms tree_triple
#print axioms response_h_row
#print axioms response_det
#print axioms b1_sees_a3
#print axioms dressed_value
#print axioms cap_counterexample
#print axioms scalar_control
