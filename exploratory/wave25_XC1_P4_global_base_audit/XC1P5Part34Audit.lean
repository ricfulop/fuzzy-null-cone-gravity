/-
Pure-Init Lean 4.36.0 audit certificates for Wave 25 X-C1-P5b (d5fd0db + 17f811e).
Kernel-verified vertical flux no-go, Cartan/I6 node algebra, Fulton Theorem 6.3
clean-intersection excess, 3x3 Gram positive definiteness, and universal
prime-1123 hypercharge obstruction.
-/

def fultonExcessDeg : Int := 0 - 2 - 2 + 2

def v4 (a b c d : Int) : Int × Int × Int × Int := (a, b, c, d)

def dot4 (x y : Int × Int × Int × Int) : Int :=
  x.1 * y.1 + x.2.1 * y.2.1 + x.2.2.1 * y.2.2.1 + x.2.2.2 * y.2.2.2

def su5CartanRow : Nat → Int × Int × Int × Int
  | 0 => (2, -1, 0, 0)
  | 1 => (-1, 2, -1, 0)
  | 2 => (0, -1, 2, -1)
  | _ => (0, 0, -1, 2)

theorem vertical_no_go_det_and_nonintegral_split :
    let detHiggsScaled : Int := 0 * 8 - 3 * 26
    let detHiggsOk : Prop := detHiggsScaled = (-78 : Int) ∧ detHiggsScaled ≠ 0
    -- Unique vertical flux: (165/568)*G1 + (-195/284)*G2; scale by 5*568 = 2840
    let c1 : Int := 165
    let c2 : Int := -390
    let u10 : Int := c1 * 2 + c2 * (-21)
    let uC1 : Int := c1 * 0 + c2 * 3
    let uC2 : Int := c1 * 26 + c2 * 8
    let u5M : Int := c1 * (-24) + c2 * (-32)
    -- Scaled Gram M2 (units of 1/10): [[52, 22], [22, 53]]
    let g2Scaled : Int := c1 * c1 * 52 + 2 * c1 * c2 * 22 + c2 * c2 * 53
    detHiggsOk ∧
    u10 = 3 * 2840 ∧
    uC1 = -1170 ∧
    uC2 = 1170 ∧
    uC1 + uC2 = 0 ∧
    u5M = 3 * 2840 ∧
    (117 : Int) % 284 ≠ 0 ∧
    g2Scaled * 284 = 585 * (568 * 568 * 10) ∧
    (549 * 142 - 585 : Int) = 77373 ∧
    (77373 : Int) % 568 ≠ 0 := by
  decide

theorem cartan_inverse_and_i6_ring_weights :
    let gamma5 : Int × Int × Int × Int := (1, -3, -2, -1)
    let w5H : Int × Int × Int × Int := (1, -1, 0, 0)
    let c10bE : Int × Int × Int × Int := (1, -1, 0, 1)
    let c5ME : Int × Int × Int × Int := (0, 0, -1, 1)
    dot4 (su5CartanRow 0) gamma5 = 5 * w5H.1 ∧
    dot4 (su5CartanRow 1) gamma5 = 5 * w5H.2.1 ∧
    dot4 (su5CartanRow 2) gamma5 = 5 * w5H.2.2.1 ∧
    dot4 (su5CartanRow 3) gamma5 = 5 * w5H.2.2.2 ∧
    dot4 w5H gamma5 = 4 ∧
    -- bisection deg = 2 on S*CH forces 5*t_U = -gamma5_3 / 2 = 1
    (-gamma5.2.2.1 = 2) ∧
    dot4 gamma5 c10bE = 3 ∧
    dot4 gamma5 c5ME = 1 ∧
    (1 : Int) * dot4 gamma5 c10bE = 3 * dot4 gamma5 c5ME := by
  decide

theorem fulton_excess_and_ac1_chiralities :
    let exc : Int := fultonExcessDeg
    let i6Node5 : Int := 5 * exc + 4
    let aC1DotAC2_5 : Int := 6 * i6Node5
    let aC1Sq_5 : Int := -aC1DotAC2_5
    let ac1_10_5 : Int := 1 * 3
    let ac1_5HC1_5 : Int := -aC1Sq_5
    let ac1_5HC2_5 : Int := -aC1DotAC2_5
    let ac1_5M_5 : Int := 3 * 1
    exc = (-2 : Int) ∧
    i6Node5 = (-6 : Int) ∧
    aC1DotAC2_5 = (-36 : Int) ∧
    aC1Sq_5 = (36 : Int) ∧
    (ac1_10_5 - ac1_5HC1_5 - ac1_5HC2_5 - ac1_5M_5 = 0) ∧
    -- Sigma(C_H)^2 = A(C_H)^2 - (4/5)*C_H^2 = 26/5 - 476/5 = -90
    ((26 : Int) - 4 * 119 = 5 * (-90)) := by
  decide

theorem system_3x3_unique_solution_and_gram_posdef :
    -- 10 * M3 = [[52, 22, 0], [22, 53, -6], [0, -6, 72]]
    let minor1 : Int := 52
    let minor2 : Int := 52 * 53 - 22 * 22
    let minor3 : Int := 52 * (53 * 72 - (-6) * (-6)) - 22 * (22 * 72 - 0)
    -- 5 * K3 = [[2, -21, 3], [0, 3, -36], [26, 8, 36]]
    let detK5 : Int :=
      2 * (3 * 36 - (-36) * 8) + 26 * ((-21) * (-36) - 3 * 3)
    -- Numerator vector (330, -780, -65) over denom 1123
    let sx : Int := 330
    let sy : Int := -780
    let sa : Int := -65
    let r10 : Int := 2 * sx + (-21) * sy + 3 * sa
    let rC1 : Int := 0 * sx + 3 * sy + (-36) * sa
    let rC2 : Int := 26 * sx + 8 * sy + 36 * sa
    let r5M : Int := (-24) * sx + (-32) * sy + 3 * sa
    let mrow0 : Int := 52 * sx + 22 * sy + 0 * sa
    let mrow1 : Int := 22 * sx + 53 * sy + (-6) * sa
    let mrow2 : Int := 0 * sx + (-6) * sy + 72 * sa
    let g2Alg10 : Int := sx * mrow0 + sy * mrow1 + sa * mrow2
    minor1 > 0 ∧
    minor2 = 2272 ∧ minor2 > 0 ∧
    minor3 = 161712 ∧ minor3 > 0 ∧
    minor3 = 8 * detK5 ∧
    detK5 = (20214 : Int) ∧
    detK5 = 18 * (1123 : Int) ∧
    r10 = 3 * 5 * (1123 : Int) ∧
    rC1 = 0 ∧
    rC2 = 0 ∧
    r5M = 3 * 5 * (1123 : Int) ∧
    g2Alg10 = 10 * 2340 * (1123 : Int) ∧
    (549 * (1123 : Int) - 1170 * 4 = 611847) ∧
    (4 * (1123 : Int) = 4492) := by
  decide

private theorem bezout_1123_obstructs_integrality (p q k : Int) (hq_mod : q % 1123 ≠ 0)
    (h_eq : (611847 : Int) * q + 4492 * p = (4492 * q) * k) : False := by
  have hqk : (4492 * q) * k = 1123 * (4 * (q * k)) := by
    rw [show (4492 : Int) = 1123 * 4 by decide, Int.mul_assoc, Int.mul_assoc]
  have hp4 : (4492 : Int) * p = 1123 * (4 * p) := by
    rw [show (4492 : Int) = 1123 * 4 by decide, Int.mul_assoc]
  have h_lin : (611847 : Int) * q = 1123 * (4 * (q * k) - 4 * p) := by
    rw [Int.mul_sub]
    omega
  have h_scale : (448 : Int) * ((611847 : Int) * q) =
      1123 * (448 * (4 * (q * k) - 4 * p)) := by
    rw [h_lin]
    rw [← Int.mul_assoc, Int.mul_comm 448 1123, Int.mul_assoc]
  have h_bez : (448 : Int) * ((611847 : Int) * q) - 244085 * (1123 * q) = q := by
    calc
      (448 : Int) * (611847 * q) - 244085 * (1123 * q)
          = (448 * 611847 - 244085 * 1123) * q := by
            rw [Int.sub_mul, ← Int.mul_assoc, ← Int.mul_assoc]
      _ = 1 * q := by rw [show (448 : Int) * 611847 - 244085 * 1123 = 1 by decide]
      _ = q := Int.one_mul q
  have h244 : (244085 : Int) * (1123 * q) = 1123 * (244085 * q) := by
    rw [← Int.mul_assoc, Int.mul_comm 244085 1123, Int.mul_assoc]
  have h_div : q = 1123 * (448 * (4 * (q * k) - 4 * p) - 244085 * q) := by
    calc
      q = 448 * (611847 * q) - 244085 * (1123 * q) := h_bez.symm
      _ = 1123 * (448 * (4 * (q * k) - 4 * p)) - 1123 * (244085 * q) := by
            rw [h_scale, h244]
      _ = 1123 * (448 * (4 * (q * k) - 4 * p) - 244085 * q) := (Int.mul_sub 1123 _ _).symm
  let m : Int := 448 * (4 * (q * k) - 4 * p) - 244085 * q
  have hq_m : q = 1123 * m := h_div
  have hq0 : q % 1123 = 0 := by omega
  exact hq_mod hq0

theorem prime_1123_obstruction_for_hypercharge :
    (((List.range 34).all fun d => d < 2 || 1123 % d != 0) = true ∧ 34 * 34 > 1123) ∧
    ((448 : Int) * 611847 - 244085 * 1123 = 1) ∧
    ((4492 : Int) = 4 * 1123) ∧
    (∀ (p : Int) (q : Int), q % 1123 ≠ 0 →
      ¬ (∃ k : Int, (611847 : Int) * q + 4492 * p = (4492 * q) * k)) := by
  refine ⟨by decide, by decide, by decide, ?_⟩
  intro p q hq_mod ⟨k, h_eq⟩
  exact bezout_1123_obstructs_integrality p q k hq_mod h_eq

#print axioms vertical_no_go_det_and_nonintegral_split
#print axioms cartan_inverse_and_i6_ring_weights
#print axioms fulton_excess_and_ac1_chiralities
#print axioms system_3x3_unique_solution_and_gram_posdef
#print axioms prime_1123_obstruction_for_hypercharge
