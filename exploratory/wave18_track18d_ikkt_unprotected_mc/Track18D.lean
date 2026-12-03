/-
Wave 18 Track 18D: exact bookkeeping behind the polarized IKKT SU(3) Monte Carlo.
Pure Init, Lean 4.36.0. Covers only the rational identities listed below; the Monte
Carlo, the one-loop numerics that identified the rationals, and every physical
statement are outside Lean's scope.
-/

/-- Classical fuzzy-sphere value (3 Omega/8)^2 (N^3 - N)/12 for N = 3 at Omega = 8. -/
theorem classical_omega8 : ((3 * 8 / 8 : Rat) ^ 2) * ((3 ^ 3 - 3 : Rat) / 12) = 18 := by
  decide +kernel

/-- The same at Omega = 4.2 = 21/5: 3969/800 = 4.96125 (X17D's (3)-sector trace). -/
theorem classical_omega42 : ((3 * (21 / 5) / 8 : Rat) ^ 2) * ((3 ^ 3 - 3 : Rat) / 12) = 3969 / 800 := by
  decide +kernel

/-- One-loop SO(7) fluctuation sum around the spin-1 fuzzy sphere:
the adjoint of SU(3) is spin 1 (3 modes) + spin 2 (5 modes), each with variance
64 / (Omega^2 (9 l (l+1) + 2)); the Omega^2 <Tr X_p^2> coefficient is 536/35. -/
theorem oneloop_xp_coefficient :
    (64 : Rat) * (3 / (9 * 1 * 2 + 2) + 5 / (9 * 2 * 3 + 2)) = 536 / 35 := by
  decide +kernel

/-- Mode count: 3 + 5 = 3^2 - 1. -/
theorem adjoint_split : (2 * 1 + 1) + (2 * 2 + 1) = 3 ^ 2 - 1 := by decide

/-- One-loop cancellation in Tr phi^2: the tadpole (6032/945) and fluctuation (1688/189)
coefficients of Omega^2 <Tr X_3^2> sum to the X_10 coefficient 536/35. -/
theorem oneloop_cancellation : (6032 / 945 : Rat) + 1688 / 189 = 536 / 35 := by
  decide +kernel

/-- Radial fuzzy-sphere potential per unit Tr C, V(a) = a^4/2 - Omega a^3/3 + 3 Omega^2 a^2/64:
stationary at a = 3 Omega/8 (minimum, value -9 Omega^4/8192) and a = Omega/8
(barrier, value 5 Omega^4/24576). -/
theorem radial_potential (O : Rat) :
    2 * (3 * O / 8) ^ 3 - O * (3 * O / 8) ^ 2 + 3 * O ^ 2 / 32 * (3 * O / 8) = 0 ∧
    2 * (O / 8) ^ 3 - O * (O / 8) ^ 2 + 3 * O ^ 2 / 32 * (O / 8) = 0 ∧
    (3 * O / 8) ^ 4 / 2 - O * (3 * O / 8) ^ 3 / 3 + 3 * O ^ 2 * (3 * O / 8) ^ 2 / 64 = -9 * O ^ 4 / 8192 ∧
    (O / 8) ^ 4 / 2 - O * (O / 8) ^ 3 / 3 + 3 * O ^ 2 * (O / 8) ^ 2 / 64 = 5 * O ^ 4 / 24576 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- Ward identity W1, multiplied through by Omega: the scaling identity
Omega d log Z / d Omega = 144 - 4 <S_B> and the SUSY identity
Omega d log Z / d Omega = 3 Omega^2 <Tr phi^2> / 32 give <S_B> = 36 - 3 Omega^2 <Tr phi^2> / 128. -/
theorem ward_w1 (O S T : Rat) (h : 144 - 4 * S = 3 * O ^ 2 * T / 32) :
    S = 36 - 3 * O ^ 2 * T / 128 := by
  grind

/-- Barrier height of the radial path at Omega = 8 for Tr C = 6 (N = 3 irreducible): 5. -/
theorem barrier_omega8 : (5 * 8 ^ 4 / 24576 : Rat) * 6 = 5 := by
  decide +kernel

#print axioms classical_omega8
#print axioms classical_omega42
#print axioms oneloop_xp_coefficient
#print axioms adjoint_split
#print axioms oneloop_cancellation
#print axioms radial_potential
#print axioms ward_w1
#print axioms barrier_omega8
