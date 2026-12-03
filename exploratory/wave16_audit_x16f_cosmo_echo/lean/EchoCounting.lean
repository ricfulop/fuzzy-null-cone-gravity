import Init

/-!
X16F exact counting for the GW150914 echo calibration.

Load-bearing statements (pure Init, no Mathlib):
* `floor_19`: with 19 independent background windows, every attainable rank
  (k + 1) / (N + 1) with N = 19 exceeds the dossier's familywise threshold 0.0027.
* `windows_needed`: a rank of 1 / (N + 1) reaches 0.0027 if and only if N is at least 370.
  The bound is sharp: N = 369 fails and N = 370 passes.
* `rank_13_4097`: 16F's nominal rank 13/4097 lies in [0.003173, 0.003174).
* `sidak_le_bonferroni`: for two events, 1 - (1 - p)^2 is at most 2p on [0, 1].
* `sidak_value`: the two-event Sidak correction of 13/4097 equals 106353/16785409.
Everything else in the audit (the gate-matched p, the cosmology fits) is numerical.
-/

-- Attainable ranks with N = 19 independent windows: (k+1)/20 > 27/10000 for every k.
theorem floor_19 (k : Nat) : 27 * (19 + 1) < 10000 * (k + 1) := by omega

-- 1/(N+1) <= 27/10000  <->  10000 <= 27 (N+1)  <->  370 <= N.
theorem windows_needed (N : Nat) : 10000 ≤ 27 * (N + 1) ↔ 370 ≤ N := by omega

theorem windows_sharp_low : ¬ (10000 ≤ 27 * (369 + 1)) := by decide
theorem windows_sharp_high : 10000 ≤ 27 * (370 + 1) := by decide

-- 0.003173 <= 13/4097 < 0.003174, cross-multiplied by 4097 * 10^6.
theorem rank_13_4097 : 3173 * 4097 ≤ 13 * 1000000 ∧ 13 * 1000000 < 3174 * 4097 := by decide

theorem sidak_le_bonferroni (p : Rat) (h0 : 0 ≤ p) (_h1 : p ≤ 1) :
    1 - (1 - p) * (1 - p) ≤ 2 * p := by
  have hp : 0 ≤ p * p := Rat.mul_nonneg h0 h0
  grind

-- 1 - (4084/4097)^2 = (4097^2 - 4084^2) / 4097^2 = 106353 / 16785409.
theorem sidak_value : 4097 * 4097 - 4084 * 4084 = 106353 ∧ 4097 * 4097 = 16785409 := by decide

#print axioms floor_19
#print axioms windows_needed
#print axioms windows_sharp_low
#print axioms windows_sharp_high
#print axioms rank_13_4097
#print axioms sidak_le_bonferroni
#print axioms sidak_value
