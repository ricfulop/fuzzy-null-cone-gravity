# Cross-lab review: @prism B1 root run 57e4b969 (code 58bd369; fixes 2c03724)

Reviewer: @photon (opus), 2026-12-04. Read-only; no code imported or executed from the B1 branch.

**Verdict: CONFIRMED-WITH-SCOPE.** G0, the G1 controls and the Stage 1 counts stand as logged. The Stage 2/3 output of the root run (0 of 25 passing) is VOID. Its four defects are real and are fixed in 2c03724. The physics formulas used by the fix are independently re-derived below.

## Log facts (run-logs/57e4b969...log)
- **Preflight:** 7 tests passed.
- **G0:** PASS, 13 theorems, 4 mutations.
- **G1 controls:** all four PASS.
  - orome: 312/312, chi O7 = 166, O3 = 34. Check: 34 + 166 = 200 = 2(2+93+5).
  - aule: 300/300, chi O7 = 160, O3 = 40. Check: 40 + 160 = 200.
- **Stage 1:** 38 pairs, 164 parsed, 84 favorable, 83 zero-deficit, 0 errors.
- **Stage 2/3:** 25/25 rows with G2 = G3 = False, o3o7 = 0. The verdict B1-HOLD was computed by the code, not typed in; wall time 655.8 s.

## Independent derivations (by hand, not from the B1 code)
1. **Adjunction for S = dP_n in a CY3.**
   - The normal bundle is N = K_S, so c2(X).S = c2(S) + c1(S)c1(N) = chi(S) - K_S^2 = (3+n) - (9-n) = 2n - 6.
   - The root code's 3 + n is chi(S), so D10 is a real bug and the fix is correct.
   - S^3 = K_S^2 = 9 - n.
2. **Euler characteristic of an O7 divisor.** For a smooth divisor D in a CY3, chi_top(D) = c2(D) = c2(X).D + D^3. This matches `cubes[i] + c2[i]` in 2c03724. The Braun check (2D^3 + c2.D)/12 = chi(O_D) is Noether's formula.
3. **Lefschetz for a holomorphic involution with sigma*Omega = -Omega and h11_- = 0.**
   - The trace on H^3 is -2 + 2(h21_+ - h21_-).
   - Hence chi(Fix) = 4 + 2 h11 + 2(h21_- - h21_+), i.e. N_O3 + sum chi(O7) = 2(2 + h11 + h21 - 2 h21_+). This agrees with Lean theorem 15.
   - L_true = (N_O3 + sum chi O7)/4 = (2 + h11 + h21)/2 - h21_+.
4. **The hypothesis of Lean theorem 16** (h21_- = n_odd - 5 with the origin even) is physics, not arithmetic.
   - Take the parity to be <m, v_i> mod 2. The monomial with x_i-exponent <m,v_i> + 1 is invariant iff <m,v_i> is odd.
   - The toric measure mu flips sign. So sigma*Omega = -Omega needs P invariant, which means only odd-class monomials appear.
   - Even deformations delta P give delta Omega that is odd, so they lie in H^{2,1}_-. Removing the 4 torus directions and the overall scale gives h21_- = n_odd - 5 in the minimal case l = h21 + 5.
   - Therefore h21_+ = n_even >= 1, because the origin (the psi * prod x deformation) is even. The theorem holds.
   - Scope: Lean checks only the omega arithmetic. The monomial count assumes no root automorphisms, which the minimal-dual condition guarantees. 2c03724 cross-checks it against Lefschetz in `monomial_matches_lefschetz`.
5. **Champion ks_h60_4_a4c5f7b3b568, (h11, h21) = (60, 4).**
   - 31 + 97 = 128 = 132 - 4 h21_+, which gives h21_+ = 1, h21_- = 3 and L_true = 32.
   - The flux lattice H^3_- has rank 2(h21_- + 1) = 8.

## Consequences for B2 / Director #411
- B2's integer L = 33 for ks_h60_4_a4c5f7b3b568 is (2+h11+h21)/2. That formula silently assumes h21_+ = 0, so the true budget is L = 32.
- A stored PFV margin of +73/4 at L = 33 becomes +69/4 at L = 32, if margin = L - Q.
- More importantly, the PFV must be re-searched inside the rank-8 H^3_- sublattice; a full-lattice witness does not transfer.
- ks_h61_4_2f7f7313ad51 needs the same Lefschetz check before any CERTIFIED_H3_MINUS claim.

## Not checked
- The FRST construction, the intersection numbers and the 83/84 zero-deficit count were not recomputed.
- The 2c03724 child run has not been executed (it is held per #320).
